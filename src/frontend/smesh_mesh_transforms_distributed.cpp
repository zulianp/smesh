#include "smesh_mesh.hpp"

#ifdef SMESH_ENABLE_MPI

#include "smesh_alloc.hpp"
#include "smesh_alltoallv.impl.hpp"
#include "smesh_common.hpp"
#include "smesh_conversion.hpp"
#include "smesh_decompose.hpp"
#include "smesh_distributed_base.hpp"
#include "smesh_elem_type.hpp"
#include "smesh_refine.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_sshex8.hpp"
#include "smesh_sspyramid.hpp"
#include "smesh_ssquad4.hpp"
#include "smesh_sstet4.hpp"
#include "smesh_sswedge.hpp"
#include "smesh_tracer.hpp"

#include <algorithm>
#include <cstring>
#include <limits>
#include <vector>

namespace smesh {

namespace {

// Transforms only need edge/tuple helpers; skip SS face/vol unique helpers.
#define SMESH_DISTRIBUTED_UNIQUE_MINIMAL 1
#include "smesh_distributed_unique.inc.hpp"


template <typename T>
static SharedBuffer<T> copy_host_buffer(const SharedBuffer<T> &src) {
    if (!src) {
        return nullptr;
    }
    auto dst = create_host_buffer<T>(src->size());
    if (src->size() > 0) {
        std::memcpy(dst->data(), src->data(), src->size() * sizeof(T));
    }
    return dst;
}

static SharedBuffer<large_idx_t> expand_mapping(const SharedBuffer<large_idx_t> &src,
                                                const ptrdiff_t                  n,
                                                const int                        factor) {
    const ptrdiff_t n_out = n * (ptrdiff_t)factor;
    auto            dst   = create_host_buffer<large_idx_t>((size_t)std::max<ptrdiff_t>(n_out, 0));
    if (!src || n <= 0 || factor <= 0) {
        return dst;
    }
    const large_idx_t *s = src->data();
    large_idx_t       *d = dst->data();
    for (ptrdiff_t i = 0; i < n; ++i) {
        for (int c = 0; c < factor; ++c) {
            d[i * (ptrdiff_t)factor + c] = s[i] * (large_idx_t)factor + (large_idx_t)c;
        }
    }
    return dst;
}

static int finalize_ghosts_and_aura(const std::shared_ptr<Communicator> &comm,
                                    const ptrdiff_t                      n_global,
                                    const ptrdiff_t                      n_owned,
                                    const ptrdiff_t                      n_ghosts,
                                    const ptrdiff_t                      n_aura,
                                    const large_idx_t                   *nmap,
                                    SharedBuffer<ptrdiff_t>             &node_offsets,
                                    SharedBuffer<idx_t>                 &ghosts_and_aura) {
    const int size = comm->size();
    const int rank = comm->rank();
    node_offsets    = create_host_buffer<ptrdiff_t>((size_t)size + 1);
    node_ownership_ranges(comm->get(), n_owned, node_offsets->data());
    ghosts_and_aura = create_host_buffer<idx_t>((size_t)(n_ghosts + n_aura));
    // A rank without ghosts or aura takes part all the same: the renumbering below is collective.
    if (n_global < (ptrdiff_t)size) {
        fprintf(stderr, "mesh transform: node count smaller than communicator size\n");
        return SMESH_FAILURE;
    }
    const ptrdiff_t n_id        = rank_split(n_global, size, rank);
    idx_t          *global2owned = (idx_t *)SMESH_CALLOC((size_t)n_id, sizeof(idx_t));
    if (prepare_node_renumbering(comm->get(),
                                 n_global,
                                 node_offsets->data()[rank],
                                 n_owned,
                                 nmap,
                                 global2owned) != SMESH_SUCCESS) {
        SMESH_FREE(global2owned);
        return SMESH_FAILURE;
    }
    if (collect_ghost_and_aura_import_indices(comm->get(),
                                              n_owned,
                                              n_ghosts,
                                              n_aura,
                                              n_global,
                                              nmap,
                                              global2owned,
                                              node_offsets->data(),
                                              ghosts_and_aura->data()) != SMESH_SUCCESS) {
        SMESH_FREE(global2owned);
        return SMESH_FAILURE;
    }
    SMESH_FREE(global2owned);
    return SMESH_SUCCESS;
}

static std::shared_ptr<Mesh>
finish_mesh(const std::shared_ptr<Communicator>              &comm,
            const std::vector<std::shared_ptr<Mesh::Block>> &blocks,
            const SharedBuffer<geom_t *>                     &points,
            const ptrdiff_t                                   n_global,
            const ptrdiff_t                                   n_owned,
            const ptrdiff_t                                   n_shared,
            const ptrdiff_t                                   n_ghosts,
            const ptrdiff_t                                   n_aura,
            SharedBuffer<large_idx_t>                         nmap,
            SharedBuffer<int>                                 nown,
            const ptrdiff_t                                   n_elem_global,
            const ptrdiff_t                                   n_elem_owned,
            const ptrdiff_t                                   n_elem_shared,
            const ptrdiff_t                                   n_elem_ghosts,
            SharedBuffer<large_idx_t>                         emap,
            SharedBuffer<large_idx_t>                         aura_emap) {
    auto dist = MeshTransformsDistributed::make_nodal_distributed(comm,
                                                                  n_global,
                                                                  n_owned,
                                                                  n_shared,
                                                                  n_ghosts,
                                                                  n_aura,
                                                                  std::move(nmap),
                                                                  std::move(nown),
                                                                  n_elem_global,
                                                                  n_elem_owned,
                                                                  n_elem_shared,
                                                                  n_elem_ghosts,
                                                                  std::move(emap),
                                                                  std::move(aura_emap));
    if (!dist) {
        return nullptr;
    }
    return MeshTransformsDistributed::make_distributed_mesh(comm, blocks, points, dist);
}

static void expand_block_from(const Mesh::Block &src, Mesh::Block &dst, const int factor) {
    dst.set_distributed_elements(src.n_elements_owned() * (ptrdiff_t)factor,
                                 src.n_elements_shared() * (ptrdiff_t)factor,
                                 src.n_elements_ghosts() * (ptrdiff_t)factor,
                                 expand_mapping(src.element_mapping(), src.n_elements_owned(), factor),
                                 expand_mapping(src.aura_element_mapping(), src.n_elements_ghosts(), factor));
}

static std::shared_ptr<Mesh> refine_edges_once(const std::shared_ptr<Mesh> &mesh) {
    const enum ElemType et            = mesh->element_type(0);
    const bool          is_tet        = (et == TET4);
    const bool          is_tri        = refine_is_tri_family(et);
    const bool          is_edge       = refine_is_edge_family(et);
    const int           n_macro       = is_tet ? 4 : (is_edge ? 2 : 3);
    const int           n_edges       = is_tet ? 6 : (is_edge ? 1 : 3);
    const int           refine_factor = refine_edge_midpoint_factor(et);

    auto              comm          = mesh->comm();
    const int         rank          = comm->rank();
    const int         size          = comm->size();
    auto              dist          = mesh->distributed();
    const ptrdiff_t   n_coarse_local = mesh->n_nodes();
    const ptrdiff_t   n_coarse_owned = dist->n_nodes_owned();
    const ptrdiff_t   n_coarse_ons   = dist->n_nodes_owned_not_shared();
    const ptrdiff_t   n_coarse_global = dist->n_nodes_global();
    const large_idx_t *coarse_nmap   = dist->node_mapping()->data();
    const int         *coarse_owner  = dist->node_owner()->data();
    const int          sdim          = mesh->spatial_dimension();
    auto               coarse_p      = mesh->points()->data();
    const ptrdiff_t    n_blocks      = (ptrdiff_t)mesh->n_blocks();

    int *c_uo = (int *)SMESH_CALLOC((size_t)n_coarse_local, sizeof(int));
    int *c_ua = (int *)SMESH_CALLOC((size_t)n_coarse_local, sizeof(int));

    ptrdiff_t n_e_tot   = 0;
    ptrdiff_t n_edge_inc = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto            block = mesh->block((size_t)b);
        const ptrdiff_t n_e   = block->n_elements();
        n_e_tot += n_e;
        n_edge_inc += n_e * (ptrdiff_t)n_edges;
    }
    SMESH_UNUSED(n_e_tot);

    large_idx_t *edge_keys = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_inc, 1) * 4 * sizeof(large_idx_t));
    large_idx_t *edge_aux  = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_inc, 1) * sizeof(large_idx_t));
    idx_t       *edge_loc  = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_inc, 1) * sizeof(idx_t));
    idx_t       *edge_a    = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_inc, 1) * sizeof(idx_t));
    idx_t       *edge_b    = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_inc, 1) * sizeof(idx_t));

    ptrdiff_t ie = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto            block   = mesh->block((size_t)b);
        const ptrdiff_t n_owned = block->n_elements_owned();
        auto            soa     = block->elements()->data();
        for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
            const int from_owned = e < n_owned ? 1 : 0;
            idx_t     lc[4];
            large_idx_t gc[4];
            for (int d = 0; d < n_macro; ++d) {
                lc[d] = soa[d][e];
                gc[d] = coarse_nmap[lc[d]];
                if (from_owned) {
                    c_uo[lc[d]] = 1;
                } else {
                    c_ua[lc[d]] = 1;
                }
            }
            for (int ed = 0; ed < n_edges; ++ed) {
                const int d1 = is_tet ? tet4_refine_edges[ed][0]
                                      : (is_edge ? edge2_refine_edges[ed][0] : tri3_refine_edges[ed][0]);
                const int d2 = is_tet ? tet4_refine_edges[ed][1]
                                      : (is_edge ? edge2_refine_edges[ed][1] : tri3_refine_edges[ed][1]);
                int       a  = d1;
                int       b2 = d2;
                if (gc[a] > gc[b2]) {
                    const int tmp = a;
                    a             = b2;
                    b2            = tmp;
                }
                edge_keys[ie * 4 + 0] = gc[a];
                edge_keys[ie * 4 + 1] = gc[b2];
                edge_keys[ie * 4 + 2] = k_key_pad;
                edge_keys[ie * 4 + 3] = k_key_pad;
                edge_aux[ie]          = ownership_claim(from_owned, coarse_owner[lc[a]] == rank || coarse_owner[lc[b2]] == rank, rank, size);
                edge_loc[ie]          = lc[a];
                edge_a[ie]            = lc[a];
                edge_b[ie]            = lc[b2];
                ie++;
            }
        }
    }

    ptrdiff_t    n_edge_uniq     = 0;
    ptrdiff_t   *edge_inc_to_uniq = nullptr;
    large_idx_t *edge_gid        = nullptr;
    int         *edge_owner      = nullptr;
    int         *edge_shared     = nullptr;
    ptrdiff_t    n_edges_global  = 0;
    if (unique_inc_tuples(comm->get(),
                          n_coarse_global,
                          n_edge_inc,
                          edge_keys,
                          edge_aux,
                          edge_loc,
                          n_coarse_local,
                          &n_edge_uniq,
                          &edge_inc_to_uniq,
                          &edge_gid,
                          &edge_owner,
                          &edge_shared,
                          &n_edges_global) != SMESH_SUCCESS) {
        SMESH_FREE(c_uo);
        SMESH_FREE(c_ua);
        SMESH_FREE(edge_a);
        SMESH_FREE(edge_b);
        return nullptr;
    }

    int *edge_uo = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_edge_uniq, 1), sizeof(int));
    int *edge_ua = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_edge_uniq, 1), sizeof(int));
    idx_t *uniq_a = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_uniq, 1) * sizeof(idx_t));
    idx_t *uniq_b = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_uniq, 1) * sizeof(idx_t));
    ie            = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto            block   = mesh->block((size_t)b);
        const ptrdiff_t n_owned = block->n_elements_owned();
        for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
            const int from_owned = e < n_owned ? 1 : 0;
            for (int ed = 0; ed < n_edges; ++ed) {
                const ptrdiff_t u = edge_inc_to_uniq[ie];
                uniq_a[u]         = edge_a[ie];
                uniq_b[u]         = edge_b[ie];
                if (from_owned) {
                    edge_uo[u] = 1;
                } else {
                    edge_ua[u] = 1;
                }
                ie++;
            }
        }
    }
    SMESH_FREE(edge_a);
    SMESH_FREE(edge_b);

    ptrdiff_t n_bkt[4] = {0, 0, 0, 0};
    for (ptrdiff_t i = 0; i < n_coarse_local; ++i) {
        if (!c_uo[i] && !c_ua[i]) {
            continue;
        }
        const int sh = (i >= n_coarse_ons && i < n_coarse_owned) ? 1 : 0;
        n_bkt[node_bucket(rank, coarse_owner[i], sh, c_uo[i], c_ua[i])]++;
    }
    count_entity_nodes(n_edge_uniq, 1, edge_owner, edge_shared, edge_uo, edge_ua, rank, n_bkt);

    ptrdiff_t off[5];
    off[0] = 0;
    for (int k = 0; k < 4; ++k) {
        off[k + 1] = off[k] + n_bkt[k];
    }
    const ptrdiff_t n_owned  = off[2];
    const ptrdiff_t n_shared = n_bkt[1];
    const ptrdiff_t n_ghosts = n_bkt[2];
    const ptrdiff_t n_aura   = n_bkt[3];
    const ptrdiff_t n_local  = off[4];
    if (n_local > (ptrdiff_t)std::numeric_limits<idx_t>::max()) {
        // Ends the job: a rank returning alone would leave the others in the collectives below.
        SMESH_ERROR("refine: local node count exceeds idx_t\n");
    }

    auto         node_mapping = create_host_buffer<large_idx_t>((size_t)n_local);
    auto         node_owner   = create_host_buffer<int>((size_t)n_local);
    large_idx_t *nmap         = node_mapping->data();
    int         *nown         = node_owner->data();
    auto         points       = create_host_buffer<geom_t>((size_t)sdim, (size_t)n_local);
    auto         p            = points->data();
    idx_t       *corner_ss    = (idx_t *)SMESH_ALLOC((size_t)n_coarse_local * sizeof(idx_t));
    idx_t       *edge_ss      = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_uniq, 1) * sizeof(idx_t));

    ptrdiff_t cur[4] = {off[0], off[1], off[2], off[3]};
    for (ptrdiff_t i = 0; i < n_coarse_local; ++i) {
        if (!c_uo[i] && !c_ua[i]) {
            continue;
        }
        const int       sh = (i >= n_coarse_ons && i < n_coarse_owned) ? 1 : 0;
        const int       b  = node_bucket(rank, coarse_owner[i], sh, c_uo[i], c_ua[i]);
        const ptrdiff_t w  = cur[b]++;
        nmap[w]            = coarse_nmap[i];
        nown[w]            = coarse_owner[i];
        corner_ss[i]       = (idx_t)w;
        for (int d = 0; d < sdim; ++d) {
            p[d][w] = coarse_p[d][i];
        }
    }

    large_idx_t *edge_node_gid = alloc_entity_node_gids(n_edge_uniq, 1);
    for (ptrdiff_t u = 0; u < n_edge_uniq; ++u) {
        edge_node_gid[u] = (large_idx_t)n_coarse_global + edge_gid[u];
    }
    pack_entity_nodes(n_edge_uniq, 1, edge_node_gid, edge_owner, edge_shared, edge_uo, edge_ua, rank, cur, nmap, nown, edge_ss);
    for (ptrdiff_t u = 0; u < n_edge_uniq; ++u) {
        if (!edge_uo[u] && !edge_ua[u]) {
            continue;
        }
        const idx_t w = edge_ss[u];
        for (int d = 0; d < sdim; ++d) {
            p[d][w] = (geom_t)0.5 * (coarse_p[d][uniq_a[u]] + coarse_p[d][uniq_b[u]]);
        }
    }

    std::vector<std::shared_ptr<Mesh::Block>> blocks;
    blocks.reserve((size_t)n_blocks);
    ie = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto            src = mesh->block((size_t)b);
        const ptrdiff_t n_e = src->n_elements();
        auto            soa = src->elements()->data();
        auto            out = create_host_buffer<idx_t>(n_macro, n_e * (ptrdiff_t)refine_factor);
        auto            o   = out->data();
        for (ptrdiff_t e = 0; e < n_e; ++e) {
            idx_t macro_element[10];
            for (int d = 0; d < n_macro; ++d) {
                macro_element[d] = corner_ss[soa[d][e]];
            }
            for (int ed = 0; ed < n_edges; ++ed) {
                macro_element[n_macro + ed] = edge_ss[edge_inc_to_uniq[ie++]];
            }
            const ptrdiff_t element_offset = e * (ptrdiff_t)refine_factor;
            if (is_tet) {
                for (int k = 0; k < 4; ++k) {
                    for (int sub_e = 0; sub_e < 8; ++sub_e) {
                        o[k][element_offset + sub_e] = macro_element[tet4_refine_pattern[sub_e][k]];
                    }
                }
            } else if (is_tri) {
                for (int k = 0; k < 3; ++k) {
                    for (int sub_e = 0; sub_e < 4; ++sub_e) {
                        o[k][element_offset + sub_e] = macro_element[tri3_refine_pattern[sub_e][k]];
                    }
                }
            } else {
                for (int k = 0; k < 2; ++k) {
                    for (int sub_e = 0; sub_e < 2; ++sub_e) {
                        o[k][element_offset + sub_e] = macro_element[edge2_refine_pattern[sub_e][k]];
                    }
                }
            }
        }
        auto new_block = std::make_shared<Mesh::Block>();
        new_block->set_name(src->name());
        new_block->set_element_type(et);
        new_block->inherit_geom_map(src->geom_map());
        new_block->set_elements(out);
        expand_block_from(*src, *new_block, refine_factor);
        blocks.push_back(new_block);
    }

    auto ret = finish_mesh(comm,
                           blocks,
                           points,
                           n_coarse_global + n_edges_global,
                           n_owned,
                           n_shared,
                           n_ghosts,
                           n_aura,
                           node_mapping,
                           node_owner,
                           dist->n_elements_global() * (ptrdiff_t)refine_factor,
                           dist->n_elements_owned() * (ptrdiff_t)refine_factor,
                           dist->n_elements_shared() * (ptrdiff_t)refine_factor,
                           dist->n_elements_ghosts() * (ptrdiff_t)refine_factor,
                           expand_mapping(dist->element_mapping(), dist->n_elements_owned(), refine_factor),
                           expand_mapping(dist->aura_element_mapping(), dist->n_elements_ghosts(), refine_factor));

    SMESH_FREE(c_uo);
    SMESH_FREE(c_ua);
    SMESH_FREE(edge_inc_to_uniq);
    SMESH_FREE(edge_gid);
    SMESH_FREE(edge_owner);
    SMESH_FREE(edge_shared);
    SMESH_FREE(edge_uo);
    SMESH_FREE(edge_ua);
    SMESH_FREE(uniq_a);
    SMESH_FREE(uniq_b);
    SMESH_FREE(corner_ss);
    SMESH_FREE(edge_ss);
    SMESH_FREE(edge_node_gid);
    return ret;
}

static constexpr int quad4_promote_edges[4][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
static constexpr int tet4_promote_faces[4][3]  = {{0, 1, 3}, {1, 2, 3}, {0, 3, 2}, {0, 2, 1}};

static int unordered_pair_slot(int a, int b, const int n_macro) {
    if (a > b) {
        const int tmp = a;
        a             = b;
        b             = tmp;
    }
    int k = 0;
    for (int i = 0; i < n_macro; ++i) {
        for (int j = i + 1; j < n_macro; ++j) {
            if (i == a && j == b) {
                return k;
            }
            ++k;
        }
    }
    return -1;
}

static large_idx_t local_elem_gid(const Mesh::Block &block, const ptrdiff_t e) {
    const ptrdiff_t n_owned = block.n_elements_owned();
    if (e < n_owned) {
        return block.element_mapping()->data()[e];
    }
    return block.aura_element_mapping()->data()[e - n_owned];
}

static void sort3_gid_loc(large_idx_t *g, idx_t *l) {
    auto swap_at = [&](const int i, const int j) {
        const large_idx_t tg = g[i];
        g[i]                 = g[j];
        g[j]                 = tg;
        const idx_t tl       = l[i];
        l[i]                 = l[j];
        l[j]                 = tl;
    };
    if (g[0] > g[1]) {
        swap_at(0, 1);
    }
    if (g[1] > g[2]) {
        swap_at(1, 2);
    }
    if (g[0] > g[1]) {
        swap_at(0, 1);
    }
}

static std::shared_ptr<Mesh> promote_distributed(const std::shared_ptr<Mesh> &mesh,
                                                 const enum ElemType          dst) {
    const enum ElemType src = mesh->element_type(0);
    const bool          is_tet   = (src == TET4);
    const bool          is_tri   = (src == TRI3 || src == TRISHELL3);
    const bool          is_quad  = (src == QUAD4 || src == QUADSHELL4);
    const bool          is_tet15 = (dst == TET15);
    const bool          is_quad9 = (dst == QUAD9 || dst == QUADSHELL9);
    const bool          ok =
            (src == TET4 && (dst == TET10 || dst == TET15)) || (src == TRI3 && dst == TRI6) ||
            (src == TRISHELL3 && dst == TRISHELL6) || (src == QUAD4 && dst == QUAD9) ||
            (src == QUADSHELL4 && dst == QUADSHELL9);
    if (!ok) {
        SMESH_ERROR("Promotion from %s to %s is not supported\n", type_to_string(src), type_to_string(dst));
        return nullptr;
    }

    auto              comm            = mesh->comm();
    const int         rank            = comm->rank();
    const int         size            = comm->size();
    auto              dist            = mesh->distributed();
    const ptrdiff_t   n_coarse_local  = mesh->n_nodes();
    const ptrdiff_t   n_coarse_owned  = dist->n_nodes_owned();
    const ptrdiff_t   n_coarse_ons    = dist->n_nodes_owned_not_shared();
    const ptrdiff_t   n_coarse_global = dist->n_nodes_global();
    const large_idx_t *coarse_nmap    = dist->node_mapping()->data();
    const int         *coarse_owner   = dist->node_owner()->data();
    const int          sdim           = mesh->spatial_dimension();
    auto               coarse_p       = mesh->points()->data();
    const ptrdiff_t    n_blocks       = (ptrdiff_t)mesh->n_blocks();
    const int          n_macro        = is_tet ? 4 : (is_tri ? 3 : 4);
    const int          n_pairs        = n_macro * (n_macro - 1) / 2;
    const int          n_faces_pe     = is_tet15 ? 4 : 0;
    const bool         has_extra      = is_quad9 || is_tet15;
    const int          dst_nxe        = elem_num_nodes(dst);

    if (is_tet15 && sdim != 3) {
        SMESH_ERROR("Promotion to TET15 requires spatial_dimension() == 3\n");
        return nullptr;
    }

    int *c_uo = (int *)SMESH_CALLOC((size_t)n_coarse_local, sizeof(int));
    int *c_ua = (int *)SMESH_CALLOC((size_t)n_coarse_local, sizeof(int));

    ptrdiff_t n_e_tot    = 0;
    ptrdiff_t n_edge_inc = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        const ptrdiff_t n_e = mesh->block((size_t)b)->n_elements();
        n_e_tot += n_e;
        n_edge_inc += n_e * (ptrdiff_t)n_pairs;
    }
    const ptrdiff_t n_face_inc  = n_e_tot * (ptrdiff_t)n_faces_pe;
    const ptrdiff_t n_extra_inc = has_extra ? n_e_tot : 0;
    if (n_e_tot > (ptrdiff_t)std::numeric_limits<idx_t>::max()) {
        // Ends the job: a rank returning alone would leave the others in the collectives below.
        SMESH_ERROR("promote: local element count exceeds idx_t\n");
    }

    large_idx_t *edge_keys = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_inc, 1) * 4 * sizeof(large_idx_t));
    large_idx_t *edge_aux  = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_inc, 1) * sizeof(large_idx_t));
    idx_t       *edge_loc  = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_inc, 1) * sizeof(idx_t));
    idx_t       *edge_a    = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_inc, 1) * sizeof(idx_t));
    idx_t       *edge_b    = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_inc, 1) * sizeof(idx_t));

    ptrdiff_t ie = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto            block   = mesh->block((size_t)b);
        const ptrdiff_t n_owned = block->n_elements_owned();
        auto            soa     = block->elements()->data();
        for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
            const int from_owned = e < n_owned ? 1 : 0;
            idx_t     lc[4];
            large_idx_t gc[4];
            for (int d = 0; d < n_macro; ++d) {
                lc[d] = soa[d][e];
                gc[d] = coarse_nmap[lc[d]];
                if (from_owned) {
                    c_uo[lc[d]] = 1;
                } else {
                    c_ua[lc[d]] = 1;
                }
            }
            for (int i = 0; i < n_macro; ++i) {
                for (int j = i + 1; j < n_macro; ++j) {
                    int a  = i;
                    int b2 = j;
                    if (gc[a] > gc[b2]) {
                        const int tmp = a;
                        a             = b2;
                        b2            = tmp;
                    }
                    edge_keys[ie * 4 + 0] = gc[a];
                    edge_keys[ie * 4 + 1] = gc[b2];
                    edge_keys[ie * 4 + 2] = k_key_pad;
                    edge_keys[ie * 4 + 3] = k_key_pad;
                    edge_aux[ie]          = ownership_claim(from_owned, coarse_owner[lc[a]] == rank || coarse_owner[lc[b2]] == rank, rank, size);
                    edge_loc[ie]          = lc[a];
                    edge_a[ie]            = lc[a];
                    edge_b[ie]            = lc[b2];
                    ie++;
                }
            }
        }
    }

    ptrdiff_t    n_edge_uniq      = 0;
    ptrdiff_t   *edge_inc_to_uniq = nullptr;
    large_idx_t *edge_gid         = nullptr;
    int         *edge_owner       = nullptr;
    int         *edge_shared      = nullptr;
    ptrdiff_t    n_edges_global   = 0;
    if (unique_inc_tuples(comm->get(),
                          n_coarse_global,
                          n_edge_inc,
                          edge_keys,
                          edge_aux,
                          edge_loc,
                          n_coarse_local,
                          &n_edge_uniq,
                          &edge_inc_to_uniq,
                          &edge_gid,
                          &edge_owner,
                          &edge_shared,
                          &n_edges_global) != SMESH_SUCCESS) {
        SMESH_FREE(c_uo);
        SMESH_FREE(c_ua);
        SMESH_FREE(edge_a);
        SMESH_FREE(edge_b);
        return nullptr;
    }

    int   *edge_uo = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_edge_uniq, 1), sizeof(int));
    int   *edge_ua = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_edge_uniq, 1), sizeof(int));
    idx_t *uniq_a  = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_uniq, 1) * sizeof(idx_t));
    idx_t *uniq_b  = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_uniq, 1) * sizeof(idx_t));
    ie             = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto            block   = mesh->block((size_t)b);
        const ptrdiff_t n_owned = block->n_elements_owned();
        for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
            const int from_owned = e < n_owned ? 1 : 0;
            for (int p = 0; p < n_pairs; ++p) {
                const ptrdiff_t u = edge_inc_to_uniq[ie];
                uniq_a[u]         = edge_a[ie];
                uniq_b[u]         = edge_b[ie];
                if (from_owned) {
                    edge_uo[u] = 1;
                } else {
                    edge_ua[u] = 1;
                }
                ie++;
            }
        }
    }
    SMESH_FREE(edge_a);
    SMESH_FREE(edge_b);

    ptrdiff_t    n_face_uniq      = 0;
    ptrdiff_t   *face_inc_to_uniq = nullptr;
    large_idx_t *face_gid         = nullptr;
    int         *face_owner       = nullptr;
    int         *face_shared      = nullptr;
    ptrdiff_t    n_faces_global   = 0;
    int         *face_uo          = nullptr;
    int         *face_ua          = nullptr;
    idx_t       *face_a           = nullptr;
    idx_t       *face_b           = nullptr;
    idx_t       *face_c           = nullptr;
    idx_t       *uniq_fa          = nullptr;
    idx_t       *uniq_fb          = nullptr;
    idx_t       *uniq_fc          = nullptr;

    if (is_tet15) {
        large_idx_t *face_keys = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_inc, 1) * 4 * sizeof(large_idx_t));
        large_idx_t *face_aux  = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_inc, 1) * sizeof(large_idx_t));
        idx_t       *face_loc  = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_inc, 1) * sizeof(idx_t));
        face_a                 = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_inc, 1) * sizeof(idx_t));
        face_b                 = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_inc, 1) * sizeof(idx_t));
        face_c                 = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_inc, 1) * sizeof(idx_t));
        ptrdiff_t iff          = 0;
        for (ptrdiff_t b = 0; b < n_blocks; ++b) {
            auto            block   = mesh->block((size_t)b);
            const ptrdiff_t n_owned = block->n_elements_owned();
            auto            soa     = block->elements()->data();
            for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
                const int from_owned = e < n_owned ? 1 : 0;
                for (int f = 0; f < n_faces_pe; ++f) {
                    large_idx_t g[3];
                    idx_t       l[3];
                    for (int k = 0; k < 3; ++k) {
                        l[k] = soa[tet4_promote_faces[f][k]][e];
                        g[k] = coarse_nmap[l[k]];
                    }
                    face_a[iff] = l[0];
                    face_b[iff] = l[1];
                    face_c[iff] = l[2];
                    sort3_gid_loc(g, l);
                    face_keys[iff * 4 + 0] = g[0];
                    face_keys[iff * 4 + 1] = g[1];
                    face_keys[iff * 4 + 2] = g[2];
                    face_keys[iff * 4 + 3] = k_key_pad;
                    face_aux[iff]          = ownership_claim(
                            from_owned,
                            coarse_owner[l[0]] == rank || coarse_owner[l[1]] == rank || coarse_owner[l[2]] == rank,
                            rank,
                            size);
                    face_loc[iff]          = l[0];
                    iff++;
                }
            }
        }
        if (unique_inc_tuples(comm->get(),
                              n_coarse_global,
                              n_face_inc,
                              face_keys,
                              face_aux,
                              face_loc,
                              n_coarse_local,
                              &n_face_uniq,
                              &face_inc_to_uniq,
                              &face_gid,
                              &face_owner,
                              &face_shared,
                              &n_faces_global) != SMESH_SUCCESS) {
            SMESH_FREE(c_uo);
            SMESH_FREE(c_ua);
            SMESH_FREE(edge_inc_to_uniq);
            SMESH_FREE(edge_gid);
            SMESH_FREE(edge_owner);
            SMESH_FREE(edge_shared);
            SMESH_FREE(edge_uo);
            SMESH_FREE(edge_ua);
            SMESH_FREE(uniq_a);
            SMESH_FREE(uniq_b);
            SMESH_FREE(face_a);
            SMESH_FREE(face_b);
            SMESH_FREE(face_c);
            return nullptr;
        }
        face_uo  = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_face_uniq, 1), sizeof(int));
        face_ua  = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_face_uniq, 1), sizeof(int));
        uniq_fa  = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_uniq, 1) * sizeof(idx_t));
        uniq_fb  = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_uniq, 1) * sizeof(idx_t));
        uniq_fc  = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_uniq, 1) * sizeof(idx_t));
        iff      = 0;
        for (ptrdiff_t b = 0; b < n_blocks; ++b) {
            auto            block   = mesh->block((size_t)b);
            const ptrdiff_t n_owned = block->n_elements_owned();
            for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
                const int from_owned = e < n_owned ? 1 : 0;
                for (int f = 0; f < n_faces_pe; ++f) {
                    const ptrdiff_t u = face_inc_to_uniq[iff];
                    uniq_fa[u]        = face_a[iff];
                    uniq_fb[u]        = face_b[iff];
                    uniq_fc[u]        = face_c[iff];
                    if (from_owned) {
                        face_uo[u] = 1;
                    } else {
                        face_ua[u] = 1;
                    }
                    iff++;
                }
            }
        }
        SMESH_FREE(face_a);
        SMESH_FREE(face_b);
        SMESH_FREE(face_c);
        face_a = nullptr;
        face_b = nullptr;
        face_c = nullptr;
    }

    ptrdiff_t    n_extra_uniq      = 0;
    ptrdiff_t   *extra_inc_to_uniq = nullptr;
    large_idx_t *extra_gid         = nullptr;
    int         *extra_owner       = nullptr;
    int         *extra_shared      = nullptr;
    ptrdiff_t    n_extras_global   = 0;
    int         *extra_uo          = nullptr;
    int         *extra_ua          = nullptr;
    idx_t       *uniq_extra_c      = nullptr;

    if (has_extra) {
        large_idx_t *extra_keys = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_extra_inc, 1) * 4 * sizeof(large_idx_t));
        large_idx_t *extra_aux  = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_extra_inc, 1) * sizeof(large_idx_t));
        idx_t       *extra_loc  = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_extra_inc, 1) * sizeof(idx_t));
        idx_t       *extra_c    = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_extra_inc, 1) * (size_t)n_macro * sizeof(idx_t));
        ptrdiff_t    ix         = 0;
        for (ptrdiff_t b = 0; b < n_blocks; ++b) {
            auto            block   = mesh->block((size_t)b);
            const ptrdiff_t n_owned = block->n_elements_owned();
            auto            soa     = block->elements()->data();
            for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
                const int         from_owned = e < n_owned ? 1 : 0;
                const large_idx_t egid       = local_elem_gid(*block, e);
                extra_keys[ix * 4 + 0]       = egid;
                extra_keys[ix * 4 + 1]       = (large_idx_t)b;  // a file's blocks are numbered from 0 each
                extra_keys[ix * 4 + 2]       = k_key_pad;
                extra_keys[ix * 4 + 3]       = k_key_pad;
                extra_aux[ix]                = ownership_claim(from_owned, 0, rank, size);
                extra_loc[ix]                = (idx_t)ix;
                for (int d = 0; d < n_macro; ++d) {
                    extra_c[ix * (ptrdiff_t)n_macro + d] = soa[d][e];
                }
                ix++;
            }
        }
        if (unique_inc_tuples(comm->get(),
                              dist->n_elements_global(),
                              n_extra_inc,
                              extra_keys,
                              extra_aux,
                              extra_loc,
                              std::max<ptrdiff_t>(n_e_tot, 1),
                              &n_extra_uniq,
                              &extra_inc_to_uniq,
                              &extra_gid,
                              &extra_owner,
                              &extra_shared,
                              &n_extras_global) != SMESH_SUCCESS) {
            SMESH_FREE(c_uo);
            SMESH_FREE(c_ua);
            SMESH_FREE(edge_inc_to_uniq);
            SMESH_FREE(edge_gid);
            SMESH_FREE(edge_owner);
            SMESH_FREE(edge_shared);
            SMESH_FREE(edge_uo);
            SMESH_FREE(edge_ua);
            SMESH_FREE(uniq_a);
            SMESH_FREE(uniq_b);
            SMESH_FREE(face_inc_to_uniq);
            SMESH_FREE(face_gid);
            SMESH_FREE(face_owner);
            SMESH_FREE(face_shared);
            SMESH_FREE(face_uo);
            SMESH_FREE(face_ua);
            SMESH_FREE(uniq_fa);
            SMESH_FREE(uniq_fb);
            SMESH_FREE(uniq_fc);
            SMESH_FREE(extra_c);
            return nullptr;
        }
        extra_uo     = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_extra_uniq, 1), sizeof(int));
        extra_ua     = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_extra_uniq, 1), sizeof(int));
        uniq_extra_c = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_extra_uniq, 1) * (size_t)n_macro *
                                            sizeof(idx_t));
        ix           = 0;
        for (ptrdiff_t b = 0; b < n_blocks; ++b) {
            auto            block   = mesh->block((size_t)b);
            const ptrdiff_t n_owned = block->n_elements_owned();
            for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
                const int       from_owned = e < n_owned ? 1 : 0;
                const ptrdiff_t u          = extra_inc_to_uniq[ix];
                for (int d = 0; d < n_macro; ++d) {
                    uniq_extra_c[u * (ptrdiff_t)n_macro + d] = extra_c[ix * (ptrdiff_t)n_macro + d];
                }
                if (from_owned) {
                    extra_uo[u] = 1;
                } else {
                    extra_ua[u] = 1;
                }
                ix++;
            }
        }
        SMESH_FREE(extra_c);
    }

    ptrdiff_t n_bkt[4] = {0, 0, 0, 0};
    for (ptrdiff_t i = 0; i < n_coarse_local; ++i) {
        if (!c_uo[i] && !c_ua[i]) {
            continue;
        }
        const int sh = (i >= n_coarse_ons && i < n_coarse_owned) ? 1 : 0;
        n_bkt[node_bucket(rank, coarse_owner[i], sh, c_uo[i], c_ua[i])]++;
    }
    count_entity_nodes(n_edge_uniq, 1, edge_owner, edge_shared, edge_uo, edge_ua, rank, n_bkt);
    if (is_tet15) {
        count_entity_nodes(n_face_uniq, 1, face_owner, face_shared, face_uo, face_ua, rank, n_bkt);
    }
    if (has_extra) {
        count_entity_nodes(n_extra_uniq, 1, extra_owner, extra_shared, extra_uo, extra_ua, rank, n_bkt);
    }

    ptrdiff_t off[5];
    off[0] = 0;
    for (int k = 0; k < 4; ++k) {
        off[k + 1] = off[k] + n_bkt[k];
    }
    const ptrdiff_t n_owned  = off[2];
    const ptrdiff_t n_shared = n_bkt[1];
    const ptrdiff_t n_ghosts = n_bkt[2];
    const ptrdiff_t n_aura   = n_bkt[3];
    const ptrdiff_t n_local  = off[4];
    if (n_local > (ptrdiff_t)std::numeric_limits<idx_t>::max()) {
        // Ends the job: a rank returning alone would leave the others in the collectives below.
        SMESH_ERROR("promote: local node count exceeds idx_t\n");
    }

    auto         node_mapping = create_host_buffer<large_idx_t>((size_t)n_local);
    auto         node_owner   = create_host_buffer<int>((size_t)n_local);
    large_idx_t *nmap         = node_mapping->data();
    int         *nown         = node_owner->data();
    auto         points       = create_host_buffer<geom_t>((size_t)sdim, (size_t)n_local);
    auto         p            = points->data();
    idx_t       *corner_ss    = (idx_t *)SMESH_ALLOC((size_t)n_coarse_local * sizeof(idx_t));
    idx_t       *edge_ss      = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_edge_uniq, 1) * sizeof(idx_t));
    idx_t       *face_ss      = is_tet15 ? (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_uniq, 1) * sizeof(idx_t))
                                         : nullptr;
    idx_t       *extra_ss     = has_extra ? (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_extra_uniq, 1) * sizeof(idx_t))
                                          : nullptr;

    ptrdiff_t cur[4] = {off[0], off[1], off[2], off[3]};
    for (ptrdiff_t i = 0; i < n_coarse_local; ++i) {
        if (!c_uo[i] && !c_ua[i]) {
            continue;
        }
        const int       sh = (i >= n_coarse_ons && i < n_coarse_owned) ? 1 : 0;
        const int       bk = node_bucket(rank, coarse_owner[i], sh, c_uo[i], c_ua[i]);
        const ptrdiff_t w  = cur[bk]++;
        nmap[w]            = coarse_nmap[i];
        nown[w]            = coarse_owner[i];
        corner_ss[i]       = (idx_t)w;
        for (int d = 0; d < sdim; ++d) {
            p[d][w] = coarse_p[d][i];
        }
    }

    large_idx_t *edge_node_gid = alloc_entity_node_gids(n_edge_uniq, 1);
    for (ptrdiff_t u = 0; u < n_edge_uniq; ++u) {
        edge_node_gid[u] = (large_idx_t)n_coarse_global + edge_gid[u];
    }
    pack_entity_nodes(n_edge_uniq, 1, edge_node_gid, edge_owner, edge_shared, edge_uo, edge_ua, rank, cur, nmap, nown,
                      edge_ss);
    for (ptrdiff_t u = 0; u < n_edge_uniq; ++u) {
        if (!edge_uo[u] && !edge_ua[u]) {
            continue;
        }
        const idx_t w = edge_ss[u];
        for (int d = 0; d < sdim; ++d) {
            p[d][w] = (geom_t)0.5 * (coarse_p[d][uniq_a[u]] + coarse_p[d][uniq_b[u]]);
        }
    }

    large_idx_t *face_node_gid = nullptr;
    if (is_tet15) {
        face_node_gid = alloc_entity_node_gids(n_face_uniq, 1);
        for (ptrdiff_t u = 0; u < n_face_uniq; ++u) {
            face_node_gid[u] = (large_idx_t)n_coarse_global + (large_idx_t)n_edges_global + face_gid[u];
        }
        pack_entity_nodes(n_face_uniq, 1, face_node_gid, face_owner, face_shared, face_uo, face_ua, rank, cur, nmap, nown,
                          face_ss);
        for (ptrdiff_t u = 0; u < n_face_uniq; ++u) {
            if (!face_uo[u] && !face_ua[u]) {
                continue;
            }
            const idx_t w = face_ss[u];
            for (int d = 0; d < sdim; ++d) {
                p[d][w] = (coarse_p[d][uniq_fa[u]] + coarse_p[d][uniq_fb[u]] + coarse_p[d][uniq_fc[u]]) / (geom_t)3;
            }
        }
    }

    large_idx_t *extra_node_gid = nullptr;
    if (has_extra) {
        extra_node_gid = alloc_entity_node_gids(n_extra_uniq, 1);
        for (ptrdiff_t u = 0; u < n_extra_uniq; ++u) {
            extra_node_gid[u] = (large_idx_t)n_coarse_global + (large_idx_t)n_edges_global +
                                (large_idx_t)n_faces_global + extra_gid[u];
        }
        pack_entity_nodes(n_extra_uniq, 1, extra_node_gid, extra_owner, extra_shared, extra_uo, extra_ua, rank, cur, nmap,
                          nown, extra_ss);
        for (ptrdiff_t u = 0; u < n_extra_uniq; ++u) {
            if (!extra_uo[u] && !extra_ua[u]) {
                continue;
            }
            const idx_t w = extra_ss[u];
            for (int d = 0; d < sdim; ++d) {
                geom_t acc = 0;
                for (int c = 0; c < n_macro; ++c) {
                    acc += coarse_p[d][uniq_extra_c[u * (ptrdiff_t)n_macro + c]];
                }
                p[d][w] = acc / (geom_t)n_macro;
            }
        }
    }

    std::vector<std::shared_ptr<Mesh::Block>> blocks;
    blocks.reserve((size_t)n_blocks);
    ie              = 0;
    ptrdiff_t iff   = 0;
    ptrdiff_t ix    = 0;
    const int n_conn_edges = is_quad ? 4 : (is_tet ? 6 : 3);
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto            srcb = mesh->block((size_t)b);
        const ptrdiff_t n_e  = srcb->n_elements();
        auto            soa  = srcb->elements()->data();
        auto            out  = create_host_buffer<idx_t>(dst_nxe, n_e);
        auto            o    = out->data();
        for (ptrdiff_t e = 0; e < n_e; ++e) {
            for (int d = 0; d < n_macro; ++d) {
                o[d][e] = corner_ss[soa[d][e]];
            }
            const ptrdiff_t ie0 = ie;
            ie += n_pairs;
            for (int ed = 0; ed < n_conn_edges; ++ed) {
                const int d1 = is_tet ? tet4_refine_edges[ed][0]
                                      : (is_quad ? quad4_promote_edges[ed][0] : tri3_refine_edges[ed][0]);
                const int d2 = is_tet ? tet4_refine_edges[ed][1]
                                      : (is_quad ? quad4_promote_edges[ed][1] : tri3_refine_edges[ed][1]);
                const int k  = unordered_pair_slot(d1, d2, n_macro);
                o[n_macro + ed][e] = edge_ss[edge_inc_to_uniq[ie0 + k]];
            }
            if (is_quad9) {
                o[8][e] = extra_ss[extra_inc_to_uniq[ix++]];
            }
            if (is_tet15) {
                for (int f = 0; f < n_faces_pe; ++f) {
                    o[10 + f][e] = face_ss[face_inc_to_uniq[iff++]];
                }
                o[14][e] = extra_ss[extra_inc_to_uniq[ix++]];
            }
        }
        auto new_block = std::make_shared<Mesh::Block>();
        new_block->set_name(srcb->name());
        new_block->set_element_type(dst);
        new_block->inherit_geom_map(srcb->geom_map());
        new_block->set_elements(out);
        expand_block_from(*srcb, *new_block, 1);
        blocks.push_back(new_block);
    }

    auto ret = finish_mesh(comm,
                           blocks,
                           points,
                           n_coarse_global + n_edges_global + n_faces_global + n_extras_global,
                           n_owned,
                           n_shared,
                           n_ghosts,
                           n_aura,
                           node_mapping,
                           node_owner,
                           dist->n_elements_global(),
                           dist->n_elements_owned(),
                           dist->n_elements_shared(),
                           dist->n_elements_ghosts(),
                           copy_host_buffer(dist->element_mapping()),
                           copy_host_buffer(dist->aura_element_mapping()));

    SMESH_FREE(c_uo);
    SMESH_FREE(c_ua);
    SMESH_FREE(edge_inc_to_uniq);
    SMESH_FREE(edge_gid);
    SMESH_FREE(edge_owner);
    SMESH_FREE(edge_shared);
    SMESH_FREE(edge_uo);
    SMESH_FREE(edge_ua);
    SMESH_FREE(uniq_a);
    SMESH_FREE(uniq_b);
    SMESH_FREE(corner_ss);
    SMESH_FREE(edge_ss);
    SMESH_FREE(edge_node_gid);
    SMESH_FREE(face_inc_to_uniq);
    SMESH_FREE(face_gid);
    SMESH_FREE(face_owner);
    SMESH_FREE(face_shared);
    SMESH_FREE(face_uo);
    SMESH_FREE(face_ua);
    SMESH_FREE(uniq_fa);
    SMESH_FREE(uniq_fb);
    SMESH_FREE(uniq_fc);
    SMESH_FREE(face_ss);
    SMESH_FREE(face_node_gid);
    SMESH_FREE(extra_inc_to_uniq);
    SMESH_FREE(extra_gid);
    SMESH_FREE(extra_owner);
    SMESH_FREE(extra_shared);
    SMESH_FREE(extra_uo);
    SMESH_FREE(extra_ua);
    SMESH_FREE(uniq_extra_c);
    SMESH_FREE(extra_ss);
    SMESH_FREE(extra_node_gid);
    return ret;
}

}  // namespace

std::shared_ptr<Distributed> MeshTransformsDistributed::make_nodal_distributed(
        const std::shared_ptr<Communicator> &comm,
        ptrdiff_t                            n_global,
        ptrdiff_t                            n_owned,
        ptrdiff_t                            n_shared,
        ptrdiff_t                            n_ghosts,
        ptrdiff_t                            n_aura,
        SharedBuffer<large_idx_t>            node_mapping,
        SharedBuffer<int>                    node_owner,
        ptrdiff_t                            n_elem_global,
        ptrdiff_t                            n_elem_owned,
        ptrdiff_t                            n_elem_shared,
        ptrdiff_t                            n_elem_ghosts,
        SharedBuffer<large_idx_t>            element_mapping,
        SharedBuffer<large_idx_t>            aura_element_mapping) {
    SharedBuffer<ptrdiff_t> node_offsets;
    SharedBuffer<idx_t>     ghosts_and_aura;
    if (finalize_ghosts_and_aura(comm,
                                 n_global,
                                 n_owned,
                                 n_ghosts,
                                 n_aura,
                                 node_mapping->data(),
                                 node_offsets,
                                 ghosts_and_aura) != SMESH_SUCCESS) {
        return nullptr;
    }
    auto dist = std::make_shared<Distributed>();
    dist->set_nodes(n_global,
                    n_owned,
                    n_shared,
                    n_ghosts,
                    n_aura,
                    std::move(node_mapping),
                    std::move(node_owner),
                    std::move(node_offsets),
                    std::move(ghosts_and_aura));
    dist->set_elements(n_elem_global,
                       n_elem_owned,
                       n_elem_shared,
                       n_elem_ghosts,
                       std::move(element_mapping),
                       std::move(aura_element_mapping));
    return dist;
}

std::shared_ptr<Mesh> MeshTransformsDistributed::make_distributed_mesh(
        const std::shared_ptr<Communicator>              &comm,
        const std::vector<std::shared_ptr<Mesh::Block>> &blocks,
        const SharedBuffer<geom_t *>                     &points,
        const std::shared_ptr<Distributed>               &dist) {
    auto ret = std::make_shared<Mesh>(comm, blocks, points);
    ret->set_distributed(dist);
    return ret;
}

std::shared_ptr<Distributed> MeshTransformsDistributed::copy_distributed(const Distributed &src) {
    auto d = std::make_shared<Distributed>();
    d->set_nodes(src.n_nodes_global(),
                 src.n_nodes_owned(),
                 src.n_nodes_shared(),
                 src.n_nodes_ghosts(),
                 src.n_nodes_aura(),
                 copy_host_buffer(src.node_mapping()),
                 copy_host_buffer(src.node_owner()),
                 copy_host_buffer(src.node_offsets()),
                 copy_host_buffer(src.ghosts_and_aura()));
    d->set_elements(src.n_elements_global(),
                    src.n_elements_owned(),
                    src.n_elements_shared(),
                    src.n_elements_ghosts(),
                    copy_host_buffer(src.element_mapping()),
                    copy_host_buffer(src.aura_element_mapping()));
    return d;
}

void MeshTransformsDistributed::expand_element_maps(Distributed &dist, const int factor) {
    dist.set_elements(dist.n_elements_global() * (ptrdiff_t)factor,
                      dist.n_elements_owned() * (ptrdiff_t)factor,
                      dist.n_elements_shared() * (ptrdiff_t)factor,
                      dist.n_elements_ghosts() * (ptrdiff_t)factor,
                      expand_mapping(dist.element_mapping(), dist.n_elements_owned(), factor),
                      expand_mapping(dist.aura_element_mapping(), dist.n_elements_ghosts(), factor));
}

void MeshTransformsDistributed::expand_block_elements(Mesh::Block &block, const int factor) {
    expand_block_from(block, block, factor);
}

int MeshTransformsDistributed::conversion_factor(const enum ElemType from, const enum ElemType to) {
    if (from == to) {
        return 1;
    }
    if (from == HEX8 && to == TET4) {
        return 24;
    }
    if (from == TET15 && to == HEX8) {
        return 4;
    }
    if (from == WEDGE6 && to == TET4) {
        return 3;
    }
    if (from == PYRAMID5 && to == TET4) {
        return 2;
    }
    if (from == QUAD4 && to == TRI3) {
        return 2;
    }
    if (from == HEX8 && to == PROTEUS_HEX8) {
        return 1;
    }
    if (is_hex_ss_family(from) && to == HEX8) {
        return sshex8_txe(semistructured_level(from));
    }
    if (is_tet_ss_family(from) && to == TET4) {
        return sstet4_txe(semistructured_level(from));
    }
    if (is_quad_ss_family(from) && (to == QUAD4 || to == QUADSHELL4)) {
        return ssquad4_txe(semistructured_level(from));
    }
    if (is_wedge_ss_family(from) && to == WEDGE6) {
        return sswedge_txe(semistructured_level(from));
    }
    if (is_pyramid_ss_family(from) && to == PYRAMID5) {
        return sspyramid_n_pyr(semistructured_level(from));
    }
    if (is_pyramid_ss_family(from) && to == TET4) {
        return sspyramid_n_tet(semistructured_level(from));
    }
    return 1;
}

std::shared_ptr<Mesh> MeshTransformsDistributed::promote(const std::shared_ptr<Mesh> &mesh,
                                                         const enum ElemType          element_type) {
    SMESH_TRACE_SCOPE("MeshTransformsDistributed::promote");
    for (size_t b = 1; b < mesh->n_blocks(); ++b) {
        if (mesh->element_type(static_cast<block_idx_t>(b)) != mesh->element_type(0)) {
            SMESH_ERROR("Promotion requires all blocks to share the same element type\n");
            return nullptr;
        }
    }
    return promote_distributed(mesh, element_type);
}

std::shared_ptr<Mesh> MeshTransformsDistributed::refine(const std::shared_ptr<Mesh> &mesh, const int levels) {
    SMESH_TRACE_SCOPE("MeshTransformsDistributed::refine");
    const RefineTypeSet types = refine_scan_mesh(*mesh);
    if (!types.all_same) {
        if (refine_hex_wedge_only(types)) {
            auto ss = to_semistructured(1 << levels, mesh);
            if (!ss) {
                return nullptr;
            }
            return ss_to_linear(ss);
        }
        if (refine_quad_family_only(types)) {
            auto ss = to_semistructured(1 << levels, mesh);
            if (!ss) {
                return nullptr;
            }
            return ssquad_to_quad4(ss);
        }
        if (refine_mixed_volume_ss(types)) {
            // Mixed HEX/TET/WEDGE/PYRAMID: one SS lattice then explode.
            auto ss = to_semistructured(1 << levels, mesh);
            if (!ss) {
                return nullptr;
            }
            return ss_to_linear(ss);
        }
        if (types.quad && (types.hex || types.wedge)) {
            refine_print_mixed_hex_quad();
            return nullptr;
        }
        if (!types.all_supported) {
            refine_print_unsupported(types.first_unsupported);
            return nullptr;
        }
        refine_print_mixed_types(types.et0, types.mixed_block, types.mixed_type);
        return nullptr;
    }
    const enum ElemType et = types.et0;
    if (!refine_type_supported(et)) {
        refine_print_unsupported(et);
        return nullptr;
    }
    if (et == HEX8) {
        auto ss = to_semistructured(1 << levels, mesh);
        if (!ss) {
            return nullptr;
        }
        return sshex_to_hex8(ss);
    }
    if (et == QUAD4 || et == QUADSHELL4) {
        auto ss = to_semistructured(1 << levels, mesh);
        if (!ss) {
            return nullptr;
        }
        return ssquad_to_quad4(ss);
    }
    if (et == WEDGE6) {
        auto ss = to_semistructured(1 << levels, mesh);
        if (!ss) {
            return nullptr;
        }
        return sswedge_to_wedge6(ss);
    }
    if (et == PYRAMID5) {
        auto ss = to_semistructured(1 << levels, mesh);
        if (!ss) {
            return nullptr;
        }
        return ss_to_linear(ss);
    }
    auto out = mesh;
    for (int i = 0; i < levels; ++i) {
        out = refine_edges_once(out);
        if (!out) {
            return nullptr;
        }
    }
    return out;
}

std::shared_ptr<Mesh> MeshTransformsDistributed::extrude(const std::shared_ptr<Mesh> &mesh,
                                                         const geom_t                 height,
                                                         const ptrdiff_t              nlayers) {
    SMESH_TRACE_SCOPE("MeshTransformsDistributed::extrude");
    const enum ElemType et = mesh->element_type(0);
    for (size_t b = 1; b < mesh->n_blocks(); ++b) {
        if (mesh->element_type(static_cast<block_idx_t>(b)) != et) {
            SMESH_ERROR("Extrusion requires all blocks to share the same element type\n");
            return nullptr;
        }
    }
    const int n_face = (et == TRI3 || et == TRISHELL3) ? 3 : 4;
    if (et != QUAD4 && et != QUADSHELL4 && et != TRI3 && et != TRISHELL3) {
        SMESH_ERROR("Extrusion not supported for element type %s\n", type_to_string(et));
        return nullptr;
    }
    if (nlayers <= 0) {
        SMESH_ERROR("Extrusion requires nlayers > 0\n");
        return nullptr;
    }

    auto              comm            = mesh->comm();
    const int         rank            = comm->rank();
    auto              dist            = mesh->distributed();
    const ptrdiff_t   n_coarse_local  = mesh->n_nodes();
    const ptrdiff_t   n_coarse_owned  = dist->n_nodes_owned();
    const ptrdiff_t   n_coarse_ons    = dist->n_nodes_owned_not_shared();
    const ptrdiff_t   n_coarse_global = dist->n_nodes_global();
    const large_idx_t *coarse_nmap    = dist->node_mapping()->data();
    const int         *coarse_owner   = dist->node_owner()->data();
    auto               source_points  = mesh->points();
    if (mesh->spatial_dimension() < 3) {
        auto p3 = create_host_buffer<geom_t>(3, mesh->n_nodes());
        for (int d = 0; d < 3; ++d) {
            for (ptrdiff_t i = 0; i < mesh->n_nodes(); ++i) {
                p3->data()[d][i] =
                        d < mesh->spatial_dimension() ? source_points->data()[d][i] : geom_t(0);
            }
        }
        source_points = p3;
    }
    auto               coarse_p       = source_points->data();
    const int          n_per          = (int)nlayers + 1;
    const geom_t       dh             = height / (geom_t)nlayers;

    geom_t *nx = (geom_t *)SMESH_CALLOC((size_t)n_coarse_local, sizeof(geom_t));
    geom_t *ny = (geom_t *)SMESH_CALLOC((size_t)n_coarse_local, sizeof(geom_t));
    geom_t *nz = (geom_t *)SMESH_CALLOC((size_t)n_coarse_local, sizeof(geom_t));
    for (size_t b = 0; b < mesh->n_blocks(); ++b) {
        auto            block = mesh->block(b);
        auto            soa   = block->elements()->data();
        const ptrdiff_t n_e   = block->n_elements();
        for (ptrdiff_t i = 0; i < n_e; ++i) {
            const idx_t i0 = soa[0][i];
            const idx_t i1 = soa[1][i];
            const idx_t i2 = soa[2][i];
            geom_t      fnx, fny, fnz;
            normal3(coarse_p[0][i0],
                    coarse_p[1][i0],
                    coarse_p[2][i0],
                    coarse_p[0][i1],
                    coarse_p[1][i1],
                    coarse_p[2][i1],
                    coarse_p[0][i2],
                    coarse_p[1][i2],
                    coarse_p[2][i2],
                    &fnx,
                    &fny,
                    &fnz);
            for (int d = 0; d < n_face; ++d) {
                const idx_t n = soa[d][i];
                nx[n] += fnx;
                ny[n] += fny;
                nz[n] += fnz;
            }
        }
    }
    for (ptrdiff_t i = 0; i < n_coarse_local; ++i) {
        const geom_t len2 = nx[i] * nx[i] + ny[i] * ny[i] + nz[i] * nz[i];
        if (len2 == (geom_t)0) {
            nx[i] = 0;
            ny[i] = 0;
            nz[i] = 1;
        } else {
            normalize3(&nx[i], &ny[i], &nz[i]);
        }
    }

    int *uo = (int *)SMESH_ALLOC((size_t)n_coarse_local * sizeof(int));
    int *ua = (int *)SMESH_ALLOC((size_t)n_coarse_local * sizeof(int));
    int *sh = (int *)SMESH_ALLOC((size_t)n_coarse_local * sizeof(int));
    for (ptrdiff_t i = 0; i < n_coarse_local; ++i) {
        uo[i] = i < n_coarse_owned ? 1 : 0;
        ua[i] = i >= n_coarse_owned ? 1 : 0;
        sh[i] = (i >= n_coarse_ons && i < n_coarse_owned) ? 1 : 0;
    }

    ptrdiff_t n_bkt[4] = {0, 0, 0, 0};
    count_entity_nodes(n_coarse_local, n_per, coarse_owner, sh, uo, ua, rank, n_bkt);
    ptrdiff_t off[5];
    off[0] = 0;
    for (int k = 0; k < 4; ++k) {
        off[k + 1] = off[k] + n_bkt[k];
    }
    const ptrdiff_t n_owned  = off[2];
    const ptrdiff_t n_shared = n_bkt[1];
    const ptrdiff_t n_ghosts = n_bkt[2];
    const ptrdiff_t n_aura   = n_bkt[3];
    const ptrdiff_t n_local  = off[4];

    auto         node_mapping = create_host_buffer<large_idx_t>((size_t)n_local);
    auto         node_owner   = create_host_buffer<int>((size_t)n_local);
    large_idx_t *nmap         = node_mapping->data();
    int         *nown         = node_owner->data();
    auto         points       = create_host_buffer<geom_t>(3, (size_t)n_local);
    auto         p            = points->data();
    idx_t       *ss_local     = (idx_t *)SMESH_ALLOC((size_t)n_coarse_local * (size_t)n_per * sizeof(idx_t));
    large_idx_t *layer_gid    = (large_idx_t *)SMESH_ALLOC((size_t)n_coarse_local * (size_t)n_per * sizeof(large_idx_t));
    for (ptrdiff_t i = 0; i < n_coarse_local; ++i) {
        for (int l = 0; l < n_per; ++l) {
            layer_gid[i * (ptrdiff_t)n_per + l] =
                    (large_idx_t)l * (large_idx_t)n_coarse_global + coarse_nmap[i];
        }
    }
    ptrdiff_t cur[4] = {off[0], off[1], off[2], off[3]};
    pack_entity_nodes(n_coarse_local, n_per, layer_gid, coarse_owner, sh, uo, ua, rank, cur, nmap, nown, ss_local);
    for (ptrdiff_t i = 0; i < n_coarse_local; ++i) {
        for (int l = 0; l < n_per; ++l) {
            const idx_t w = ss_local[i * (ptrdiff_t)n_per + l];
            p[0][w]       = coarse_p[0][i] + ((geom_t)l * dh * nx[i]);
            p[1][w]       = coarse_p[1][i] + ((geom_t)l * dh * ny[i]);
            p[2][w]       = coarse_p[2][i] + ((geom_t)l * dh * nz[i]);
        }
    }

    const enum ElemType out_type = (et == TRI3 || et == TRISHELL3) ? WEDGE6 : HEX8;
    const int           nxe_out  = (et == TRI3 || et == TRISHELL3) ? 6 : 8;
    std::vector<std::shared_ptr<Mesh::Block>> blocks;
    blocks.reserve(mesh->n_blocks());
    for (size_t b = 0; b < mesh->n_blocks(); ++b) {
        auto            src = mesh->block(b);
        const ptrdiff_t n_e = src->n_elements();
        auto            soa = src->elements()->data();
        auto            out = create_host_buffer<idx_t>(nxe_out, n_e * nlayers);
        auto            o   = out->data();
        for (ptrdiff_t e = 0; e < n_e; ++e) {
            for (ptrdiff_t l = 0; l < nlayers; ++l) {
                const ptrdiff_t dst_e = e * nlayers + l;
                for (int d = 0; d < n_face; ++d) {
                    const idx_t node = soa[d][e];
                    o[d][dst_e]           = ss_local[node * (ptrdiff_t)n_per + (int)l];
                    o[n_face + d][dst_e]  = ss_local[node * (ptrdiff_t)n_per + (int)l + 1];
                }
            }
        }
        auto new_block = std::make_shared<Mesh::Block>();
        new_block->set_name(src->name());
        new_block->set_element_type(out_type);
        new_block->inherit_geom_map(src->geom_map());
        new_block->set_elements(out);
        expand_block_from(*src, *new_block, (int)nlayers);
        blocks.push_back(new_block);
    }

    auto ret = finish_mesh(comm,
                           blocks,
                           points,
                           n_coarse_global * (ptrdiff_t)n_per,
                           n_owned,
                           n_shared,
                           n_ghosts,
                           n_aura,
                           node_mapping,
                           node_owner,
                           dist->n_elements_global() * nlayers,
                           dist->n_elements_owned() * nlayers,
                           dist->n_elements_shared() * nlayers,
                           dist->n_elements_ghosts() * nlayers,
                           expand_mapping(dist->element_mapping(), dist->n_elements_owned(), (int)nlayers),
                           expand_mapping(dist->aura_element_mapping(), dist->n_elements_ghosts(), (int)nlayers));

    SMESH_FREE(nx);
    SMESH_FREE(ny);
    SMESH_FREE(nz);
    SMESH_FREE(uo);
    SMESH_FREE(ua);
    SMESH_FREE(sh);
    SMESH_FREE(ss_local);
    SMESH_FREE(layer_gid);
    return ret;
}

void MeshTransformsDistributed::clone_distributed(const Mesh &src, Mesh &dst) {
    dst.set_distributed(copy_distributed(*src.distributed()));
    for (size_t b = 0; b < src.n_blocks(); ++b) {
        auto sb = src.block(b);
        auto db = dst.block(b);
        if (!sb || !db || !sb->distributed()) {
            continue;
        }
        db->set_distributed_elements(sb->n_elements_owned(),
                                     sb->n_elements_shared(),
                                     sb->n_elements_ghosts(),
                                     copy_host_buffer(sb->element_mapping()),
                                     copy_host_buffer(sb->aura_element_mapping()));
    }
}

int MeshTransformsDistributed::attach_convert_distributed(const Mesh &src, Mesh &dst) {
    auto dist   = copy_distributed(*src.distributed());
    int  factor = -1;
    for (size_t b = 0; b < src.n_blocks(); ++b) {
        const int f = conversion_factor(src.element_type(static_cast<block_idx_t>(b)),
                                        dst.element_type(static_cast<block_idx_t>(b)));
        expand_block_from(*src.block(b), *dst.block(b), f);
        if (factor < 0) {
            factor = f;
        } else if (factor != f) {
            factor = 0;
        }
    }
    if (factor > 0) {
        expand_element_maps(*dist, factor);
    } else {
        ptrdiff_t n_owned  = 0;
        ptrdiff_t n_shared = 0;
        ptrdiff_t n_ghosts = 0;
        for (size_t b = 0; b < dst.n_blocks(); ++b) {
            auto block = dst.block(b);
            n_owned += block->n_elements_owned();
            n_shared += block->n_elements_shared();
            n_ghosts += block->n_elements_ghosts();
        }
        auto      emap = create_host_buffer<large_idx_t>((size_t)n_owned);
        auto      aura = create_host_buffer<large_idx_t>((size_t)n_ghosts);
        ptrdiff_t io   = 0;
        ptrdiff_t ia   = 0;
        for (size_t b = 0; b < dst.n_blocks(); ++b) {
            auto block = dst.block(b);
            if (block->element_mapping() && block->n_elements_owned() > 0) {
                const ptrdiff_t n = block->n_elements_owned();
                std::memcpy(emap->data() + io, block->element_mapping()->data(), (size_t)n * sizeof(large_idx_t));
                io += n;
            }
            if (block->aura_element_mapping() && block->n_elements_ghosts() > 0) {
                const ptrdiff_t n = block->n_elements_ghosts();
                std::memcpy(aura->data() + ia, block->aura_element_mapping()->data(), (size_t)n * sizeof(large_idx_t));
                ia += n;
            }
        }
        ptrdiff_t n_owned_sum = 0;
        SMESH_MPI_CATCH(MPI_Allreduce(&n_owned, &n_owned_sum, 1, mpi_type<ptrdiff_t>(), MPI_SUM, src.comm()->get()));
        dist->set_elements(n_owned_sum, n_owned, n_shared, n_ghosts, emap, aura);
    }
    dst.set_distributed(dist);
    return SMESH_SUCCESS;
}

std::shared_ptr<Mesh>
MeshTransformsDistributed::attach_sshex_to_hex8(const std::shared_ptr<Mesh> &ss,
                                                const std::shared_ptr<Mesh> &hex) {
    auto dist = copy_distributed(*ss->distributed());
    int  factor = -1;
    for (size_t b = 0; b < ss->n_blocks(); ++b) {
        const int f = conversion_factor(ss->element_type(static_cast<block_idx_t>(b)),
                                        hex->element_type(static_cast<block_idx_t>(b)));
        expand_block_from(*ss->block(b), *hex->block(b), f);
        if (factor < 0) {
            factor = f;
        } else if (factor != f) {
            factor = 0;
        }
    }
    if (factor > 0) {
        expand_element_maps(*dist, factor);
    }
    hex->set_distributed(dist);
    return hex;
}

std::shared_ptr<Mesh>
MeshTransformsDistributed::attach_ss_to_linear(const std::shared_ptr<Mesh> &ss,
                                               const std::shared_ptr<Mesh> &linear,
                                               const std::vector<size_t>   &block_origin,
                                               const std::vector<int>      &block_factor) {
    if (!ss || !linear || block_origin.size() != linear->n_blocks() ||
        block_factor.size() != linear->n_blocks()) {
        return nullptr;
    }
    auto dist = copy_distributed(*ss->distributed());
    for (size_t ob = 0; ob < linear->n_blocks(); ++ob) {
        auto src = ss->block(static_cast<block_idx_t>(block_origin[ob]));
        auto dst = linear->block(static_cast<block_idx_t>(ob));
        if (!src || !dst) {
            return nullptr;
        }
        expand_block_from(*src, *dst, block_factor[ob]);
    }

    ptrdiff_t n_owned  = 0;
    ptrdiff_t n_shared = 0;
    ptrdiff_t n_ghosts = 0;
    for (size_t b = 0; b < linear->n_blocks(); ++b) {
        auto block = linear->block(static_cast<block_idx_t>(b));
        n_owned += block->n_elements_owned();
        n_shared += block->n_elements_shared();
        n_ghosts += block->n_elements_ghosts();
    }
    auto      emap = create_host_buffer<large_idx_t>((size_t)n_owned);
    auto      aura = create_host_buffer<large_idx_t>((size_t)n_ghosts);
    ptrdiff_t io   = 0;
    ptrdiff_t ia   = 0;
    for (size_t b = 0; b < linear->n_blocks(); ++b) {
        auto block = linear->block(static_cast<block_idx_t>(b));
        if (block->element_mapping() && block->n_elements_owned() > 0) {
            const ptrdiff_t n = block->n_elements_owned();
            std::memcpy(emap->data() + io, block->element_mapping()->data(), (size_t)n * sizeof(large_idx_t));
            io += n;
        }
        if (block->aura_element_mapping() && block->n_elements_ghosts() > 0) {
            const ptrdiff_t n = block->n_elements_ghosts();
            std::memcpy(aura->data() + ia, block->aura_element_mapping()->data(), (size_t)n * sizeof(large_idx_t));
            ia += n;
        }
    }
    ptrdiff_t n_owned_sum = 0;
    SMESH_MPI_CATCH(MPI_Allreduce(&n_owned, &n_owned_sum, 1, mpi_type<ptrdiff_t>(), MPI_SUM, ss->comm()->get()));
    dist->set_elements(n_owned_sum, n_owned, n_shared, n_ghosts, emap, aura);
    linear->set_distributed(dist);
    return linear;
}

std::shared_ptr<Mesh>
MeshTransformsDistributed::derefine(const std::shared_ptr<Mesh>              &mesh,
                                    std::vector<std::shared_ptr<Mesh::Block>> &blocks) {
    auto            dist           = mesh->distributed();
    const ptrdiff_t n_fine_local   = mesh->n_nodes();
    const ptrdiff_t n_fine_owned   = dist->n_nodes_owned();
    const ptrdiff_t n_fine_ons     = dist->n_nodes_owned_not_shared();
    const large_idx_t *fine_nmap   = dist->node_mapping()->data();
    const int         *fine_owner  = dist->node_owner()->data();
    const int           rank       = mesh->comm()->rank();
    const int           sdim       = mesh->spatial_dimension();
    auto                fine_p     = mesh->points()->data();

    int *used = (int *)SMESH_CALLOC((size_t)n_fine_local, sizeof(int));
    int *uo   = (int *)SMESH_CALLOC((size_t)n_fine_local, sizeof(int));
    int *ua   = (int *)SMESH_CALLOC((size_t)n_fine_local, sizeof(int));
    for (size_t b = 0; b < blocks.size(); ++b) {
        auto            block   = blocks[b];
        auto            src     = mesh->block(b);
        const ptrdiff_t n_owned = src->n_elements_owned();
        auto            soa     = block->elements()->data();
        const int       nxe     = block->n_nodes_per_element();
        for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
            const int from_owned = e < n_owned ? 1 : 0;
            for (int v = 0; v < nxe; ++v) {
                const idx_t n = soa[v][e];
                used[n]       = 1;
                if (from_owned) {
                    uo[n] = 1;
                } else {
                    ua[n] = 1;
                }
            }
        }
    }

    int *sh = (int *)SMESH_ALLOC((size_t)n_fine_local * sizeof(int));
    for (ptrdiff_t i = 0; i < n_fine_local; ++i) {
        sh[i] = (i >= n_fine_ons && i < n_fine_owned) ? 1 : 0;
        if (!used[i]) {
            uo[i] = 0;
            ua[i] = 0;
        }
    }

    ptrdiff_t n_bkt[4] = {0, 0, 0, 0};
    count_entity_nodes(n_fine_local, 1, fine_owner, sh, uo, ua, rank, n_bkt);
    ptrdiff_t off[5];
    off[0] = 0;
    for (int k = 0; k < 4; ++k) {
        off[k + 1] = off[k] + n_bkt[k];
    }
    const ptrdiff_t n_owned  = off[2];
    const ptrdiff_t n_shared = n_bkt[1];
    const ptrdiff_t n_ghosts = n_bkt[2];
    const ptrdiff_t n_aura   = n_bkt[3];
    const ptrdiff_t n_local  = off[4];

    auto         node_mapping = create_host_buffer<large_idx_t>((size_t)n_local);
    auto         node_owner   = create_host_buffer<int>((size_t)n_local);
    large_idx_t *nmap         = node_mapping->data();
    int         *nown         = node_owner->data();
    auto         points       = create_host_buffer<geom_t>((size_t)sdim, (size_t)n_local);
    auto         p            = points->data();
    idx_t       *new_local    = (idx_t *)SMESH_ALLOC((size_t)n_fine_local * sizeof(idx_t));
    ptrdiff_t    cur[4]       = {off[0], off[1], off[2], off[3]};
    pack_entity_nodes(n_fine_local, 1, fine_nmap, fine_owner, sh, uo, ua, rank, cur, nmap, nown, new_local);
    for (ptrdiff_t i = 0; i < n_fine_local; ++i) {
        if (!uo[i] && !ua[i]) {
            continue;
        }
        const idx_t w = new_local[i];
        for (int d = 0; d < sdim; ++d) {
            p[d][w] = fine_p[d][i];
        }
    }

    ptrdiff_t n_owned_sum = 0;
    SMESH_MPI_CATCH(MPI_Allreduce(&n_owned, &n_owned_sum, 1, mpi_type<ptrdiff_t>(), MPI_SUM, mesh->comm()->get()));

    std::vector<std::shared_ptr<Mesh::Block>> out_blocks;
    out_blocks.reserve(blocks.size());
    for (size_t b = 0; b < blocks.size(); ++b) {
        auto            src_view = blocks[b];
        auto            src      = mesh->block(b);
        const int       nxe      = src_view->n_nodes_per_element();
        const ptrdiff_t n_e      = src_view->n_elements();
        auto            in       = src_view->elements()->data();
        auto            elems    = create_host_buffer<idx_t>(nxe, n_e);
        auto            out      = elems->data();
        for (int v = 0; v < nxe; ++v) {
            for (ptrdiff_t e = 0; e < n_e; ++e) {
                out[v][e] = new_local[in[v][e]];
            }
        }
        auto new_block = std::make_shared<Mesh::Block>();
        new_block->set_name(src_view->name());
        new_block->set_element_type(src_view->element_type());
        new_block->inherit_geom_map(src_view->geom_map());
        new_block->set_elements(elems);
        if (src->distributed()) {
            new_block->set_distributed_elements(src->n_elements_owned(),
                                                src->n_elements_shared(),
                                                src->n_elements_ghosts(),
                                                copy_host_buffer(src->element_mapping()),
                                                copy_host_buffer(src->aura_element_mapping()));
        }
        out_blocks.push_back(new_block);
    }

    auto ret = finish_mesh(mesh->comm(),
                           out_blocks,
                           points,
                           n_owned_sum,
                           n_owned,
                           n_shared,
                           n_ghosts,
                           n_aura,
                           node_mapping,
                           node_owner,
                           dist->n_elements_global(),
                           dist->n_elements_owned(),
                           dist->n_elements_shared(),
                           dist->n_elements_ghosts(),
                           copy_host_buffer(dist->element_mapping()),
                           copy_host_buffer(dist->aura_element_mapping()));

    SMESH_FREE(used);
    SMESH_FREE(uo);
    SMESH_FREE(ua);
    SMESH_FREE(sh);
    SMESH_FREE(new_local);
    return ret;
}

static int tet4_child_factor(const enum ElemType type) {
    if (type == HEX8) {
        return 24;
    }
    return MeshTransformsDistributed::conversion_factor(type, TET4);
}

static bool converts_to_tet4_mpi(const enum ElemType type) {
    return type == HEX8 || type == TET4 || type == WEDGE6 || type == PYRAMID5;
}

static void sort4_by_gid(large_idx_t *g, idx_t *l) {
    for (int i = 1; i < 4; ++i) {
        const large_idx_t xg = g[i];
        const idx_t       xl = l[i];
        int               j  = i;
        while (j > 0 && g[j - 1] > xg) {
            g[j] = g[j - 1];
            l[j] = l[j - 1];
            --j;
        }
        g[j] = xg;
        l[j] = xl;
    }
}

std::shared_ptr<Mesh>
MeshTransformsDistributed::convert_hex8_to_quality_tet4(const std::shared_ptr<Mesh> &mesh) {
    if (!mesh || !mesh->is_distributed()) {
        return nullptr;
    }
    auto            comm = mesh->comm();
    auto            dist = mesh->distributed();
    const int       rank = comm->rank();
    const int       size = comm->size();
    const int       sdim = mesh->spatial_dimension();
    const ptrdiff_t n_blocks = (ptrdiff_t)mesh->n_blocks();

    int bad = (sdim == 3) ? 0 : 1;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        if (!converts_to_tet4_mpi(mesh->element_type((block_idx_t)b))) {
            bad = 1;
        }
    }
    int bad_any = 0;
    if (MPI_Allreduce(&bad, &bad_any, 1, MPI_INT, MPI_MAX, comm->get()) != MPI_SUCCESS || bad_any) {
        if (bad) {
            fprintf(stderr, "HEX8→TET4: unsupported block or spatial dimension\n");
        }
        return nullptr;
    }

    const ptrdiff_t    n_coarse_local  = mesh->n_nodes();
    const ptrdiff_t    n_coarse_owned  = dist->n_nodes_owned();
    const ptrdiff_t    n_coarse_ons    = dist->n_nodes_owned_not_shared();
    const ptrdiff_t    n_coarse_ghosts = dist->n_nodes_ghosts();
    const ptrdiff_t    n_coarse_global = dist->n_nodes_global();
    const large_idx_t *coarse_nmap     = dist->node_mapping()->data();
    const int         *coarse_owner    = dist->node_owner()->data();
    auto               coarse_p        = mesh->points()->data();

    ptrdiff_t n_face_inc = 0;
    ptrdiff_t n_cell_inc = 0;
    ptrdiff_t n_hex_owned = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto block = mesh->block((size_t)b);
        if (block->element_type() != HEX8) {
            continue;
        }
        n_face_inc += block->n_elements() * 6;
        n_cell_inc += block->n_elements();
        n_hex_owned += block->n_elements_owned();
    }

    large_idx_t *face_keys = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_inc, 1) * 4 * sizeof(large_idx_t));
    large_idx_t *face_aux  = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_inc, 1) * sizeof(large_idx_t));
    idx_t       *face_loc  = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_inc, 1) * sizeof(idx_t));
    idx_t       *face_corners =
        (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_inc, 1) * 4 * sizeof(idx_t));
    large_idx_t *cell_keys = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_cell_inc, 1) * 4 * sizeof(large_idx_t));
    large_idx_t *cell_aux  = (large_idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_cell_inc, 1) * sizeof(large_idx_t));
    idx_t       *cell_loc  = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_cell_inc, 1) * sizeof(idx_t));
    idx_t       *cell_corners =
        (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_cell_inc, 1) * 8 * sizeof(idx_t));

    ptrdiff_t iface = 0;
    ptrdiff_t icell = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto block = mesh->block((size_t)b);
        if (block->element_type() != HEX8) {
            continue;
        }
        const ptrdiff_t n_owned = block->n_elements_owned();
        auto            soa     = block->elements()->data();
        for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
            const int from_owned = e < n_owned ? 1 : 0;
            idx_t     corner[8];
            for (int d = 0; d < 8; ++d) {
                corner[d] = soa[d][e];
            }
            for (int s = 0; s < 6; ++s) {
                const int  *fn = hex8_outward_face_nodes[s];
                large_idx_t g[4];
                idx_t       l[4];
                for (int k = 0; k < 4; ++k) {
                    l[k] = corner[fn[k]];
                    g[k] = coarse_nmap[l[k]];
                    face_corners[iface * 4 + k] = l[k];
                }
                sort4_by_gid(g, l);
                int owns_corner = 0;
                for (int k = 0; k < 4; ++k) {
                    owns_corner |= coarse_owner[l[k]] == rank;
                }
                face_keys[iface * 4 + 0] = g[0];
                face_keys[iface * 4 + 1] = g[1];
                face_keys[iface * 4 + 2] = g[2];
                face_keys[iface * 4 + 3] = g[3];
                face_aux[iface]          = ownership_claim(from_owned, owns_corner, rank, size);
                face_loc[iface]          = l[0];
                ++iface;
            }
            cell_keys[icell * 4 + 0] = local_elem_gid(*block, e);
            cell_keys[icell * 4 + 1] = (large_idx_t)b;
            cell_keys[icell * 4 + 2] = k_key_pad;
            cell_keys[icell * 4 + 3] = k_key_pad;
            cell_aux[icell]          = ownership_claim(from_owned, 0, rank, size);
            cell_loc[icell]          = corner[0];
            for (int d = 0; d < 8; ++d) {
                cell_corners[icell * 8 + d] = corner[d];
            }
            ++icell;
        }
    }

    ptrdiff_t    n_face_uniq      = 0;
    ptrdiff_t   *face_inc_to_uniq = nullptr;
    large_idx_t *face_gid         = nullptr;
    int         *face_owner       = nullptr;
    int         *face_shared      = nullptr;
    ptrdiff_t    n_faces_global   = 0;
    if (unique_inc_tuples(comm->get(),
                          n_coarse_global,
                          n_face_inc,
                          face_keys,
                          face_aux,
                          face_loc,
                          std::max<ptrdiff_t>(n_coarse_local, 1),
                          &n_face_uniq,
                          &face_inc_to_uniq,
                          &face_gid,
                          &face_owner,
                          &face_shared,
                          &n_faces_global) != SMESH_SUCCESS) {
        if (!face_gid) {
            SMESH_FREE(face_keys);
            SMESH_FREE(face_aux);
            SMESH_FREE(face_loc);
        }
        SMESH_FREE(face_corners);
        SMESH_FREE(cell_keys);
        SMESH_FREE(cell_aux);
        SMESH_FREE(cell_loc);
        SMESH_FREE(cell_corners);
        SMESH_FREE(face_inc_to_uniq);
        SMESH_FREE(face_gid);
        SMESH_FREE(face_owner);
        SMESH_FREE(face_shared);
        return nullptr;
    }

    ptrdiff_t    n_cell_uniq      = 0;
    ptrdiff_t   *cell_inc_to_uniq = nullptr;
    large_idx_t *cell_gid         = nullptr;
    int         *cell_owner       = nullptr;
    int         *cell_shared      = nullptr;
    ptrdiff_t    n_cells_global   = 0;
    if (unique_inc_tuples(comm->get(),
                          dist->n_elements_global(),
                          n_cell_inc,
                          cell_keys,
                          cell_aux,
                          cell_loc,
                          std::max<ptrdiff_t>(n_coarse_local, 1),
                          &n_cell_uniq,
                          &cell_inc_to_uniq,
                          &cell_gid,
                          &cell_owner,
                          &cell_shared,
                          &n_cells_global) != SMESH_SUCCESS) {
        if (!cell_gid) {
            SMESH_FREE(cell_keys);
            SMESH_FREE(cell_aux);
            SMESH_FREE(cell_loc);
        }
        SMESH_FREE(face_corners);
        SMESH_FREE(cell_corners);
        SMESH_FREE(face_inc_to_uniq);
        SMESH_FREE(face_gid);
        SMESH_FREE(face_owner);
        SMESH_FREE(face_shared);
        SMESH_FREE(cell_inc_to_uniq);
        SMESH_FREE(cell_gid);
        SMESH_FREE(cell_owner);
        SMESH_FREE(cell_shared);
        return nullptr;
    }

    ptrdiff_t n_hex_owned_sum = 0;
    if (MPI_Allreduce(&n_hex_owned, &n_hex_owned_sum, 1, mpi_type<ptrdiff_t>(), MPI_SUM, comm->get()) !=
            MPI_SUCCESS ||
        n_cells_global != n_hex_owned_sum) {
        fprintf(stderr, "HEX8→TET4: cell-center count %ld != owned hexes %ld\n",
                (long)n_cells_global, (long)n_hex_owned_sum);
        SMESH_FREE(face_corners);
        SMESH_FREE(cell_corners);
        SMESH_FREE(face_inc_to_uniq);
        SMESH_FREE(face_gid);
        SMESH_FREE(face_owner);
        SMESH_FREE(face_shared);
        SMESH_FREE(cell_inc_to_uniq);
        SMESH_FREE(cell_gid);
        SMESH_FREE(cell_owner);
        SMESH_FREE(cell_shared);
        return nullptr;
    }

    int *face_uo = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_face_uniq, 1), sizeof(int));
    int *face_ua = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_face_uniq, 1), sizeof(int));
    int *cell_uo = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_cell_uniq, 1), sizeof(int));
    int *cell_ua = (int *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_cell_uniq, 1), sizeof(int));
    idx_t *uniq_face_corners =
        (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_face_uniq, 1) * 4 * sizeof(idx_t));
    idx_t *uniq_cell_corners =
        (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_cell_uniq, 1) * 8 * sizeof(idx_t));

    iface = 0;
    icell = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto block = mesh->block((size_t)b);
        if (block->element_type() != HEX8) {
            continue;
        }
        const ptrdiff_t n_owned = block->n_elements_owned();
        for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
            const int from_owned = e < n_owned ? 1 : 0;
            for (int s = 0; s < 6; ++s) {
                const ptrdiff_t u = face_inc_to_uniq[iface];
                for (int k = 0; k < 4; ++k) {
                    uniq_face_corners[u * 4 + k] = face_corners[iface * 4 + k];
                }
                if (from_owned) {
                    face_uo[u] = 1;
                } else {
                    face_ua[u] = 1;
                }
                ++iface;
            }
            const ptrdiff_t u = cell_inc_to_uniq[icell];
            for (int d = 0; d < 8; ++d) {
                uniq_cell_corners[u * 8 + d] = cell_corners[icell * 8 + d];
            }
            if (from_owned) {
                cell_uo[u] = 1;
            } else {
                cell_ua[u] = 1;
            }
            ++icell;
        }
    }
    SMESH_FREE(face_corners);
    SMESH_FREE(cell_corners);
    face_corners = nullptr;
    cell_corners = nullptr;

    ptrdiff_t n_bkt[4];
    n_bkt[0] = n_coarse_ons;
    n_bkt[1] = n_coarse_owned - n_coarse_ons;
    n_bkt[2] = n_coarse_ghosts;
    n_bkt[3] = n_coarse_local - n_coarse_owned - n_coarse_ghosts;
    count_entity_nodes(n_face_uniq, 1, face_owner, face_shared, face_uo, face_ua, rank, n_bkt);
    count_entity_nodes(n_cell_uniq, 1, cell_owner, cell_shared, cell_uo, cell_ua, rank, n_bkt);

    ptrdiff_t off[5];
    off[0] = 0;
    for (int k = 0; k < 4; ++k) {
        off[k + 1] = off[k] + n_bkt[k];
    }
    const ptrdiff_t n_owned  = off[2];
    const ptrdiff_t n_shared = n_bkt[1];
    const ptrdiff_t n_ghosts = n_bkt[2];
    const ptrdiff_t n_aura   = n_bkt[3];
    const ptrdiff_t n_local  = off[4];
    int             overflow = n_local > (ptrdiff_t)std::numeric_limits<idx_t>::max() || n_bkt[3] < 0;
    int             overflow_any = 0;
    if (MPI_Allreduce(&overflow, &overflow_any, 1, MPI_INT, MPI_MAX, comm->get()) != MPI_SUCCESS ||
        overflow_any) {
        fprintf(stderr, "HEX8→TET4: local node count exceeds idx_t\n");
        SMESH_FREE(face_inc_to_uniq);
        SMESH_FREE(face_gid);
        SMESH_FREE(face_owner);
        SMESH_FREE(face_shared);
        SMESH_FREE(cell_inc_to_uniq);
        SMESH_FREE(cell_gid);
        SMESH_FREE(cell_owner);
        SMESH_FREE(cell_shared);
        SMESH_FREE(face_uo);
        SMESH_FREE(face_ua);
        SMESH_FREE(cell_uo);
        SMESH_FREE(cell_ua);
        SMESH_FREE(uniq_face_corners);
        SMESH_FREE(uniq_cell_corners);
        return nullptr;
    }

    auto         node_mapping = create_host_buffer<large_idx_t>((size_t)n_local);
    auto         node_owner   = create_host_buffer<int>((size_t)n_local);
    large_idx_t *nmap         = node_mapping->data();
    int         *nown         = node_owner->data();
    auto         points       = create_host_buffer<geom_t>((size_t)sdim, (size_t)n_local);
    auto         p            = points->data();
    idx_t       *corner_ss    = (idx_t *)SMESH_ALLOC((size_t)std::max<ptrdiff_t>(n_coarse_local, 1) * sizeof(idx_t));
    idx_t       *face_ss      = (idx_t *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_face_uniq, 1), sizeof(idx_t));
    idx_t       *cell_ss      = (idx_t *)SMESH_CALLOC((size_t)std::max<ptrdiff_t>(n_cell_uniq, 1), sizeof(idx_t));

    ptrdiff_t cur[4] = {off[0], off[1], off[2], off[3]};
    for (ptrdiff_t i = 0; i < n_coarse_local; ++i) {
        const int b = (i < n_coarse_ons) ? 0 : (i < n_coarse_owned) ? 1 : (i < n_coarse_owned + n_coarse_ghosts) ? 2 : 3;
        const ptrdiff_t w = cur[b]++;
        nmap[w]           = coarse_nmap[i];
        nown[w]           = coarse_owner[i];
        corner_ss[i]      = (idx_t)w;
        for (int d = 0; d < sdim; ++d) {
            p[d][w] = coarse_p[d][i];
        }
    }

    const geom_t    inv4 = (geom_t)0.25;
    const geom_t    inv8 = (geom_t)0.125;
    large_idx_t    *face_node_gid = alloc_entity_node_gids(n_face_uniq, 1);
    for (ptrdiff_t u = 0; u < n_face_uniq; ++u) {
        face_node_gid[u] = (large_idx_t)n_coarse_global + face_gid[u];
    }
    pack_entity_nodes(n_face_uniq, 1, face_node_gid, face_owner, face_shared, face_uo, face_ua, rank, cur, nmap, nown, face_ss);
    for (ptrdiff_t u = 0; u < n_face_uniq; ++u) {
        if (!face_uo[u] && !face_ua[u]) {
            continue;
        }
        const idx_t w = face_ss[u];
        for (int d = 0; d < sdim; ++d) {
            geom_t acc = 0;
            for (int k = 0; k < 4; ++k) {
                acc += coarse_p[d][uniq_face_corners[u * 4 + k]];
            }
            p[d][w] = acc * inv4;
        }
    }

    large_idx_t *cell_node_gid = alloc_entity_node_gids(n_cell_uniq, 1);
    for (ptrdiff_t u = 0; u < n_cell_uniq; ++u) {
        cell_node_gid[u] = (large_idx_t)n_coarse_global + (large_idx_t)n_faces_global + cell_gid[u];
    }
    pack_entity_nodes(n_cell_uniq, 1, cell_node_gid, cell_owner, cell_shared, cell_uo, cell_ua, rank, cur, nmap, nown, cell_ss);
    for (ptrdiff_t u = 0; u < n_cell_uniq; ++u) {
        if (!cell_uo[u] && !cell_ua[u]) {
            continue;
        }
        const idx_t w = cell_ss[u];
        for (int d = 0; d < sdim; ++d) {
            geom_t acc = 0;
            for (int k = 0; k < 8; ++k) {
                acc += coarse_p[d][uniq_cell_corners[u * 8 + k]];
            }
            p[d][w] = acc * inv8;
        }
    }

    int local_fmin = 0;
    int local_fmax = 0;
    bool any_block = false;
    ptrdiff_t n_elem_owned  = 0;
    ptrdiff_t n_elem_shared = 0;
    ptrdiff_t n_elem_ghosts = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto      block  = mesh->block((size_t)b);
        const int factor = tet4_child_factor(block->element_type());
        if (!any_block) {
            local_fmin = factor;
            local_fmax = factor;
            any_block  = true;
        } else {
            local_fmin = std::min(local_fmin, factor);
            local_fmax = std::max(local_fmax, factor);
        }
        n_elem_owned += block->n_elements_owned() * (ptrdiff_t)factor;
        n_elem_shared += block->n_elements_shared() * (ptrdiff_t)factor;
        n_elem_ghosts += block->n_elements_ghosts() * (ptrdiff_t)factor;
    }
    const int fmin_send = any_block ? local_fmin : std::numeric_limits<int>::max();
    const int fmax_send = any_block ? local_fmax : 0;
    int       gmin      = 0;
    int       gmax      = 0;
    MPI_Allreduce(&fmin_send, &gmin, 1, MPI_INT, MPI_MIN, comm->get());
    MPI_Allreduce(&fmax_send, &gmax, 1, MPI_INT, MPI_MAX, comm->get());
    const bool      uniform = (gmin == gmax);
    const int       uniform_factor = uniform ? gmin : 0;
    ptrdiff_t       n_elem_global  = 0;
    MPI_Allreduce(&n_elem_owned, &n_elem_global, 1, mpi_type<ptrdiff_t>(), MPI_SUM, comm->get());

    std::vector<std::shared_ptr<Mesh::Block>> blocks;
    blocks.reserve((size_t)n_blocks);
    iface = 0;
    icell = 0;
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        auto            src    = mesh->block((size_t)b);
        const ptrdiff_t n_e    = src->n_elements();
        const int       factor = tet4_child_factor(src->element_type());
        auto            soa    = src->elements()->data();
        auto            out    = create_host_buffer<idx_t>(4, (size_t)n_e * (size_t)factor);
        auto            o      = out->data();
        if (src->element_type() == HEX8) {
            for (ptrdiff_t e = 0; e < n_e; ++e) {
                idx_t corner[8];
                idx_t fc[6];
                for (int d = 0; d < 8; ++d) {
                    corner[d] = corner_ss[soa[d][e]];
                }
                for (int s = 0; s < 6; ++s) {
                    fc[s] = face_ss[face_inc_to_uniq[iface++]];
                }
                const idx_t cell = cell_ss[cell_inc_to_uniq[icell++]];
                mesh_hex8_emit_24_tet4<idx_t>(corner, fc, cell, o, e * 24);
            }
        } else if (src->element_type() == TET4) {
            for (int v = 0; v < 4; ++v) {
                for (ptrdiff_t e = 0; e < n_e; ++e) {
                    o[v][e] = corner_ss[soa[v][e]];
                }
            }
        } else {
            const int nxe = src->n_nodes_per_element();
            auto      mapped = create_host_buffer<idx_t>(nxe, (size_t)n_e);
            auto      md     = mapped->data();
            for (int v = 0; v < nxe; ++v) {
                for (ptrdiff_t e = 0; e < n_e; ++e) {
                    md[v][e] = corner_ss[soa[v][e]];
                }
            }
            if (src->element_type() == WEDGE6) {
                mesh_wedge6_to_3x_tet4<idx_t>(n_e, md, o);
            } else {
                mesh_pyramid5_to_2x_tet4<idx_t>(n_e, md, o);
            }
        }
        auto new_block = std::make_shared<Mesh::Block>();
        new_block->set_name(src->name());
        new_block->set_element_type(TET4);
        new_block->inherit_geom_map(src->geom_map());
        new_block->set_elements(out);
        expand_block_from(*src, *new_block, factor);
        blocks.push_back(new_block);
    }

    SharedBuffer<large_idx_t> emap;
    SharedBuffer<large_idx_t> aura_emap;
    if (uniform) {
        emap = expand_mapping(dist->element_mapping(), dist->n_elements_owned(), uniform_factor);
        aura_emap = expand_mapping(dist->aura_element_mapping(), dist->n_elements_ghosts(), uniform_factor);
    } else {
        emap      = create_host_buffer<large_idx_t>((size_t)std::max<ptrdiff_t>(n_elem_owned, 0));
        aura_emap = create_host_buffer<large_idx_t>((size_t)std::max<ptrdiff_t>(n_elem_ghosts, 0));
        ptrdiff_t io = 0;
        ptrdiff_t ia = 0;
        for (ptrdiff_t b = 0; b < n_blocks; ++b) {
            auto block = blocks[(size_t)b];
            if (block->element_mapping() && block->n_elements_owned() > 0) {
                const ptrdiff_t n = block->n_elements_owned();
                std::memcpy(emap->data() + io, block->element_mapping()->data(), (size_t)n * sizeof(large_idx_t));
                io += n;
            }
            if (block->aura_element_mapping() && block->n_elements_ghosts() > 0) {
                const ptrdiff_t n = block->n_elements_ghosts();
                std::memcpy(aura_emap->data() + ia,
                            block->aura_element_mapping()->data(),
                            (size_t)n * sizeof(large_idx_t));
                ia += n;
            }
        }
    }

    const ptrdiff_t n_global_nodes = n_coarse_global + n_faces_global + n_cells_global;
    auto            ret            = finish_mesh(comm,
                           blocks,
                           points,
                           n_global_nodes,
                           n_owned,
                           n_shared,
                           n_ghosts,
                           n_aura,
                           node_mapping,
                           node_owner,
                           n_elem_global,
                           n_elem_owned,
                           n_elem_shared,
                           n_elem_ghosts,
                           emap,
                           aura_emap);
    if (ret && copy_meta_through_convert(mesh, ret, corner_ss, n_coarse_local) != SMESH_SUCCESS) {
        ret = nullptr;
    }

    SMESH_FREE(face_inc_to_uniq);
    SMESH_FREE(face_gid);
    SMESH_FREE(face_owner);
    SMESH_FREE(face_shared);
    SMESH_FREE(cell_inc_to_uniq);
    SMESH_FREE(cell_gid);
    SMESH_FREE(cell_owner);
    SMESH_FREE(cell_shared);
    SMESH_FREE(face_uo);
    SMESH_FREE(face_ua);
    SMESH_FREE(cell_uo);
    SMESH_FREE(cell_ua);
    SMESH_FREE(uniq_face_corners);
    SMESH_FREE(uniq_cell_corners);
    SMESH_FREE(corner_ss);
    SMESH_FREE(face_ss);
    SMESH_FREE(cell_ss);
    SMESH_FREE(face_node_gid);
    SMESH_FREE(cell_node_gid);
    return ret;
}

}  // namespace smesh

#endif


