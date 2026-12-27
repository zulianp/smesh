#include "smesh_tet4_split.hpp"

#include "smesh_conversion.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_side_claims.hpp"
#include "smesh_tracer.hpp"

#ifdef SMESH_ENABLE_MPI
#include "smesh_distributed_base.hpp"
#endif

#include <algorithm>

namespace smesh {

#ifdef SMESH_ENABLE_MPI
/// found[i]: whether one of the ranks has queries[i] among its triangles.
static int find_triangles(const Mesh                                  &mesh,
                          const std::vector<TriangleKey<large_idx_t>> &triangles,
                          const std::vector<TriangleKey<large_idx_t>> &queries,
                          std::vector<char>                           &found) {
    std::vector<SideClaim>   claims;
    std::vector<large_idx_t> smallest;
    claims.reserve(triangles.size() + queries.size());
    for (const auto &t : triangles) {
        claims.push_back({{t[0], t[1], t[2], SideClaim::no_corner}, 0});
    }
    for (const auto &t : queries) {
        claims.push_back({{t[0], t[1], t[2], SideClaim::no_corner}, 1});
    }
    if (smallest_side_claims(mesh, claims, smallest) != SMESH_SUCCESS) {
        return SMESH_FAILURE;
    }
    for (size_t i = 0; i < queries.size(); ++i) {
        found[i] = smallest[triangles.size() + i] == 0;
    }
    return SMESH_SUCCESS;
}
#endif

int find_cut_quads(Mesh &mesh, CutQuads &cut) {
    const size_t                             n_blocks = mesh.n_blocks();
    std::vector<enum ElemType>               types(n_blocks);
    std::vector<ptrdiff_t>                   n_elements(n_blocks), n_owned(n_blocks);
    std::vector<const idx_t *const *>        elements(n_blocks);
    std::vector<SharedBuffer<element_idx_t>> tables(n_blocks);
    std::vector<const element_idx_t *>       hft(n_blocks);
    for (size_t b = 0; b < n_blocks; ++b) {
        const block_idx_t id = static_cast<block_idx_t>(b);
        types[b]             = mesh.element_type(id);
        n_elements[b]        = mesh.n_elements(id);
        n_owned[b]           = mesh.is_distributed() ? mesh.block(b)->n_elements_owned() : n_elements[b];
        elements[b]          = mesh.elements(id)->data();
        tables[b]            = mesh.half_face_table(id);
        if (!tables[b]) {
            SMESH_ERROR("find_cut_quads: no neighbours for block %d\n", (int)b);
            return SMESH_FAILURE;
        }
        hft[b] = tables[b]->data();
    }

#ifdef SMESH_ENABLE_MPI
    if (mesh.is_distributed()) {
        using Keys                 = std::vector<TriangleKey<large_idx_t>>;
        const auto         dist    = mesh.distributed();
        const large_idx_t *mapping = dist->node_mapping()->data();
        return find_cut_quads<large_idx_t>(
                (ptrdiff_t)n_blocks,
                types.data(),
                n_elements.data(),
                n_owned.data(),
                elements.data(),
                hft.data(),
                [mapping](const idx_t node) { return mapping[node]; },
                [&](const Keys &triangles, const Keys &queries, std::vector<char> &found) {
                    return find_triangles(mesh, triangles, queries, found);
                },
                cut);
    }
#endif
    using Keys = std::vector<TriangleKey<idx_t>>;
    return find_cut_quads<idx_t>(
            (ptrdiff_t)n_blocks,
            types.data(),
            n_elements.data(),
            n_owned.data(),
            elements.data(),
            hft.data(),
            [](const idx_t node) { return node; },
            [](Keys &triangles, const Keys &queries, std::vector<char> &found) {
                std::sort(triangles.begin(), triangles.end());
                for (size_t i = 0; i < queries.size(); ++i) {
                    found[i] = std::binary_search(triangles.begin(), triangles.end(), queries[i]);
                }
                return SMESH_SUCCESS;
            },
            cut);
}

bool has_cut_quads(const CutQuads &cut) {
    for (const auto &block : cut) {
        if (std::any_of(block.begin(), block.end(), [](const char c) { return c != QUAD_WHOLE; })) {
            return true;
        }
    }
    return false;
}

bool has_only_hex8(const Mesh &mesh) {
    for (size_t b = 0; b < mesh.n_blocks(); ++b) {
        if (mesh.element_type(static_cast<block_idx_t>(b)) != HEX8) {
            return false;
        }
    }
    return true;
}

/// The row of wedge6_tet4_local by the cuts of the quadrilateral sides 0, 1, 2: bit s where side s is cut along
/// its corners 1-3. -1 for the two choices of cuts that go around the prism.
static const int *wedge6_split_of_cuts() {
    struct Table {
        int split[8];
        Table() {
            LocalSideTable lst;
            lst.fill(WEDGE6);
            std::fill(split, split + 8, -1);
            for (int c = 0; c < 12; ++c) {
                int cuts = 0;
                for (int s = 0; s < 3; ++s) {
                    for (int t = 0; t < 3; ++t) {
                        const int *const tet = &wedge6_tet4_local[c][4 * t];
                        if (std::find(tet, tet + 4, lst(s, 1)) != tet + 4 && std::find(tet, tet + 4, lst(s, 3)) != tet + 4) {
                            cuts |= 1 << s;
                        }
                    }
                }
                split[cuts] = c;
            }
        }
    };
    static const Table table;
    return table.split;
}

int create_tet4_splits(Mesh &mesh, Tet4Splits &splits) {
    SMESH_TRACE_SCOPE("create_tet4_splits");
    const size_t n_blocks = mesh.n_blocks();
    CutQuads     cut;
    if (find_cut_quads(mesh, cut) != SMESH_SUCCESS) {
        return SMESH_FAILURE;
    }

    const large_idx_t *const mapping = mesh.is_distributed() ? mesh.distributed()->node_mapping()->data() : nullptr;
    const int *const         wedge   = wedge6_split_of_cuts();
    std::vector<int>         centre(n_blocks, 0);
    splits.assign(n_blocks, {});
    for (size_t b = 0; b < n_blocks; ++b) {
        const block_idx_t   id   = static_cast<block_idx_t>(b);
        const enum ElemType type = mesh.element_type(id);
        if (type == TET4) {
            continue;
        }
        LocalSideTable lst;
        if (lst.fill(type) != SMESH_SUCCESS) {
            LocalSideTable::report_unsupported("create_tet4_splits", type);
            return SMESH_FAILURE;
        }
        const int       ns       = elem_num_sides(type);
        const ptrdiff_t n        = mesh.n_elements(id);
        const auto      elements = mesh.elements(id)->data();
        splits[b].of             = create_host_buffer<i16>((size_t)n);
        i16 *const split         = splits[b].of->data();
        centre[b]                = type == HEX8;
        for (ptrdiff_t e = 0; e < n; ++e) {
            int cuts = 0, n_quads = 0;
            for (int s = 0; s < ns; ++s) {
                if (lst.nnxs_side[s] != 4) {
                    continue;
                }
                int c = cut[b][(size_t)(e * ns + s)];
                if (c == QUAD_WHOLE) {
                    int         smallest = 0;
                    large_idx_t least    = 0;
                    for (int k = 0; k < 4; ++k) {
                        const idx_t       node   = elements[lst(s, k)][e];
                        const large_idx_t number = mapping ? mapping[node] : (large_idx_t)node;
                        if (k == 0 || number < least) {
                            least    = number;
                            smallest = k;
                        }
                    }
                    c = smallest % 2 == 0 ? QUAD_CUT_02 : QUAD_CUT_13;
                }
                cuts |= (c == QUAD_CUT_13) << n_quads++;
            }
            split[e] = (i16)cuts;
            centre[b] |= type == WEDGE6 && wedge[cuts] < 0;
        }
    }
#ifdef SMESH_ENABLE_MPI
    if (mesh.is_distributed()) {
        SMESH_MPI_CATCH(MPI_Allreduce(MPI_IN_PLACE, centre.data(), (int)n_blocks, MPI_INT, MPI_MAX, mesh.comm()->get()));
    }
#endif
    for (size_t b = 0; b < n_blocks; ++b) {
        splits[b].centre = centre[b];
        if (!centre[b] && mesh.element_type(static_cast<block_idx_t>(b)) == WEDGE6) {
            i16 *const split = splits[b].of->data();
            for (size_t e = 0; e < splits[b].of->size(); ++e) {
                split[e] = (i16)wedge[split[e]];
            }
        }
    }
    return SMESH_SUCCESS;
}

int tet4_split_side(const enum ElemType type, const bool centre, const int split, const int lfi, int out[2][2]) {
    if (centre) {
        const int n_quads = type == HEX8 ? 6 : 3;
        const int n       = lfi < n_quads ? 2 : 1;
        if (lfi < 0 || lfi >= elem_num_sides(type)) {
            return -1;
        }
        for (int t = 0; t < n; ++t) {
            out[t][0] = (lfi < n_quads ? 2 * lfi : n_quads + lfi) + t;
            out[t][1] = 3;
        }
        return n;
    }
    if ((type != WEDGE6 && type != PYRAMID5) || lfi < 0 || lfi > 4) {
        return -1;
    }

    LocalSideTable sides, tet_sides;
    sides.fill(type);
    tet_sides.fill(TET4);
    const int *const tets   = type == WEDGE6 ? wedge6_tet4_local[split] : pyramid5_tet4_local[split];
    const int        n_tets = type == WEDGE6 ? 3 : 2;
    int              n      = 0;
    for (int t = 0; t < n_tets; ++t) {
        for (int f = 0; f < 4; ++f) {
            int on = 0;
            for (int k = 0; k < 3; ++k) {
                for (int j = 0; j < sides.nnxs_side[lfi]; ++j) {
                    on += sides(lfi, j) == tets[4 * t + tet_sides(f, k)];
                }
            }
            if (on == 3 && n < 2) {
                out[n][0] = t;
                out[n][1] = f;
                ++n;
            }
        }
    }
    return n == sides.nnxs_side[lfi] - 2 ? n : -1;
}

}  // namespace smesh
