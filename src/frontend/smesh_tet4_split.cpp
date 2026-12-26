#include "smesh_tet4_split.hpp"

#include "smesh_conversion.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_tracer.hpp"

#ifdef SMESH_ENABLE_MPI
#include "smesh_alltoallv.impl.hpp"
#include "smesh_decompose.hpp"
#include "smesh_distributed_base.hpp"
#endif

#include <algorithm>
#include <cstdio>

namespace smesh {

#ifdef SMESH_ENABLE_MPI
/// found[i]: whether one of the ranks has queries[i] among its triangles. The rank of the first, smallest
/// corner answers.
static int find_triangles(MPI_Comm                                     comm,
                          const ptrdiff_t                              n_nodes_global,
                          const std::vector<TriangleKey<large_idx_t>> &triangles,
                          const std::vector<TriangleKey<large_idx_t>> &queries,
                          std::vector<char>                           &found) {
    int size = 1;
    MPI_Comm_size(comm, &size);
    using Keys                  = std::vector<TriangleKey<large_idx_t>>;
    constexpr i64   max_chunk   = static_cast<i64>(1) << 20;
    const ptrdiff_t n_space_pad = std::max<ptrdiff_t>(n_nodes_global, size);

    // The keys at the ranks that answer for them; `slot` is where each one was sent from
    const auto route = [&](const Keys              &keys,
                           std::vector<i64>        &send_count,
                           std::vector<i64>        &send_displs,
                           std::vector<i64>        &recv_count,
                           std::vector<i64>        &recv_displs,
                           std::vector<ptrdiff_t>  &slot,
                           Keys                    &recv) {
        const auto owner = [&](const TriangleKey<large_idx_t> &key) { return rank_owner(n_space_pad, (ptrdiff_t)key[0], size); };
        send_count.assign((size_t)size, 0);
        recv_count.assign((size_t)size, 0);
        send_displs.assign((size_t)size + 1, 0);
        recv_displs.assign((size_t)size + 1, 0);
        for (const auto &key : keys) {
            send_count[(size_t)owner(key)]++;
        }
        SMESH_MPI_CATCH(MPI_Alltoall(send_count.data(), 1, mpi_type<i64>(), recv_count.data(), 1, mpi_type<i64>(), comm));
        for (int r = 0; r < size; ++r) {
            send_displs[(size_t)r + 1] = send_displs[(size_t)r] + send_count[(size_t)r];
            recv_displs[(size_t)r + 1] = recv_displs[(size_t)r] + recv_count[(size_t)r];
        }
        Keys             send(keys.size());
        std::vector<i64> next(send_displs.begin(), send_displs.end() - 1);
        slot.resize(keys.size());
        for (size_t i = 0; i < keys.size(); ++i) {
            slot[i]               = (ptrdiff_t)next[(size_t)owner(keys[i])]++;
            send[(size_t)slot[i]] = keys[i];
        }
        recv.resize((size_t)recv_displs[(size_t)size]);
        return all_to_allv_64v(reinterpret_cast<const large_idx_t *>(send.data()),
                               send_count.data(),
                               send_displs.data(),
                               reinterpret_cast<large_idx_t *>(recv.data()),
                               recv_count.data(),
                               recv_displs.data(),
                               3,
                               comm,
                               max_chunk);
    };

    std::vector<i64>       send_count, send_displs, recv_count, recv_displs;
    std::vector<ptrdiff_t> slot;
    Keys                   here, asked;
    if (route(triangles, send_count, send_displs, recv_count, recv_displs, slot, here) != SMESH_SUCCESS ||
        route(queries, send_count, send_displs, recv_count, recv_displs, slot, asked) != SMESH_SUCCESS) {
        return SMESH_FAILURE;
    }
    std::sort(here.begin(), here.end());

    std::vector<int> answer(asked.size()), reply(queries.size());
    for (size_t i = 0; i < asked.size(); ++i) {
        answer[i] = std::binary_search(here.begin(), here.end(), asked[i]);
    }
    if (all_to_allv_64v(answer.data(),
                        recv_count.data(),
                        recv_displs.data(),
                        reply.data(),
                        send_count.data(),
                        send_displs.data(),
                        1,
                        comm,
                        max_chunk) != SMESH_SUCCESS) {
        return SMESH_FAILURE;
    }
    for (size_t i = 0; i < queries.size(); ++i) {
        found[i] = (char)reply[(size_t)slot[i]];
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
                    return find_triangles(mesh.comm()->get(), dist->n_nodes_global(), triangles, queries, found);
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
    bool         tets     = false;
    for (size_t b = 0; b < n_blocks; ++b) {
        tets |= mesh.element_type(static_cast<block_idx_t>(b)) == TET4;
    }
    CutQuads cut;
    if (tets && find_cut_quads(mesh, cut) != SMESH_SUCCESS) {
        return SMESH_FAILURE;
    }

    const large_idx_t *const mapping = mesh.is_distributed() ? mesh.distributed()->node_mapping()->data() : nullptr;
    const int *const         wedge   = wedge6_split_of_cuts();
    ptrdiff_t                n_bad   = 0;
    splits.assign(n_blocks, nullptr);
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
        splits[b]                = create_host_buffer<i16>((size_t)n);
        i16 *const split         = splits[b]->data();
        for (ptrdiff_t e = 0; e < n; ++e) {
            int cuts = 0, n_quads = 0;
            for (int s = 0; s < ns; ++s) {
                if (lst.nnxs_side[s] != 4) {
                    continue;
                }
                int c = tets ? cut[b][(size_t)(e * ns + s)] : (int)QUAD_WHOLE;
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
            split[e] = (i16)(type == WEDGE6 ? wedge[cuts] : cuts);
            n_bad += split[e] < 0;
        }
    }
#ifdef SMESH_ENABLE_MPI
    if (mesh.is_distributed()) {
        SMESH_MPI_CATCH(MPI_Allreduce(MPI_IN_PLACE, &n_bad, 1, mpi_type<ptrdiff_t>(), MPI_SUM, mesh.comm()->get()));
    }
#endif
    if (n_bad) {
        std::fprintf(stderr, "Conversion to TET4: tetrahedra cut the sides of %ld prisms so that no three tetrahedra fill them\n", (long)n_bad);
        return SMESH_FAILURE;
    }
    return SMESH_SUCCESS;
}

int tet4_split_side(const enum ElemType type, const int split, const int lfi, int out[2][2]) {
    if (type == HEX8) {
        if (lfi < 0 || lfi > 5) {
            return -1;
        }
        for (int t = 0; t < 2; ++t) {
            out[t][0] = 2 * lfi + t;
            out[t][1] = 3;
        }
        return 2;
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
