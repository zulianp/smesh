#ifndef SMESH_SSMIXED_GRAPH_IMPL_HPP
#define SMESH_SSMIXED_GRAPH_IMPL_HPP

#include "smesh_ssmixed_graph.hpp"
#include "smesh_neighbor_buffers.hpp"

#include "smesh_adjacency.hpp"
#include "smesh_alloc.hpp"
#include "smesh_elem_type.hpp"
#include "smesh_multiblock_graph.hpp"
#include "smesh_search.hpp"
#include "smesh_sort.hpp"
#include "smesh_sshex8.hpp"
#include "smesh_sstet4.hpp"

#include <algorithm>

namespace smesh {

    static int mixed_hex8_edge_connectivity[8][3] = {{1, 3, 4},
                                                     {0, 2, 5},
                                                     {1, 3, 6},
                                                     {0, 2, 7},
                                                     {0, 5, 7},
                                                     {1, 4, 6},
                                                     {2, 5, 7},
                                                     {3, 4, 6}};

    static int mixed_tet4_edge_connectivity[4][3] = {{1, 2, 3}, {0, 2, 3}, {0, 1, 3}, {0, 1, 2}};

    template <typename idx_t>
    static void mixed_write_hex_owned_edges(const int                                               L,
                                            const ptrdiff_t                                         e,
                                            const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT m_elements,
                                            const idx_t *const                                      rowptr,
                                            const idx_t *const                                      colidx,
                                            const idx_t *const                                      edge_idx,
                                            const int *const                                        lagr_to_proteus_corners,
                                            int *const *const                                       coords,
                                            const idx_t                                             index_base,
                                            const int                                               nxedge,
                                            idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT       elements) {
        idx_t nodes[8];
        for (int d = 0; d < 8; d++) {
            nodes[d] = m_elements[d][e];
        }

        for (int d1 = 0; d1 < 8; d1++) {
            const idx_t        node1     = nodes[d1];
            const idx_t *const columns   = &colidx[rowptr[node1]];
            const idx_t *const edge_view = &edge_idx[rowptr[node1]];

            idx_t g_neigh[3];
            for (int k = 0; k < 3; k++) {
                g_neigh[k] = nodes[mixed_hex8_edge_connectivity[d1][k]];
            }

            idx_t offsets[3];
            find<3>(g_neigh, columns, static_cast<int>(rowptr[node1 + 1] - rowptr[node1]), offsets);
            idx_t g_edges[3];
            for (int d = 0; d < 3; d++) {
                g_edges[d] = edge_view[offsets[d]];
            }

            for (int d2 = 0; d2 < 3; d2++) {
                const idx_t node2 = g_neigh[d2];
                if (node1 > node2) {
                    continue;
                }

                const int lid1 = lagr_to_proteus_corners[d1];
                const int lid2 = lagr_to_proteus_corners[mixed_hex8_edge_connectivity[d1][d2]];

                int start[3], len[3], dir[3];
                for (int d = 0; d < 3; d++) {
                    start[d] = coords[d][lid1];
                }
                for (int d = 0; d < 3; d++) {
                    int x  = coords[d][lid2] - coords[d][lid1];
                    dir[d] = 1;
                    len[d] = 1;
                    if (x > 0) {
                        x -= 1;
                        len[d]   = x;
                        start[d] = 1;
                    } else if (x < 0) {
                        x += 1;
                        len[d]   = x;
                        dir[d]   = -1;
                        start[d] = L - 1;
                    }
                }

                const idx_t edge_start = index_base + g_edges[d2] * static_cast<idx_t>(nxedge);
                int         en         = 0;
                for (int zi = 0; zi != len[2]; zi += dir[2]) {
                    for (int yi = 0; yi != len[1]; yi += dir[1]) {
                        for (int xi = 0; xi != len[0]; xi += dir[0]) {
                            const int lidx_edge     = sshex8_lidx(L, start[0] + xi, start[1] + yi, start[2] + zi);
                            elements[lidx_edge][e] = edge_start + en;
                            en += 1;
                        }
                    }
                }
            }
        }
    }

    template <typename idx_t>
    static void mixed_write_tet_owned_edges(const int                                               L,
                                            const ptrdiff_t                                         e,
                                            const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT m_elements,
                                            const idx_t *const                                      rowptr,
                                            const idx_t *const                                      colidx,
                                            const idx_t *const                                      edge_idx,
                                            const int *const                                        lagr_to_proteus_corners,
                                            int *const *const                                       coords,
                                            const idx_t                                             index_base,
                                            const int                                               nxedge,
                                            idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT       elements) {
        idx_t nodes[4];
        for (int d = 0; d < 4; d++) {
            nodes[d] = m_elements[d][e];
        }

        for (int d1 = 0; d1 < 4; d1++) {
            const idx_t        node1     = nodes[d1];
            const idx_t *const columns   = &colidx[rowptr[node1]];
            const idx_t *const edge_view = &edge_idx[rowptr[node1]];

            idx_t g_neigh[3];
            for (int k = 0; k < 3; k++) {
                g_neigh[k] = nodes[mixed_tet4_edge_connectivity[d1][k]];
            }

            idx_t offsets[3];
            find<3>(g_neigh, columns, static_cast<int>(rowptr[node1 + 1] - rowptr[node1]), offsets);

            for (int d2 = 0; d2 < 3; d2++) {
                const idx_t node2 = g_neigh[d2];
                if (node1 > node2) {
                    continue;
                }

                const int lid1 = lagr_to_proteus_corners[d1];
                const int lid2 = lagr_to_proteus_corners[mixed_tet4_edge_connectivity[d1][d2]];

                int P1[3], P2[3];
                for (int d = 0; d < 3; d++) {
                    P1[d] = coords[d][lid1];
                    P2[d] = coords[d][lid2];
                }

                const idx_t edge_start = index_base + edge_view[offsets[d2]] * static_cast<idx_t>(nxedge);
                for (int t = 1; t < L; ++t) {
                    const int xi   = (P1[0] * (L - t) + P2[0] * t) / L;
                    const int yi   = (P1[1] * (L - t) + P2[1] * t) / L;
                    const int zi   = (P1[2] * (L - t) + P2[2] * t) / L;
                    const int lidx = sstet4_lidx(L, xi, yi, zi);
                    elements[lidx][e] = edge_start + (t - 1);
                }
            }
        }
    }

}  // namespace smesh

#endif
