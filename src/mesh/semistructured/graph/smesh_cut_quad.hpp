#ifndef SMESH_CUT_QUAD_HPP
#define SMESH_CUT_QUAD_HPP

#include "smesh_adjacency.hpp"
#include "smesh_base.hpp"
#include "smesh_elem_type.hpp"
#include "smesh_types.hpp"

#include <algorithm>
#include <array>
#include <vector>

namespace smesh {

/// A quadrilateral side on which triangular sides of other elements lie, as where hexahedra meet tetrahedra:
/// they cut it along a diagonal. Refined, it has the nodes of that edge and of the two triangles, none of
/// its own.
enum CutQuad { QUAD_WHOLE = 0, QUAD_CUT_02 = 1, QUAD_CUT_13 = 2 };

/// Per CutQuad the diagonal and the triangles, by the side's corners in the order of LocalSideTable.
inline constexpr int cut_quad_edge[3][2]        = {{0, 0}, {0, 2}, {1, 3}};
inline constexpr int cut_quad_triangle[3][2][3] = {{{0, 0, 0}, {0, 0, 0}}, {{0, 1, 2}, {0, 2, 3}}, {{1, 2, 3}, {1, 3, 0}}};

/// A CutQuad per element and side of each block, elements first.
using CutQuads = std::vector<std::vector<char>>;

template <typename gid_t>
using TriangleKey = std::array<gid_t, 3>;

/// Finds the cut sides of all the elements. `gid` gives a node's id in the whole mesh. `find(triangles,
/// queries, found)` says of each query whether it is one of the triangles: the sides without a neighbour of
/// the first n_owned elements of each block, on this rank and, where the mesh is distributed, on the others.
template <typename gid_t, typename idx_t, typename gid_fn, typename find_fn>
int find_cut_quads(const ptrdiff_t                                                               n_blocks,
                   const enum ElemType *const                                                    block_types,
                   const ptrdiff_t *const                                                        n_elements,
                   const ptrdiff_t *const                                                        n_owned,
                   const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT *const SMESH_RESTRICT elements,
                   const element_idx_t *const *const                                             hft,
                   const gid_fn                                                                  gid,
                   const find_fn                                                                 find,
                   CutQuads                                                                     &cut) {
    std::vector<TriangleKey<gid_t>> triangles, queries;
    std::vector<char *>             asked;

    cut.assign(static_cast<size_t>(n_blocks), {});
    for (ptrdiff_t b = 0; b < n_blocks; ++b) {
        LocalSideTable lst;
        if (lst.fill(block_types[b]) != SMESH_SUCCESS) {
            LocalSideTable::report_unsupported("find_cut_quads", block_types[b]);
            return SMESH_FAILURE;
        }
        const int ns = elem_num_sides(block_types[b]);
        cut[b].assign(static_cast<size_t>(n_elements[b] * ns), QUAD_WHOLE);

        for (ptrdiff_t e = 0; e < n_elements[b]; ++e) {
            for (int s = 0; s < ns; ++s) {
                if (hft[b][e * ns + s] != invalid_idx<element_idx_t>()) {
                    continue;
                }
                const auto key = [&](const int i, const int j, const int k) {
                    TriangleKey<gid_t> ret = {
                            gid(elements[b][lst(s, i)][e]), gid(elements[b][lst(s, j)][e]), gid(elements[b][lst(s, k)][e])};
                    std::sort(ret.begin(), ret.end());
                    return ret;
                };
                if (lst.nnxs_side[s] == 3) {
                    if (e < n_owned[b]) {
                        triangles.push_back(key(0, 1, 2));
                    }
                } else {
                    for (int c = QUAD_CUT_02; c <= QUAD_CUT_13; ++c) {
                        for (const auto &t : cut_quad_triangle[c]) {
                            queries.push_back(key(t[0], t[1], t[2]));
                        }
                    }
                    asked.push_back(&cut[b][e * ns + s]);
                }
            }
        }
    }

    std::vector<char> found(queries.size(), 0);
    if (find(triangles, queries, found) != SMESH_SUCCESS) {
        return SMESH_FAILURE;
    }
    for (size_t i = 0; i < asked.size(); ++i) {
        const bool cut_02 = found[4 * i] || found[4 * i + 1];
        const bool cut_13 = found[4 * i + 2] || found[4 * i + 3];
        if (cut_02 && cut_13) {
            SMESH_ERROR("find_cut_quads: triangles lie on both diagonals of a quadrilateral side\n");
            return SMESH_FAILURE;
        }
        *asked[i] = cut_02 ? QUAD_CUT_02 : (cut_13 ? QUAD_CUT_13 : QUAD_WHOLE);
    }
    return SMESH_SUCCESS;
}

}  // namespace smesh

#endif  // SMESH_CUT_QUAD_HPP
