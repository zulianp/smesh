#ifndef SMESH_CONVERSION_HPP
#define SMESH_CONVERSION_HPP

#include "smesh_base.hpp"

#include <stddef.h>

namespace smesh {
template <typename idx_t>
void mesh_hex8_to_6x_tet4(
    const ptrdiff_t n_elements,
    const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT hex8_elements,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet4_elements);

/// LocalSideTable HEX8 faces. Each quad is wound with an outward normal.
inline constexpr int hex8_outward_face_nodes[6][4] = {
    {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6},
    {3, 0, 4, 7}, {3, 2, 1, 0}, {4, 5, 6, 7}};

/// One hex → 24 tets: 4 per face, meeting at the face center and the cell center.
/// Face edges are reversed from `hex8_outward_face_nodes` so the cell center is
/// on the positive side of each face triangle.
template <typename idx_t>
void mesh_hex8_emit_24_tet4(
    const idx_t *corner, const idx_t *face_center, const idx_t cell_center,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet4_elements,
    const ptrdiff_t tet_begin);

/// The 12 tets of a hexahedron around its center, number 2 s and 2 s + 1 on side s of hex8_outward_face_nodes,
/// which is cut along its nodes 0-2, or 1-3 where bit s of `cuts` is set. Their side 3 is on the hexahedron's.
template <typename idx_t>
void mesh_hex8_emit_12_tet4(
    const idx_t *corner, const int cuts, const idx_t cell_center,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet4_elements,
    const ptrdiff_t tet_begin);

/// The 8 tets of a prism around its center: number 2 s and 2 s + 1 on its quadrilateral side s (LocalSideTable),
/// cut as in mesh_hex8_emit_12_tet4, 6 and 7 on its triangles. Their side 3 is on the prism's.
template <typename idx_t>
void mesh_wedge6_emit_8_tet4(
    const idx_t *corner, const int cuts, const idx_t cell_center,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet4_elements,
    const ptrdiff_t tet_begin);

template <typename idx_t>
void mesh_tet15_to_4x_hex8(
    const ptrdiff_t n_elements,
    const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet15_elements,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT hex8_elements);

/// The splits of a prism into 3 tets: wedge6_tet4_local[c][4 t + k] are the local nodes k < 4 of tet t < 3. Two rows
/// for each of the six ways to cut the quadrilateral sides that can be filled so:
/// {0,1,2,5} {0,1,5,4} {0,4,5,3} and {0,1,2,4} {0,4,2,5} {0,4,5,3}, with the prism turned to have each node first.
static const int wedge6_tet4_local[12][12] = {
    {0, 1, 2, 5, 0, 1, 5, 4, 0, 4, 5, 3}, {0, 1, 2, 4, 0, 4, 2, 5, 0, 4, 5, 3},
    {1, 2, 0, 3, 1, 2, 3, 5, 1, 5, 3, 4}, {1, 2, 0, 5, 1, 5, 0, 3, 1, 5, 3, 4},
    {2, 0, 1, 4, 2, 0, 4, 3, 2, 3, 4, 5}, {2, 0, 1, 3, 2, 3, 1, 4, 2, 3, 4, 5},
    {3, 5, 4, 1, 3, 5, 1, 2, 3, 2, 1, 0}, {3, 5, 4, 2, 3, 2, 4, 1, 3, 2, 1, 0},
    {4, 3, 5, 2, 4, 3, 2, 0, 4, 0, 2, 1}, {4, 3, 5, 0, 4, 0, 5, 2, 4, 0, 2, 1},
    {5, 4, 3, 0, 5, 4, 0, 1, 5, 1, 0, 2}, {5, 4, 3, 1, 5, 1, 3, 0, 5, 1, 0, 2}};

/// The two splits of a pyramid, its base cut along 0-2 or along 1-3 (local nodes, as in wedge6_tet4_local)
static const int pyramid5_tet4_local[2][8] = {{0, 1, 2, 4, 0, 2, 3, 4}, {1, 2, 3, 4, 1, 3, 0, 4}};

template <typename idx_t>
void mesh_quad4_to_2x_tri3(
    const ptrdiff_t n_elements,
    const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT quad4_elements,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tri3_elements);
} // namespace smesh

#endif // SMESH_CONVERSION_HPP