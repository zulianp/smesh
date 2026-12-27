#ifndef SMESH_CONVERSION_IMPL_HPP
#define SMESH_CONVERSION_IMPL_HPP

#include "smesh_conversion.hpp"

namespace smesh {

template <typename idx_t>
void mesh_hex8_to_6x_tet4(
    const ptrdiff_t n_elements,
    const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT hex8_elements,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet4_elements) {
  // #pragma omp parallel for
  for (ptrdiff_t e = 0; e < n_elements; e++) {
    idx_t ii[8];
    for (ptrdiff_t d = 0; d < 8; d++) {
      ii[d] = hex8_elements[d][e];
    }

    idx_t hex8[6][4] = {
        {ii[0], ii[1], ii[3], ii[7]}, {ii[0], ii[1], ii[7], ii[5]},
        {ii[0], ii[4], ii[5], ii[7]}, {ii[1], ii[2], ii[3], ii[6]},
        {ii[1], ii[3], ii[7], ii[6]}, {ii[1], ii[5], ii[6], ii[7]}};

    for (int sub_e = 0; sub_e < 6; sub_e++) {
      for (int node = 0; node < 4; node++) {
        tet4_elements[node][e * 6 + sub_e] = hex8[sub_e][node];
      }
    }
  }
}

template <typename idx_t>
void mesh_hex8_emit_24_tet4(
    const idx_t *corner, const idx_t *face_center, const idx_t cell_center,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet4_elements,
    const ptrdiff_t tet_begin) {
  for (int face = 0; face < 6; ++face) {
    const int *fn = hex8_outward_face_nodes[face];
    const idx_t fc = face_center[face];
    for (int edge = 0; edge < 4; ++edge) {
      const ptrdiff_t t = tet_begin + face * 4 + edge;
      tet4_elements[0][t] = corner[fn[(edge + 1) & 3]];
      tet4_elements[1][t] = corner[fn[edge]];
      tet4_elements[2][t] = fc;
      tet4_elements[3][t] = cell_center;
    }
  }
}

// The tet between cell_center and the triangle fn[tri[.]], which has its corners counterclockwise from outside
template <typename idx_t>
static inline void emit_tet4_at_center(
    const idx_t *corner, const int *const fn, const int *const tri, const idx_t cell_center,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet4_elements,
    const ptrdiff_t t) {
  tet4_elements[0][t] = corner[fn[tri[1]]];
  tet4_elements[1][t] = corner[fn[tri[0]]];
  tet4_elements[2][t] = corner[fn[tri[2]]];
  tet4_elements[3][t] = cell_center;
}

static const int quad_cut_triangles[2][2][3] = {{{0, 1, 2}, {0, 2, 3}},
                                                {{1, 2, 3}, {1, 3, 0}}};

template <typename idx_t>
void mesh_hex8_emit_12_tet4(
    const idx_t *corner, const int cuts, const idx_t cell_center,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet4_elements,
    const ptrdiff_t tet_begin) {
  for (int face = 0; face < 6; ++face) {
    for (int half = 0; half < 2; ++half) {
      emit_tet4_at_center(corner, hex8_outward_face_nodes[face], quad_cut_triangles[(cuts >> face) & 1][half],
                          cell_center, tet4_elements, tet_begin + face * 2 + half);
    }
  }
}

template <typename idx_t>
void mesh_wedge6_emit_8_tet4(
    const idx_t *corner, const int cuts, const idx_t cell_center,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet4_elements,
    const ptrdiff_t tet_begin) {
  static const int k_quad[3][4] = {{0, 1, 4, 3}, {1, 2, 5, 4}, {2, 0, 3, 5}};
  static const int k_triangle[2][3] = {{0, 2, 1}, {3, 4, 5}};
  for (int s = 0; s < 3; ++s) {
    for (int half = 0; half < 2; ++half) {
      emit_tet4_at_center(corner, k_quad[s], quad_cut_triangles[(cuts >> s) & 1][half],
                          cell_center, tet4_elements, tet_begin + s * 2 + half);
    }
  }
  for (int s = 0; s < 2; ++s) {
    emit_tet4_at_center(corner, k_triangle[s], quad_cut_triangles[0][0],
                        cell_center, tet4_elements, tet_begin + 6 + s);
  }
}

template <typename idx_t>
void mesh_tet15_to_4x_hex8(
    const ptrdiff_t n_elements,
    const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet15_elements,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT hex8_elements) {
  // #pragma omp parallel for
  for (ptrdiff_t e = 0; e < n_elements; e++) {
    idx_t ii[15];
    for (ptrdiff_t d = 0; d < 15; d++) {
      ii[d] = tet15_elements[d][e];
    }

    idx_t hex8[4][8] = {
        // HEX8(0)
        {ii[0], ii[4], ii[13], ii[6], ii[7], ii[10], ii[14], ii[12]},
        // HEX8(1)
        {ii[4], ii[1], ii[5], ii[13], ii[10], ii[8], ii[11], ii[14]},
        // HEX8(2)
        {ii[13], ii[5], ii[2], ii[6], ii[14], ii[11], ii[9], ii[12]},
        // HEX8(3)
        {ii[7], ii[10], ii[14], ii[12], ii[3], ii[8], ii[11], ii[9]}};

    for (int sub_e = 0; sub_e < 4; sub_e++) {
      for (int node = 0; node < 8; node++) {
        hex8_elements[node][e * 4 + sub_e] = hex8[sub_e][node];
      }
    }
  }
}

template <typename idx_t>
void mesh_quad4_to_2x_tri3(
    const ptrdiff_t n_elements,
    const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT quad4_elements,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tri3_elements) {
  for (ptrdiff_t quad = 0; quad < n_elements; quad++) {
    const ptrdiff_t tri = quad * 2;

    const auto i0 = quad4_elements[0][quad];
    const auto i1 = quad4_elements[1][quad];
    const auto i2 = quad4_elements[2][quad];
    const auto i3 = quad4_elements[3][quad];

    // if (quad % 2 == 0) {
      tri3_elements[0][tri] = i0;
      tri3_elements[1][tri] = i1;
      tri3_elements[2][tri] = i2;

      tri3_elements[0][tri + 1] = i0;
      tri3_elements[1][tri + 1] = i2;
      tri3_elements[2][tri + 1] = i3;
    // } else {
    //   tri3_elements[0][tri] = i0;
    //   tri3_elements[1][tri] = i1;
    //   tri3_elements[2][tri] = i3;

    //   tri3_elements[0][tri + 1] = i1;
    //   tri3_elements[1][tri + 1] = i2;
    //   tri3_elements[2][tri + 1] = i3;
    // }
  }
}

} // namespace smesh

#endif // SMESH_CONVERSION_IMPL_HPP
