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
/// Three tets per prism, conforming across prisms: each quad face is cut along the diagonal through its smallest
/// node (Dompierre, Labbe, Vallet, Camarero, "How to subdivide pyramids, prisms and hexahedra into tetrahedra",
/// 1999). The prism is first turned, keeping its orientation, so that its smallest node is local 0; the two quads at
/// node 0 are then cut through it, and the third by its own smallest node. Positively oriented prisms (bottom 0, 1, 2
/// counterclockwise seen from the top 3, 4, 5) give positively oriented tets.
template <typename idx_t>
void mesh_wedge6_to_3x_tet4(
    const ptrdiff_t n_elements,
    const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT wedge6_elements,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet4_elements) {
  // wedge6_tet4_split_case and wedge6_tet4_local, written with masks and selects so that the loop vectorizes
  // (a switch or a table lookup per prism does not): about 2x a plain copy of the nodes.
  const idx_t *const SMESH_RESTRICT W0 = wedge6_elements[0];
  const idx_t *const SMESH_RESTRICT W1 = wedge6_elements[1];
  const idx_t *const SMESH_RESTRICT W2 = wedge6_elements[2];
  const idx_t *const SMESH_RESTRICT W3 = wedge6_elements[3];
  const idx_t *const SMESH_RESTRICT W4 = wedge6_elements[4];
  const idx_t *const SMESH_RESTRICT W5 = wedge6_elements[5];
  idx_t *const SMESH_RESTRICT T0 = tet4_elements[0];
  idx_t *const SMESH_RESTRICT T1 = tet4_elements[1];
  idx_t *const SMESH_RESTRICT T2 = tet4_elements[2];
  idx_t *const SMESH_RESTRICT T3 = tet4_elements[3];

  for (ptrdiff_t e = 0; e < n_elements; e++) {
    const idx_t w0 = W0[e], w1 = W1[e], w2 = W2[e], w3 = W3[e], w4 = W4[e], w5 = W5[e];

    // m: the local index of the smallest node (the first on ties, as wedge6_tet4_split_case)
    idx_t mv = w0;
    int m = 0;
    m = w1 < mv ? 1 : m;
    mv = w1 < mv ? w1 : mv;
    m = w2 < mv ? 2 : m;
    mv = w2 < mv ? w2 : mv;
    m = w3 < mv ? 3 : m;
    mv = w3 < mv ? w3 : mv;
    m = w4 < mv ? 4 : m;
    mv = w4 < mv ? w4 : mv;
    m = w5 < mv ? 5 : m;

    // v[j] = w[k_turn[m][j]], one mask per turn
    const idx_t s0 = -(idx_t)(m == 0), s1 = -(idx_t)(m == 1), s2 = -(idx_t)(m == 2);
    const idx_t s3 = -(idx_t)(m == 3), s4 = -(idx_t)(m == 4), s5 = -(idx_t)(m == 5);
#define SMESH_WEDGE6_TURN(a0, a1, a2, a3, a4, a5) \
  ((a0 & s0) | (a1 & s1) | (a2 & s2) | (a3 & s3) | (a4 & s4) | (a5 & s5))
    const idx_t v0 = SMESH_WEDGE6_TURN(w0, w1, w2, w3, w4, w5);
    const idx_t v1 = SMESH_WEDGE6_TURN(w1, w2, w0, w5, w3, w4);
    const idx_t v2 = SMESH_WEDGE6_TURN(w2, w0, w1, w4, w5, w3);
    const idx_t v3 = SMESH_WEDGE6_TURN(w3, w4, w5, w0, w1, w2);
    const idx_t v4 = SMESH_WEDGE6_TURN(w4, w5, w3, w2, w0, w1);
    const idx_t v5 = SMESH_WEDGE6_TURN(w5, w3, w4, w1, w2, w0);
#undef SMESH_WEDGE6_TURN

    // Cut 0 (along v1-v5): {0,1,2,5} {0,1,5,4} {0,4,5,3}; cut 1 (along v2-v4): {0,1,2,4} {0,4,2,5} {0,4,5,3}
    const idx_t a = v1 < v5 ? v1 : v5;
    const idx_t b = v2 < v4 ? v2 : v4;
    const bool c0 = a < b;
    const ptrdiff_t o = e * 3;
    T0[o] = v0;
    T1[o] = v1;
    T2[o] = v2;
    T3[o] = c0 ? v5 : v4;
    T0[o + 1] = v0;
    T1[o + 1] = c0 ? v1 : v4;
    T2[o + 1] = c0 ? v5 : v2;
    T3[o + 1] = c0 ? v4 : v5;
    T0[o + 2] = v0;
    T1[o + 2] = v4;
    T2[o + 2] = v5;
    T3[o + 2] = v3;
  }
}

template <typename idx_t>
void mesh_pyramid5_to_2x_tet4(
    const ptrdiff_t n_elements,
    const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT pyramid5_elements,
    idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT tet4_elements) {
  for (ptrdiff_t e = 0; e < n_elements; e++) {
    const idx_t i0 = pyramid5_elements[0][e];
    const idx_t i1 = pyramid5_elements[1][e];
    const idx_t i2 = pyramid5_elements[2][e];
    const idx_t i3 = pyramid5_elements[3][e];
    const idx_t i4 = pyramid5_elements[4][e];

    idx_t *node0 = &tet4_elements[0][e * 2];
    idx_t *node1 = &tet4_elements[1][e * 2];
    idx_t *node2 = &tet4_elements[2][e * 2];
    idx_t *node3 = &tet4_elements[3][e * 2];

    node0[0] = i0;
    node1[0] = i1;
    node2[0] = i2;
    node3[0] = i4;

    node0[1] = i0;
    node1[1] = i2;
    node2[1] = i3;
    node3[1] = i4;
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
