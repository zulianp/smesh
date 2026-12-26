#ifndef SMESH_TET4_SPLIT_HPP
#define SMESH_TET4_SPLIT_HPP

#include "smesh_conversion.hpp"
#include "smesh_cut_quad.hpp"
#include "smesh_mesh.hpp"

#include <vector>

namespace smesh {

/// Finds the quadrilateral sides on which triangular sides of other elements lie, also of elements on other
/// ranks. The blocks are of HEX8, WEDGE6, PYRAMID5 and TET4, or of semi-structured types of these families.
int find_cut_quads(Mesh &mesh, CutQuads &cut);

/// How each element of a block is cut into tetrahedra, null for a block of TET4:
/// - HEX8, 12 around its centre: bit s of the entry as in mesh_hex8_emit_12_tet4
/// - WEDGE6, 3: a row of wedge6_tet4_local
/// - PYRAMID5, 2: a row of pyramid5_tet4_local
using Tet4Splits = std::vector<SharedBuffer<i16>>;

/// Splits that agree on the elements' common sides. A quadrilateral side is cut as the tetrahedra at it have it
/// already, or along the diagonal of its smallest node, by the numbers in the whole mesh. Fails where
/// tetrahedra cut the three sides of a prism so that no three tetrahedra fill it.
int create_tet4_splits(Mesh &mesh, Tet4Splits &splits);

/// The number of tetrahedra of an element of `type` split like this
inline constexpr int tet4_split_size(const enum ElemType type) { return type == HEX8 ? 12 : (type == WEDGE6 ? 3 : (type == PYRAMID5 ? 2 : 1)); }

/// Writes the tetrahedra of element `e`, whose nodes are `corner`, and `cell_center` for HEX8, to
/// tets[.][tet4_split_size(type) * e + .]
template <typename idx_t>
inline void emit_tet4_split(const enum ElemType type, const int split, const idx_t *const corner, const idx_t cell_center, const ptrdiff_t e, idx_t *const *const tets) {
    if (type == HEX8) {
        mesh_hex8_emit_12_tet4(corner, split, cell_center, tets, 12 * e);
        return;
    }
    const int        n     = tet4_split_size(type);
    const int *const local = type == WEDGE6 ? wedge6_tet4_local[split] : pyramid5_tet4_local[split];
    for (int t = 0; t < n; ++t) {
        for (int k = 0; k < 4; ++k) {
            tets[k][n * e + t] = corner[local[4 * t + k]];
        }
    }
}

/// The tetrahedra with side `lfi` of an element of `type`, split as `split` says, as pairs of the
/// tetrahedron's number in the element and its side. Returns their number, or -1 if there is no such side.
int tet4_split_side(const enum ElemType type, const int split, const int lfi, int out[2][2]);

}  // namespace smesh

#endif  // SMESH_TET4_SPLIT_HPP
