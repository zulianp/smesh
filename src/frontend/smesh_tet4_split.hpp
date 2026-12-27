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

/// Whether find_cut_quads found one on this rank.
bool has_cut_quads(const CutQuads &cut);

/// How the elements of a block are cut into tetrahedra. `of` is null for a block of TET4. `centre`: around a node in
/// the element's centre, where of[e] has bit s set if quadrilateral side s is cut along its corners 1-3
/// - HEX8, always around the centre: 12, mesh_hex8_emit_12_tet4
/// - WEDGE6, 3: a row of wedge6_tet4_local; around the centre 8, mesh_wedge6_emit_8_tet4
/// - PYRAMID5, 2: a row of pyramid5_tet4_local
struct Tet4Split {
    SharedBuffer<i16> of;
    bool              centre{false};
};
using Tet4Splits = std::vector<Tet4Split>;

/// Splits that agree on the elements' common sides. A quadrilateral side is cut as the triangles at it have it
/// already, or along the diagonal of its smallest node, by the numbers in the whole mesh (Dompierre, Labbe, Vallet,
/// Camarero, "How to subdivide pyramids, prisms and hexahedra into tetrahedra", 1999). The prisms of a block get a
/// node in the centre where the sides of one of them are cut so that no three tetrahedra fill it.
int create_tet4_splits(Mesh &mesh, Tet4Splits &splits);

/// The number of tetrahedra of an element of `type` split like this
inline constexpr int tet4_split_size(const enum ElemType type, const bool centre) {
    return type == HEX8 ? 12 : (type == WEDGE6 ? (centre ? 8 : 3) : (type == PYRAMID5 ? 2 : 1));
}

/// Writes the tetrahedra of element `e`, whose nodes are `corner`, and `cell_center` where `centre`, to
/// tets[.][tet4_split_size(type, centre) * e + .]
template <typename idx_t>
inline void emit_tet4_split(const enum ElemType type, const bool centre, const int split, const idx_t *const corner, const idx_t cell_center, const ptrdiff_t e, idx_t *const *const tets) {
    const int n = tet4_split_size(type, centre);
    if (type == HEX8) {
        mesh_hex8_emit_12_tet4(corner, split, cell_center, tets, n * e);
        return;
    }
    if (centre) {
        mesh_wedge6_emit_8_tet4(corner, split, cell_center, tets, n * e);
        return;
    }
    const int *const local = type == WEDGE6 ? wedge6_tet4_local[split] : pyramid5_tet4_local[split];
    for (int t = 0; t < n; ++t) {
        for (int k = 0; k < 4; ++k) {
            tets[k][n * e + t] = corner[local[4 * t + k]];
        }
    }
}

/// The tetrahedra with side `lfi` of an element of `type`, split as `split` says, as pairs of the
/// tetrahedron's number in the element and its side. Returns their number, or -1 if there is no such side.
int tet4_split_side(const enum ElemType type, const bool centre, const int split, const int lfi, int out[2][2]);

}  // namespace smesh

#endif  // SMESH_TET4_SPLIT_HPP
