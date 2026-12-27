#ifndef SMESH_REFINED_SETS_HPP
#define SMESH_REFINED_SETS_HPP

#include "smesh_mesh.hpp"

#include <vector>

namespace smesh {

/// The block of the mesh refined by refine() with the children of block `b`: the one of refined pyramids is
/// followed by another, of their tetrahedra.
block_idx_t refined_block(const Mesh &coarse, const Mesh &fine, const block_idx_t b);

/// refine() numbers the children of a TET4 as sstet4_to_standard_tet4_mesh does where the mesh has other elements
/// too, and by tet4_refine_pattern, level after level, where it has not.
bool tet4_children_of_lattice(const Mesh &coarse);

/// The children of a TET4 at its sides and edges, numbered as by sstet4_to_standard_tet4_mesh
struct LatticeTet4 {
    /// A child, and a side, an edge or a node of it
    struct Place {
        int child;
        int local;
    };

    /// The children with a side on side s
    std::vector<Place> side[4];
    /// For each of the parts of an edge one child with it
    std::vector<Place> edge[6];
    /// For each node inside an edge one child with it
    std::vector<Place> edge_node[6];

    explicit LatticeTet4(const int level);
};

}  // namespace smesh

#endif  // SMESH_REFINED_SETS_HPP
