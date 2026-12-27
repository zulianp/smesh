#ifndef SMESH_SIDE_CLAIMS_HPP
#define SMESH_SIDE_CLAIMS_HPP

#include "smesh_mesh.hpp"

#include <array>
#include <vector>

namespace smesh {

/// A claim on a side, which is known by the sorted numbers of its corners in the whole mesh, -1 after the last.
struct SideClaim {
    static constexpr large_idx_t    no_corner = -1;
    std::array<large_idx_t, 4>      corners;
    large_idx_t                     claim;
};

/// smallest[i]: the smallest claim on the side of claims[i], among those of all ranks. Collective.
int smallest_side_claims(const Mesh &mesh, const std::vector<SideClaim> &claims, std::vector<large_idx_t> &smallest);

}  // namespace smesh

#endif  // SMESH_SIDE_CLAIMS_HPP
