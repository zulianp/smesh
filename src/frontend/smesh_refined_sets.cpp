#include "smesh_refined_sets.hpp"

#include "smesh_adjacency.hpp"
#include "smesh_refine.hpp"
#include "smesh_sstet4_mesh.impl.hpp"

#include <algorithm>
#include <array>

namespace smesh {

block_idx_t refined_block(const Mesh &coarse, const Mesh &fine, const block_idx_t b) {
    if (fine.n_blocks() == coarse.n_blocks()) return b;
    int n_pyramids = 0;
    for (block_idx_t k = 0; k < b; ++k) {
        n_pyramids += coarse.element_type(k) == PYRAMID5;
    }
    return static_cast<block_idx_t>(b + n_pyramids);
}

bool tet4_children_of_lattice(const Mesh &coarse) { return !refine_scan_mesh(coarse).all_same; }

LatticeTet4::LatticeTet4(const int level) {
    LocalSideTable sides;
    LocalEdgeTable edges;
    sides.fill(TET4);
    edges.fill(TET4);
    // By the corner off the side
    int side_without[4], edge_of[4][4];
    for (int s = 0; s < 4; ++s) {
        side_without[6 - sides(s, 0) - sides(s, 1) - sides(s, 2)] = s;
    }
    for (int d = 0; d < 6; ++d) {
        edge_of[edges(d, 0)][edges(d, 1)] = edge_of[edges(d, 1)][edges(d, 0)] = d;
    }

    // The barycentric coordinates of the nodes, times the level
    std::vector<std::array<int, 4>> at(static_cast<size_t>(sstet4_nxe(level)));
    for (int z = 0; z <= level; ++z) {
        for (int y = 0; y <= level - z; ++y) {
            for (int x = 0; x <= level - z - y; ++x) {
                at[sstet4_lidx(level, x, y, z)] = {level - x - y - z, x, y, z};
            }
        }
    }

    std::vector<char> has_part[6], has_node[6];
    for (int d = 0; d < 6; ++d) {
        has_part[d].assign(level, 0);
        has_node[d].assign(level + 1, 0);
        has_node[d][0] = has_node[d][level] = 1;
    }

    int child = 0;
    sstet4_transfer::for_each_microtet(level, [&](const int *const ev) {
        for (int corner = 0; corner < 4; ++corner) {
            int n_on = 0, off = 0;
            for (int k = 0; k < 4; ++k) {
                if (at[ev[k]][corner] == 0) {
                    ++n_on;
                } else {
                    off = k;
                }
            }
            if (n_on == 3) side[side_without[corner]].push_back({child, side_without[off]});
        }
        for (int d = 0; d < 6; ++d) {
            const int a = edges(d, 0), b = edges(d, 1);
            int       n_on = 0, on[4];
            for (int k = 0; k < 4; ++k) {
                const auto &x = at[ev[k]];
                if (x[a] + x[b] != level) continue;
                on[n_on++] = k;
                if (!has_node[d][x[b]]) {
                    has_node[d][x[b]] = 1;
                    edge_node[d].push_back({child, k});
                }
            }
            if (n_on != 2) continue;
            char &has = has_part[d][std::min(at[ev[on[0]]][b], at[ev[on[1]]][b])];
            if (!has) edge[d].push_back({child, edge_of[on[0]][on[1]]});
            has = 1;
        }
        ++child;
    });
}

}  // namespace smesh
