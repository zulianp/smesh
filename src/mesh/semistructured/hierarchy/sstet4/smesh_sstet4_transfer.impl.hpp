#ifndef SMESH_SSTET4_TRANSFER_IMPL_HPP
#define SMESH_SSTET4_TRANSFER_IMPL_HPP

#include "smesh_base.hpp"
#include "smesh_sstet4.hpp"

#include <algorithm>
#include <limits>

namespace smesh {
namespace sstet4_transfer {

    static SMESH_INLINE void fill_lattice_coords(const int L, int *const x, int *const y, int *const z) {
        for (int zi = 0; zi <= L; ++zi) {
            for (int yi = 0; yi <= L - zi; ++yi) {
                for (int xi = 0; xi <= L - zi - yi; ++xi) {
                    const int lidx = sstet4_lidx(L, xi, yi, zi);
                    x[lidx]        = xi;
                    y[lidx]        = yi;
                    z[lidx]        = zi;
                }
            }
        }
    }

    /// Calls func(ev) with the four nodes of each of the L^3 micro tetrahedra, positively oriented as the element.
    ///
    /// Bey's red refinement (Numer. Math. 85, 2000) in closed form, for every L: the corners 0, 1, 2, 3 go to
    /// (0, 0, 0), (L, 0, 0), (L, L, 0), (L, L, L), where the lattice is one of unit cubes, each cut in the six
    /// tetrahedra that go from a corner to the opposite one along the axes, one after the other. The micro
    /// tetrahedra are translates of these six, of at most three shapes whatever L is, and the cut of L m
    /// refines that of L.
    template <typename Func>
    static SMESH_INLINE void for_each_microtet(const int L, Func &&func) {
        // The axes in the order of the path, and whether that is an odd permutation: a mirrored tetrahedron.
        static const int path[6][4] = {{0, 1, 2, 0}, {0, 2, 1, 1}, {1, 0, 2, 1}, {1, 2, 0, 0}, {2, 0, 1, 0}, {2, 1, 0, 1}};

        for (int c = 0; c < L; ++c) {
            for (int b = c; b < L; ++b) {
                for (int a = b; a < L; ++a) {
                    for (int k = 0; k < 6; ++k) {
                        int  s[3]   = {a, b, c};
                        int  ev[4]  = {sstet4_lidx(L, a - b, b - c, c)};
                        bool inside = true;
                        for (int i = 0; i < 3 && inside; ++i) {
                            ++s[path[k][i]];
                            inside = s[0] >= s[1] && s[1] >= s[2];
                            if (inside) ev[i + 1] = sstet4_lidx(L, s[0] - s[1], s[1] - s[2], s[2]);
                        }
                        if (!inside) continue;
                        if (path[k][3]) {
                            const int swap = ev[2];
                            ev[2]          = ev[3];
                            ev[3]          = swap;
                        }
                        func(ev);
                    }
                }
            }
        }
    }

    template <typename T>
    static SMESH_INLINE T det3(const T ax,
                               const T ay,
                               const T az,
                               const T bx,
                               const T by,
                               const T bz,
                               const T cx,
                               const T cy,
                               const T cz) {
        return ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx);
    }

    template <typename T>
    static SMESH_INLINE bool barycentric(const T px,
                                         const T py,
                                         const T pz,
                                         const int *const x,
                                         const int *const y,
                                         const int *const z,
                                         const int *const ev,
                                         T *const w) {
        const T x0 = static_cast<T>(x[ev[0]]);
        const T y0 = static_cast<T>(y[ev[0]]);
        const T z0 = static_cast<T>(z[ev[0]]);
        const T ax = static_cast<T>(x[ev[1]]) - x0;
        const T ay = static_cast<T>(y[ev[1]]) - y0;
        const T az = static_cast<T>(z[ev[1]]) - z0;
        const T bx = static_cast<T>(x[ev[2]]) - x0;
        const T by = static_cast<T>(y[ev[2]]) - y0;
        const T bz = static_cast<T>(z[ev[2]]) - z0;
        const T cx = static_cast<T>(x[ev[3]]) - x0;
        const T cy = static_cast<T>(y[ev[3]]) - y0;
        const T cz = static_cast<T>(z[ev[3]]) - z0;
        const T qx = px - x0;
        const T qy = py - y0;
        const T qz = pz - z0;

        const T den = det3(ax, ay, az, bx, by, bz, cx, cy, cz);
        if (den == T(0)) {
            return false;
        }

        w[1] = det3(qx, qy, qz, bx, by, bz, cx, cy, cz) / den;
        w[2] = det3(ax, ay, az, qx, qy, qz, cx, cy, cz) / den;
        w[3] = det3(ax, ay, az, bx, by, bz, qx, qy, qz) / den;
        w[0] = T(1) - w[1] - w[2] - w[3];

        // At the least the rounding of T
        const T tol = std::max(T(1e-10), 16 * std::numeric_limits<T>::epsilon());
        return w[0] >= -tol && w[1] >= -tol && w[2] >= -tol && w[3] >= -tol && w[0] <= T(1) + tol &&
               w[1] <= T(1) + tol && w[2] <= T(1) + tol && w[3] <= T(1) + tol;
    }

    template <typename T>
    static SMESH_INLINE int find_weights(const int      L,
                                         const T        px,
                                         const T        py,
                                         const T        pz,
                                         const int *const x,
                                         const int *const y,
                                         const int *const z,
                                         int *const      coarse_lidx,
                                         T *const        weights) {
        int found = 0;
        for_each_microtet(L, [&](const int *const ev) {
            if (!found && barycentric(px, py, pz, x, y, z, ev, weights)) {
                coarse_lidx[0] = ev[0];
                coarse_lidx[1] = ev[1];
                coarse_lidx[2] = ev[2];
                coarse_lidx[3] = ev[3];
                found          = 1;
            }
        });
        return found ? SMESH_SUCCESS : SMESH_FAILURE;
    }

}  // namespace sstet4_transfer
}  // namespace smesh

#endif  // SMESH_SSTET4_TRANSFER_IMPL_HPP
