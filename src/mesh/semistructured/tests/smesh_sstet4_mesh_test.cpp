#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <vector>

#include "hierarchy/sstet4/smesh_sstet4_transfer.impl.hpp"
#include "smesh_buffer.hpp"
#include "smesh_sstet4.hpp"
#include "smesh_sstet4_graph.hpp"
#include "smesh_test.hpp"

using namespace smesh;

static int test_sstet4_lidx_bijective() {
    for (int L = 1; L <= 5; ++L) {
        const int nxe = sstet4_nxe(L);
        SMESH_TEST_EQ(nxe, sstet4_n_tet(L));
        std::vector<unsigned char> seen(static_cast<size_t>(nxe), 0);
        int                        count = 0;
        for (int z = 0; z <= L; ++z) {
            for (int y = 0; y <= L - z; ++y) {
                for (int x = 0; x <= L - z - y; ++x) {
                    const int id = sstet4_lidx(L, x, y, z);
                    SMESH_TEST_ASSERT(id >= 0);
                    SMESH_TEST_ASSERT(id < nxe);
                    SMESH_TEST_ASSERT(seen[static_cast<size_t>(id)] == 0);
                    seen[static_cast<size_t>(id)] = 1;
                    count++;
                }
            }
        }
        SMESH_TEST_EQ(count, nxe);
    }
    SMESH_TEST_EQ(sstet4_nxe(1), 4);
    SMESH_TEST_EQ(sstet4_nxe(2), 10);
    SMESH_TEST_EQ(sstet4_nxe(3), 20);
    SMESH_TEST_EQ(sstet4_nxe(4), 35);
    SMESH_TEST_EQ(sstet4_txe(2), 8);
    SMESH_TEST_EQ(sstet4_txe(3), 27);
    return SMESH_TEST_SUCCESS;
}

static int test_sstet4_two_tets_shared_face() {
    const ptrdiff_t nelements = 2;
    const ptrdiff_t nnodes    = 5;
    auto            elements  = create_host_buffer<idx_t>(4, nelements);

    const idx_t t0[4] = {0, 1, 2, 3};
    const idx_t t1[4] = {1, 2, 3, 4};
    for (int d = 0; d < 4; ++d) {
        elements->data()[d][0] = t0[d];
        elements->data()[d][1] = t1[d];
    }

    for (int L : {1, 2, 3, 4}) {
        const int nxe     = sstet4_nxe(L);
        auto      ss_elems = create_host_buffer<idx_t>(nxe, nelements);
        ptrdiff_t n_unique = -1;
        ptrdiff_t interior = -1;
        SMESH_TEST_ASSERT(sstet4_generate_elements(L,
                                                   nelements,
                                                   nnodes,
                                                   elements->data(),
                                                   ss_elems->data(),
                                                   &n_unique,
                                                   &interior) == SMESH_SUCCESS);

        const int n_edges = 9;
        const int n_faces = 7;
        const ptrdiff_t expected = nnodes + static_cast<ptrdiff_t>(n_edges) * sstet4_nxedge(L) +
                                   static_cast<ptrdiff_t>(n_faces) * sstet4_nxface(L) +
                                   nelements * sstet4_nxvol(L);
        SMESH_TEST_EQ(n_unique, expected);

        std::vector<unsigned char> seen(static_cast<size_t>(n_unique), 0);
        for (int i = 0; i < nxe; ++i) {
            for (ptrdiff_t e = 0; e < nelements; ++e) {
                const idx_t id = ss_elems->data()[i][e];
                SMESH_TEST_ASSERT(id >= 0);
                SMESH_TEST_ASSERT(id < n_unique);
                seen[static_cast<size_t>(id)] = 1;
            }
        }
        ptrdiff_t used = 0;
        for (ptrdiff_t i = 0; i < n_unique; ++i) {
            used += seen[static_cast<size_t>(i)];
        }
        SMESH_TEST_EQ(used, n_unique);
    }

    return SMESH_TEST_SUCCESS;
}

// The cut of a tetrahedron in L^3: none mirrored, conforming, translates of six at every level, and nested.
static int test_sstet4_microtets() {
    using Node = std::array<int, 3>;
    using Tet  = std::array<Node, 4>;

    // The micro tetrahedra by the coordinates of their nodes, times m.
    const auto cut = [](const int L, const int m) {
        auto       coords = create_host_buffer<int>(3, sstet4_nxe(L));
        int **const at    = coords->data();
        sstet4_transfer::fill_lattice_coords(L, at[0], at[1], at[2]);
        std::vector<Tet> tets;
        sstet4_transfer::for_each_microtet(L, [&](const int *const ev) {
            Tet t;
            for (int i = 0; i < 4; ++i) t[i] = {at[0][ev[i]] * m, at[1][ev[i]] * m, at[2][ev[i]] * m};
            tets.push_back(t);
        });
        return tets;
    };
    const auto det = [](const Node &a, const Node &b, const Node &c, const Node &d) {
        int e[3][3];
        for (int k = 0; k < 3; ++k) {
            e[0][k] = b[k] - a[k];
            e[1][k] = c[k] - a[k];
            e[2][k] = d[k] - a[k];
        }
        return e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) - e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) +
               e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
    };

    for (const int L : {1, 2, 3, 4, 5, 6, 7, 8, 12, 16}) {
        const auto tets = cut(L, 1);
        SMESH_TEST_EQ(static_cast<int>(tets.size()), sstet4_txe(L));

        std::set<Tet>                 shapes;
        std::map<std::set<Node>, int> faces;
        for (const auto &t : tets) {
            SMESH_TEST_EQ(det(t[0], t[1], t[2], t[3]), 1);
            Tet shape = t;
            std::sort(shape.begin(), shape.end());
            for (int i = 3; i >= 0; --i) {
                for (int d = 0; d < 3; ++d) shape[i][d] -= shape[0][d];
            }
            shapes.insert(shape);
            for (int i = 0; i < 4; ++i) faces[{t[(i + 1) % 4], t[(i + 2) % 4], t[(i + 3) % 4]}]++;
        }
        SMESH_TEST_ASSERT(shapes.size() <= 6);

        // A face within the tetrahedron has two sides, one of its four faces of L^2 triangles has one.
        int boundary = 0;
        for (const auto &f : faces) {
            SMESH_TEST_ASSERT(f.second <= 2);
            boundary += f.second == 1;
        }
        SMESH_TEST_EQ(boundary, 4 * L * L);
    }

    // A linear function on each micro tetrahedron of the coarse level is one on those of the fine level: the
    // levels of multigrid, powers of two or not.
    for (const auto &levels : {std::pair<int, int>{1, 2}, {2, 4}, {4, 8}, {2, 6}, {3, 6}, {4, 12}, {3, 9}}) {
        const auto coarse = cut(levels.first, levels.second / levels.first);
        for (const auto &t : cut(levels.second, 1)) {
            bool nested = false;
            for (size_t c = 0; c < coarse.size() && !nested; ++c) {
                const auto &q = coarse[c];
                nested        = true;
                for (const auto &p : t) {
                    nested = nested && det(p, q[1], q[2], q[3]) >= 0 && det(q[0], p, q[2], q[3]) >= 0 &&
                             det(q[0], q[1], p, q[3]) >= 0 && det(q[0], q[1], q[2], p) >= 0;
                }
            }
            SMESH_TEST_ASSERT(nested);
        }
    }
    return SMESH_TEST_SUCCESS;
}

// Every node of the fine lattice is in a micro tetrahedron of the coarse one, whose weights give its position back:
// ratios of the levels that are no power of two round.
template <typename T>
static int test_sstet4_transfer_weights() {
    for (int coarse = 1; coarse <= 4; ++coarse) {
        std::vector<int> x(sstet4_nxe(coarse)), y(x), z(x);
        sstet4_transfer::fill_lattice_coords(coarse, x.data(), y.data(), z.data());
        for (int fine = coarse; fine <= 12; fine += coarse) {
            for (int k = 0; k <= fine; ++k) {
                for (int j = 0; j <= fine - k; ++j) {
                    for (int i = 0; i <= fine - k - j; ++i) {
                        const T p[3] = {T(i) * T(coarse) / T(fine), T(j) * T(coarse) / T(fine), T(k) * T(coarse) / T(fine)};
                        int     node[4];
                        T       w[4];
                        SMESH_TEST_ASSERT(sstet4_transfer::find_weights(
                                                  coarse, p[0], p[1], p[2], x.data(), y.data(), z.data(), node, w) ==
                                          SMESH_SUCCESS);
                        T q[3] = {-p[0], -p[1], -p[2]};
                        for (int a = 0; a < 4; ++a) {
                            q[0] += w[a] * x[node[a]];
                            q[1] += w[a] * y[node[a]];
                            q[2] += w[a] * z[node[a]];
                        }
                        const T tol = 64 * std::numeric_limits<T>::epsilon();
                        SMESH_TEST_ASSERT(std::abs(q[0]) < tol && std::abs(q[1]) < tol && std::abs(q[2]) < tol);
                    }
                }
            }
        }
    }
    return SMESH_TEST_SUCCESS;
}

int main(int argc, char *argv[]) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_sstet4_lidx_bijective);
    SMESH_RUN_TEST(test_sstet4_two_tets_shared_face);
    SMESH_RUN_TEST(test_sstet4_microtets);
    SMESH_RUN_TEST(test_sstet4_transfer_weights<double>);
    SMESH_RUN_TEST(test_sstet4_transfer_weights<float>);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}

