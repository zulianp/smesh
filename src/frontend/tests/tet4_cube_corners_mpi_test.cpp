// The corners of create_tet4_cube's tetrahedra, serial and distributed: positively oriented, and in the order in
// which the cut of a semi-structured TET4, that joins the middles of the edges 0-2 and 1-3, takes the shortest of
// the three diagonals.

#include <cmath>
#include <vector>

#include "smesh_mesh.hpp"
#include "smesh_test.hpp"

using namespace smesh;

static int check_corners(const Mesh &mesh, const double volume) {
    const auto elements = mesh.elements(0)->data();
    const auto points   = mesh.points()->data();
    SMESH_TEST_EQ(mesh.element_type(0), TET4);

    for (ptrdiff_t e = 0; e < mesh.n_elements(); ++e) {
        double x[4][3];
        for (int v = 0; v < 4; ++v) {
            for (int d = 0; d < 3; ++d) x[v][d] = points[d][elements[v][e]];
        }

        double u[3][3];
        for (int v = 0; v < 3; ++v) {
            for (int d = 0; d < 3; ++d) u[v][d] = x[v + 1][d] - x[0][d];
        }
        const double det = u[0][0] * (u[1][1] * u[2][2] - u[1][2] * u[2][1]) - u[0][1] * (u[1][0] * u[2][2] - u[1][2] * u[2][0]) +
                           u[0][2] * (u[1][0] * u[2][1] - u[1][1] * u[2][0]);
        SMESH_TEST_ASSERT(std::abs(det / 6 - volume) < 1e-4 * volume);

        // Squared, times 4: between the middles of a-b and c-d.
        const auto diagonal = [&](const int a, const int b, const int c, const int d) {
            double sum = 0;
            for (int k = 0; k < 3; ++k) {
                const double m = x[a][k] + x[b][k] - x[c][k] - x[d][k];
                sum += m * m;
            }
            return sum;
        };
        const double cut = diagonal(0, 2, 1, 3);
        SMESH_TEST_ASSERT(cut < 0.999 * diagonal(0, 1, 2, 3));
        SMESH_TEST_ASSERT(cut < 0.999 * diagonal(0, 3, 1, 2));
    }
    return SMESH_TEST_SUCCESS;
}

static int test_tet4_cube_corners() {
    const double sizes[4][3] = {{1, 1, 1}, {1, 1, 0.25}, {1, 0.25, 1}, {0.1, 1, 0.5}};
    for (const auto &h : sizes) {
        for (const auto &comm : {Communicator::self(), Communicator::world()}) {
            auto mesh = Mesh::create_tet4_cube(comm, 4, 3, 2, 0, 0, 0, geom_t(h[0]), geom_t(h[1]), geom_t(h[2]));
            SMESH_TEST_ASSERT(mesh != nullptr);
            SMESH_TEST_ASSERT(check_corners(*mesh, h[0] * h[1] * h[2] / (4 * 3 * 2 * 12)) == SMESH_TEST_SUCCESS);
        }
    }
    return SMESH_TEST_SUCCESS;
}

int main(int argc, char *argv[]) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_tet4_cube_corners);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
