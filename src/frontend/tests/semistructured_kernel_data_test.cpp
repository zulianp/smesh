#include <memory>

#include "smesh_kernel_data.hpp"
#include "smesh_mesh.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_test.hpp"

using namespace smesh;

// The geometry a semi-structured mesh hands its kernels is that of its macro
// elements: the same numbers as from the mesh it was refined from.
int test_macro_geometry() {
    auto       comm     = Communicator::self();
    const auto host     = MEMORY_SPACE_HOST;
    const auto deformed = [](const std::shared_ptr<Mesh> &mesh) {
        auto x = mesh->points()->data();
        for (ptrdiff_t i = 0; i < mesh->n_nodes(); ++i) {
            x[0][i] += 0.2 * x[1][i];
            if (mesh->spatial_dimension() == 3) x[2][i] *= 1 + 0.3 * x[0][i];
        }
        return mesh;
    };

    for (const auto &mesh : {deformed(Mesh::create_square(comm, QUAD4, 3, 2)),
                             deformed(Mesh::create_tet4_cube(comm, 2, 1, 2)),
                             deformed(Mesh::create_hex8_cube(comm, 2, 1, 2))}) {
        auto fff = FFF::create_SoA(mesh, host, 0);
        auto adj = JacobianAdjugateAndDeterminant::create_SoA(mesh, host, 0);
        SMESH_TEST_ASSERT(fff && adj);
        for (const int level : {2, 3, 4}) {
            auto ss     = to_semistructured(level, mesh, false, false);
            auto ss_fff = FFF::create_SoA(ss, host, 0);
            auto ss_adj = JacobianAdjugateAndDeterminant::create_SoA(ss, host, 0);
            SMESH_TEST_ASSERT(ss_fff && ss_adj);
            SMESH_TEST_EQ(ss->n_elements(), mesh->n_elements());

            for (ptrdiff_t e = 0; e < mesh->n_elements(); ++e) {
                for (size_t c = 0; c < fff->fff_SoA()->extent(0); ++c) {
                    SMESH_TEST_APPROXEQ(ss_fff->fff_SoA()->data()[c][e], fff->fff_SoA()->data()[c][e], 1e-6);
                }
                for (size_t c = 0; c < adj->jacobian_adjugate_SoA()->extent(0); ++c) {
                    SMESH_TEST_APPROXEQ(
                            ss_adj->jacobian_adjugate_SoA()->data()[c][e], adj->jacobian_adjugate_SoA()->data()[c][e], 1e-6);
                }
                SMESH_TEST_APPROXEQ(ss_adj->jacobian_determinant()->data()[e], adj->jacobian_determinant()->data()[e], 1e-6);
            }
        }
    }
    return SMESH_TEST_SUCCESS;
}

int main(int argc, char *argv[]) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_macro_geometry);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
