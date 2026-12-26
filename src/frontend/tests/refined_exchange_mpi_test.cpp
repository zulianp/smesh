#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "smesh_distributed_base.hpp"
#include "smesh_exchange.hpp"
#include "smesh_mesh.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_test.hpp"

using namespace smesh;

namespace {

    double value(const Mesh &mesh, const ptrdiff_t node, const int c) {
        double v = c;
        for (int d = 0; d < mesh.spatial_dimension(); ++d) {
            v = 10 * v + mesh.points()->data()[d][node];
        }
        return v;
    }

    /// Each ghost gets the value of its owner, and gives its own back to it. A mesh made from another
    /// numbers the nodes of corners, edges and faces in turn: the ghosts must still be grouped by owner.
    int check_exchange(const std::string &name, const std::shared_ptr<Mesh> &mesh) {
        printf("%s\n", name.c_str());
        SMESH_TEST_ASSERT(mesh != nullptr);
        if (mesh->comm()->size() == 1) return SMESH_TEST_SUCCESS;

        // Counted on every rank and summed: a rank returning alone would leave the others waiting.
        constexpr int block_size = 3;
        auto          dist       = mesh->distributed();
        SMESH_TEST_ASSERT(dist != nullptr);
        const ptrdiff_t  n_owned  = dist->n_nodes_owned();
        const ptrdiff_t  n_ghosts = dist->n_nodes_ghosts();
        const int *const owner    = dist->node_owner()->data();
        ptrdiff_t        wrong[3] = {0, 0, 0};
        for (ptrdiff_t i = n_owned + 1; i < mesh->n_nodes(); ++i) {
            wrong[0] += owner[i - 1] > owner[i] && i != n_owned + n_ghosts;
        }

        for (const auto scope : {Exchange::ExchangeScope::GhostsOnly, Exchange::ExchangeScope::GhostsAndAura}) {
            const ptrdiff_t n = scope == Exchange::ExchangeScope::GhostsOnly ? n_owned + n_ghosts : mesh->n_nodes();

            auto                exchange = Exchange::create_nodal(mesh, scope);
            std::vector<real_t> x(static_cast<size_t>(mesh->n_nodes() * block_size), real_t(-1));
            for (ptrdiff_t i = 0; i < n_owned; ++i) {
                for (int c = 0; c < block_size; ++c) x[i * block_size + c] = value(*mesh, i, c);
            }
            SMESH_TEST_EQ(exchange->gather(x.data(), block_size), SMESH_SUCCESS);
            for (ptrdiff_t i = 0; i < n; ++i) {
                for (int c = 0; c < block_size; ++c) wrong[1] += std::abs(x[i * block_size + c] - value(*mesh, i, c)) > 1e-2;
            }

            // With ones from every copy of a node, the owner knows how many times it got the value
            std::vector<real_t> copies(static_cast<size_t>(mesh->n_nodes()), real_t(1));
            SMESH_TEST_EQ(exchange->scatter_add(copies.data(), 1), SMESH_SUCCESS);
            SMESH_TEST_EQ(exchange->scatter_add(x.data(), block_size), SMESH_SUCCESS);
            for (ptrdiff_t i = 0; i < n_owned; ++i) {
                for (int c = 0; c < block_size; ++c) {
                    wrong[2] += std::abs(x[i * block_size + c] / copies[i] - value(*mesh, i, c)) > 1e-2;
                }
            }
        }
        SMESH_MPI_CATCH(MPI_Allreduce(MPI_IN_PLACE, wrong, 3, mpi_type<ptrdiff_t>(), MPI_SUM, mesh->comm()->get()));
        SMESH_TEST_EQ(wrong[0], ptrdiff_t(0));
        SMESH_TEST_EQ(wrong[1], ptrdiff_t(0));
        SMESH_TEST_EQ(wrong[2], ptrdiff_t(0));
        return SMESH_TEST_SUCCESS;
    }

}  // namespace

static int test_refined() {
    auto comm = Communicator::world();
    for (const int level : {2, 3, 4}) {
        for (const bool hierarchical : {false, true}) {
            if (hierarchical && level == 3) continue;
            const std::string l = std::to_string(level) + (hierarchical ? " hierarchical" : "");
            SMESH_TEST_ASSERT(!check_exchange("HEX8 level " + l,
                                              to_semistructured(level, Mesh::create_hex8_cube(comm, 5, 4, 3), hierarchical, false)));
            SMESH_TEST_ASSERT(!check_exchange("TET4 level " + l,
                                              to_semistructured(level, Mesh::create_cube(comm, TET4, 4, 3, 3), hierarchical, false)));
            SMESH_TEST_ASSERT(!check_exchange("QUAD4 level " + l,
                                              to_semistructured(level, Mesh::create_square(comm, QUAD4, 7, 6), hierarchical, false)));
        }
    }
    return SMESH_TEST_SUCCESS;
}

static int test_transformed() {
    auto comm = Communicator::world();
    auto hex  = Mesh::create_hex8_cube(comm, 5, 4, 3);
    auto tet  = Mesh::create_cube(comm, TET4, 4, 3, 3);
    auto quad = Mesh::create_square(comm, QUAD4, 7, 6);
    SMESH_TEST_ASSERT(!check_exchange("HEX8", hex));
    SMESH_TEST_ASSERT(!check_exchange("TET4", tet));
    SMESH_TEST_ASSERT(!check_exchange("QUAD4", quad));
    SMESH_TEST_ASSERT(!check_exchange("refined HEX8", refine(hex, 1)));
    SMESH_TEST_ASSERT(!check_exchange("refined TET4", refine(tet, 1)));
    SMESH_TEST_ASSERT(!check_exchange("HEX27", promote_to(HEX27, hex)));
    SMESH_TEST_ASSERT(!check_exchange("TET10", promote_to(TET10, tet)));
    SMESH_TEST_ASSERT(!check_exchange("TET15", promote_to(TET15, tet)));
    SMESH_TEST_ASSERT(!check_exchange("QUAD9", promote_to(QUAD9, quad)));
    SMESH_TEST_ASSERT(!check_exchange("HEX8 as TET4", convert_to(TET4, hex)));
    return SMESH_TEST_SUCCESS;
}

int main(int argc, char *argv[]) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_refined);
    SMESH_RUN_TEST(test_transformed);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
