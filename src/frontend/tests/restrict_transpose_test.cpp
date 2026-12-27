// Restrict between two levels of a semi-structured mesh is the transpose of the prolongation, entry
// by entry, also when the mesh mixes HEX8 and TET4 blocks.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include "smesh_family_interface.hpp"
#include "smesh_mesh.hpp"
#include "smesh_restrict.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_sshex8_prolongation.hpp"
#include "smesh_sstet4_prolongation.hpp"
#include "smesh_test.hpp"

using namespace smesh;

namespace {
    int prolongate(const Mesh &coarse, const Mesh &fine, const FamilyInterface *const interface, const real_t *const from, real_t *const to) {
        const int from_level = semistructured_level(coarse), to_level = semistructured_level(fine);
        int       err = SMESH_SUCCESS;

        std::vector<real_t> sums(interface ? static_cast<size_t>(interface->n_nodes()) : 0);
        for (size_t b = 0; b < fine.n_blocks(); ++b) {
            auto            c  = coarse.block(b);
            auto            f  = fine.block(b);
            const ptrdiff_t ne = f->n_elements();
            if (ss_source_family(f->element_type()) == HEX8) {
                err |= sshex8_prolongate(ne, from_level, 1, c->elements()->data(), to_level, 1, f->elements()->data(), 1, from, to);
            } else {
                err |= sstet4_prolongate(ne, from_level, 1, c->elements()->data(), to_level, 1, f->elements()->data(), 1, from, to);
            }
            if (interface) {
#pragma omp parallel
                interface->team_add(b, 1, to, sums.data());
            }
        }
        if (interface) {
#pragma omp parallel
            interface->team_mean(1, sums.data(), to);
        }
        return err;
    }

    int check(const char *name, const std::shared_ptr<Mesh> &macro, const int fine_level, const int coarse_level) {
        auto            fine   = to_semistructured(fine_level, macro, true, false);
        auto            coarse = derefine(fine, coarse_level);
        const ptrdiff_t nf = fine->n_nodes(), nc = coarse->n_nodes();
        auto            restriction = Restrict<real_t>::create(fine, coarse, EXECUTION_SPACE_HOST, 1);
        const auto      interface   = FamilyInterface::create(fine);

        std::vector<real_t> x(static_cast<size_t>(nc)), y(static_cast<size_t>(nf));
        std::vector<real_t> w(static_cast<size_t>(nf)), z(static_cast<size_t>(nc));
        std::vector<double> p(static_cast<size_t>(nf * nc)), r(static_cast<size_t>(nf * nc));
        for (ptrdiff_t j = 0; j < nc; ++j) {
            std::fill(x.begin(), x.end(), 0);
            // What is there before does not count
            std::fill(y.begin(), y.end(), std::numeric_limits<real_t>::quiet_NaN());
            x[static_cast<size_t>(j)] = 1;
            SMESH_TEST_EQ(prolongate(*coarse, *fine, interface.get(), x.data(), y.data()), SMESH_SUCCESS);
            for (ptrdiff_t i = 0; i < nf; ++i) p[static_cast<size_t>(i * nc + j)] = y[static_cast<size_t>(i)];
        }
        for (ptrdiff_t i = 0; i < nf; ++i) {
            std::fill(w.begin(), w.end(), 0);
            std::fill(z.begin(), z.end(), 0);
            w[static_cast<size_t>(i)] = 1;
            SMESH_TEST_EQ(restriction->apply(w.data(), z.data()), SMESH_SUCCESS);
            for (ptrdiff_t j = 0; j < nc; ++j) r[static_cast<size_t>(i * nc + j)] = z[static_cast<size_t>(j)];
        }

        ptrdiff_t differ = 0, lost = 0;
        double    worst  = 0;
        for (ptrdiff_t i = 0; i < nf; ++i) {
            double difference = 0, sum = 0;
            for (ptrdiff_t j = 0; j < nc; ++j) {
                const size_t k = static_cast<size_t>(i * nc + j);
                const double d = std::abs(p[k] - r[k]);
                difference     = d <= difference ? difference : (std::isfinite(d) ? d : 1e30);
                sum += r[k];
            }
            differ += difference > 1e-6;
            lost += std::abs(sum - 1) > 1e-6;
            worst = std::max(worst, difference);
        }
        printf("  %s, level %d to %d: %td of %td fine nodes differ from the transpose by up to %g, %td do not give their whole value\n",
               name, fine_level, coarse_level, differ, nf, worst, lost);
        SMESH_TEST_EQ(lost, ptrdiff_t(0));
        SMESH_TEST_EQ(differ, ptrdiff_t(0));
        return SMESH_TEST_SUCCESS;
    }

    int check_levels(const char *name, const std::shared_ptr<Mesh> &macro) {
        int ret = SMESH_TEST_SUCCESS;
        for (const auto &levels : {std::pair<int, int>{2, 1}, {4, 2}, {4, 1}}) ret |= check(name, macro, levels.first, levels.second);
        return ret;
    }
}  // namespace

static int test_hex8() { return check_levels("hex8", Mesh::create_hex8_cube(Communicator::self(), 2, 2, 2)); }
static int test_tet4() { return check_levels("tet4", Mesh::create_tet4_cube(Communicator::self(), 2, 2, 2)); }
static int test_hex8_and_tet4() { return check_levels("hex8 and tet4", Mesh::create_hex8_tet4_cube(Communicator::self(), 2, 2, 2)); }
/// The first block does not have all the nodes that hexahedra and tetrahedra have in common.
static int test_two_blocks_of_tet4_and_hex8() {
    auto mesh = Mesh::create_hex8_tet4_cube(Communicator::self(), 2, 2, 2);
    auto part = create_host_buffer<element_idx_t>(static_cast<size_t>(mesh->n_elements(1) / 2));
    for (size_t i = 0; i < part->size(); ++i) part->data()[i] = static_cast<element_idx_t>(i);
    SMESH_TEST_EQ(mesh->split_block(part, "part", 1), SMESH_SUCCESS);
    auto hex = mesh->block(0);
    mesh->remove_block(0);
    mesh->add_block(hex);
    return check_levels("two blocks of tet4 and hex8", mesh);
}

int main(int argc, char *argv[]) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_hex8);
    SMESH_RUN_TEST(test_tet4);
    SMESH_RUN_TEST(test_hex8_and_tet4);
    SMESH_RUN_TEST(test_two_blocks_of_tet4_and_hex8);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
