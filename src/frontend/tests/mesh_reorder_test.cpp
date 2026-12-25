// SFC::reorder: what is numbered by node or by element follows the reordering. The node mapping
// names each node's position in the file, the nodesets their nodes, and a graph built before the
// reordering is built anew.

#include <algorithm>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "smesh_mesh.hpp"
#include "smesh_mesh_reorder.hpp"
#include "smesh_nodeset.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_test.hpp"

using namespace smesh;

namespace {
    using Points = std::vector<std::vector<geom_t>>;

    Points copy_points(const Mesh &mesh) {
        Points ret;
        for (int d = 0; d < mesh.spatial_dimension(); ++d) {
            const geom_t *const p = mesh.points()->data()[d];
            ret.emplace_back(p, p + mesh.n_nodes());
        }
        return ret;
    }

    bool same_point(const Points &a, const ptrdiff_t i, const Mesh &mesh, const ptrdiff_t j) {
        for (size_t d = 0; d < a.size(); ++d) {
            if (a[d][static_cast<size_t>(i)] != mesh.points()->data()[d][j]) return false;
        }
        return true;
    }

    // Two nodes in a graph's row share an element.
    ptrdiff_t wrong_graph_entries(Mesh &mesh) {
        auto                           graph = mesh.node_to_node_graph();
        const ptrdiff_t                n     = mesh.n_nodes();
        std::vector<std::vector<bool>> joined(static_cast<size_t>(n), std::vector<bool>(static_cast<size_t>(n), false));
        for (const auto &block : mesh.blocks()) {
            idx_t **const elements = block->elements()->data();
            const int     nxe      = block->n_nodes_per_element();
            for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
                for (int a = 0; a < nxe; ++a) {
                    for (int b = 0; b < nxe; ++b) joined[elements[a][e]][elements[b][e]] = true;
                }
            }
        }
        ptrdiff_t wrong = 0;
        for (ptrdiff_t i = 0; i < n; ++i) {
            for (count_t k = graph->rowptr()->data()[i]; k < graph->rowptr()->data()[i + 1]; ++k) {
                wrong += !joined[static_cast<size_t>(i)][static_cast<size_t>(graph->colidx()->data()[k])];
            }
        }
        return wrong;
    }

    int check(const char *name, const std::shared_ptr<Mesh> &mesh) {
        const ptrdiff_t n = mesh->n_nodes();

        // The file has the nodes in the reverse order.
        auto mapping = create_host_buffer<idx_t>(n);
        for (ptrdiff_t i = 0; i < n; ++i) mapping->data()[i] = static_cast<idx_t>(n - 1 - i);
        mesh->set_node_mapping(mapping);

        const std::vector<idx_t> picked = {0, static_cast<idx_t>(n / 3), static_cast<idx_t>(n - 1)};
        auto                     nodes  = create_host_buffer<idx_t>(static_cast<ptrdiff_t>(picked.size()));
        std::copy(picked.begin(), picked.end(), nodes->data());
        auto nodeset = Nodeset::create(mesh->comm(), nodes);
        mesh->add_nodeset("picked", nodeset);

        const Points before = copy_points(*mesh);
        SMESH_TEST_EQ(wrong_graph_entries(*mesh), ptrdiff_t(0));

        SMESH_TEST_EQ(SFC("random3").reorder(*mesh), SMESH_SUCCESS);

        auto file_ids = mesh->node_mapping();
        SMESH_TEST_ASSERT(file_ids != nullptr);
        ptrdiff_t moved = 0, wrong_mapping = 0, wrong_nodeset = 0;
        for (ptrdiff_t i = 0; i < n; ++i) {
            moved += !same_point(before, i, *mesh, i);
            wrong_mapping += !same_point(before, n - 1 - file_ids->data()[i], *mesh, i);
        }
        for (size_t k = 0; k < picked.size(); ++k) {
            wrong_nodeset += !same_point(before, picked[k], *mesh, nodeset->nodes()->data()[k]);
        }
        const ptrdiff_t wrong_graph = wrong_graph_entries(*mesh);
        printf("  %s: %td of %td nodes moved; wrong: %td of the mapping, %td of the nodeset, %td graph entries\n",
               name, moved, n, wrong_mapping, wrong_nodeset, wrong_graph);
        SMESH_TEST_ASSERT(moved > n / 2);
        SMESH_TEST_EQ(wrong_mapping, ptrdiff_t(0));
        SMESH_TEST_EQ(wrong_nodeset, ptrdiff_t(0));
        SMESH_TEST_EQ(wrong_graph, ptrdiff_t(0));
        return SMESH_TEST_SUCCESS;
    }
}  // namespace

static int test_single_block() { return check("hex8", Mesh::create_hex8_cube(Communicator::self(), 4, 3, 5)); }

static int test_multiblock() {
    return check("checkerboard", Mesh::create_hex8_checkerboard_cube(Communicator::self(), 4, 4, 2));
}

static int test_semistructured() {
    return check("semi-structured hex8",
                 to_semistructured(2, Mesh::create_hex8_cube(Communicator::self(), 3, 2, 2), true, false));
}

// Nodes of no element: they keep a place of their own, after the others.
static int test_nodes_of_no_element() {
    auto            mesh = Mesh::create_hex8_cube(Communicator::self(), 3, 2, 2);
    const ptrdiff_t n = mesh->n_nodes(), extra = 5;
    auto            points = create_host_buffer<geom_t>(3, n + extra);
    for (int d = 0; d < 3; ++d) {
        for (ptrdiff_t i = 0; i < n; ++i) points->data()[d][i + extra] = mesh->points()->data()[d][i];
        for (ptrdiff_t i = 0; i < extra; ++i) points->data()[d][i] = static_cast<geom_t>(10 + i);
    }
    idx_t **const elements = mesh->elements(0)->data();
    for (int v = 0; v < 8; ++v) {
        for (ptrdiff_t e = 0; e < mesh->n_elements(); ++e) elements[v][e] += static_cast<idx_t>(extra);
    }
    mesh->set_points(points);
    return check("hex8 and 5 nodes of no element", mesh);
}

int main(int argc, char *argv[]) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_single_block);
    SMESH_RUN_TEST(test_multiblock);
    SMESH_RUN_TEST(test_semistructured);
    SMESH_RUN_TEST(test_nodes_of_no_element);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
