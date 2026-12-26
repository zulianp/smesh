#include <cstdlib>
#include <memory>
#include <vector>

#include "smesh_elem_type.hpp"
#include "smesh_graph.hpp"
#include "smesh_mesh.hpp"
#include "smesh_multiblock_graph.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_test.hpp"

using namespace smesh;

// Graphs of meshes where one node, the first, belongs to every element and the
// elements share nothing else: the rows are known, and the first one is as long
// as the test wants it.

namespace {

constexpr ptrdiff_t N_ELEMENTS = 1500;

// Corners of the reference elements, the shared one first.
const std::vector<std::vector<geom_t>> &corners(const enum ElemType type) {
    static const std::vector<std::vector<geom_t>> quad    = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    static const std::vector<std::vector<geom_t>> tet     = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    static const std::vector<std::vector<geom_t>> pyramid = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0.5, 0.5, 1}};
    static const std::vector<std::vector<geom_t>> wedge   = {
            {0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {0, 1, 1}};
    static const std::vector<std::vector<geom_t>> hex = {
            {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    switch (type) {
        case QUAD4: return quad;
        case TET4: return tet;
        case PYRAMID5: return pyramid;
        case WEDGE6: return wedge;
        default: return hex;
    }
}

// One block of N_ELEMENTS for each type.
std::shared_ptr<Mesh> fan(const std::vector<enum ElemType> &types) {
    ptrdiff_t n_nodes = 1;
    for (const auto t : types) n_nodes += N_ELEMENTS * (elem_num_nodes(t) - 1);

    const int dim    = types[0] == QUAD4 ? 2 : 3;
    auto      points = create_host_buffer<geom_t>(dim, n_nodes);
    for (int d = 0; d < dim; ++d) points->data()[d][0] = 0;

    std::vector<std::shared_ptr<Mesh::Block>> blocks;
    ptrdiff_t                                 next = 1;
    for (const auto t : types) {
        const auto &x        = corners(t);
        const int   nxe      = elem_num_nodes(t);
        auto        elements = create_host_buffer<idx_t>(nxe, N_ELEMENTS);
        for (ptrdiff_t e = 0; e < N_ELEMENTS; ++e) {
            elements->data()[0][e] = 0;
            for (int i = 1; i < nxe; ++i, ++next) {
                elements->data()[i][e] = static_cast<idx_t>(next);
                for (int d = 0; d < dim; ++d) points->data()[d][next] = x[i][d] * (1 + e);
            }
        }
        blocks.push_back(std::make_shared<Mesh::Block>(type_to_string(t), t, elements));
    }
    return std::make_shared<Mesh>(Communicator::self(), blocks, points);
}

// Each row lists the nodes of the node's own element (all of them, or those
// after it); the first row those of all elements.
template <typename Count, typename Idx>
int check_rows(const Mesh &mesh, const Count *const rowptr, const Idx *const colidx, const bool upper) {
    std::vector<ptrdiff_t> first(mesh.n_nodes()), last(mesh.n_nodes());
    for (size_t b = 0; b < mesh.n_blocks(); ++b) {
        const auto elements = mesh.elements(b)->data();
        const int  nxe      = elem_num_nodes(mesh.element_type(b));
        for (ptrdiff_t e = 0; e < mesh.n_elements(b); ++e) {
            for (int i = 1; i < nxe; ++i) {
                first[elements[i][e]] = elements[1][e];
                last[elements[i][e]]  = elements[nxe - 1][e];
            }
        }
    }

    SMESH_TEST_EQ(static_cast<ptrdiff_t>(rowptr[1] - rowptr[0]), mesh.n_nodes() - upper);
    for (ptrdiff_t k = 0; k < mesh.n_nodes() - upper; ++k) {
        SMESH_TEST_EQ(static_cast<ptrdiff_t>(colidx[k]), k + upper);
    }
    for (ptrdiff_t i = 1; i < mesh.n_nodes(); ++i) {
        std::vector<ptrdiff_t> row;
        if (!upper) row.push_back(0);
        for (ptrdiff_t j = upper ? i + 1 : first[i]; j <= last[i]; ++j) row.push_back(j);
        SMESH_TEST_EQ(static_cast<size_t>(rowptr[i + 1] - rowptr[i]), row.size());
        for (size_t k = 0; k < row.size(); ++k) {
            SMESH_TEST_EQ(static_cast<ptrdiff_t>(colidx[rowptr[i] + k]), row[k]);
        }
    }
    return SMESH_TEST_SUCCESS;
}

}  // namespace

int test_one_block() {
    auto     mesh = fan({TET4});
    count_t *rowptr{nullptr};
    idx_t   *colidx{nullptr};

    for (const char *serial : {"0", "1"}) {
        setenv("SMESH_CRS_FAST_SERIAL", serial, 1);
        SMESH_TEST_EQ(create_crs_graph_for_elem_type(
                              TET4, mesh->n_elements(), mesh->n_nodes(), mesh->elements(0)->data(), &rowptr, &colidx),
                      SMESH_SUCCESS);
        SMESH_TEST_EQ(check_rows(*mesh, rowptr, colidx, false), SMESH_TEST_SUCCESS);
        SMESH_FREE(rowptr);
        SMESH_FREE(colidx);
    }
    unsetenv("SMESH_CRS_FAST_SERIAL");

    SMESH_TEST_EQ(create_crs_graph_upper_triangular_from_element(
                          mesh->n_elements(), mesh->n_nodes(), 4, mesh->elements(0)->data(), &rowptr, &colidx),
                  SMESH_SUCCESS);
    SMESH_TEST_EQ(check_rows(*mesh, rowptr, colidx, true), SMESH_TEST_SUCCESS);
    SMESH_FREE(rowptr);
    SMESH_FREE(colidx);
    return SMESH_TEST_SUCCESS;
}

int test_several_blocks() {
    auto mesh  = fan({TET4, HEX8});
    auto graph = mesh->node_to_node_graph();
    SMESH_TEST_EQ(check_rows(*mesh, graph->rowptr()->data(), graph->colidx()->data(), false), SMESH_TEST_SUCCESS);
    auto upper = mesh->node_to_node_graph_upper_triangular();
    SMESH_TEST_EQ(check_rows(*mesh, upper->rowptr()->data(), upper->colidx()->data(), true), SMESH_TEST_SUCCESS);

    // The edges at the shared node: 3 of a tetrahedron, 3 of a hexahedron.
    auto edges = mesh->edge_graph();
    SMESH_TEST_EQ(static_cast<ptrdiff_t>(edges->rowptr()->data()[1]), N_ELEMENTS * 6);
    return SMESH_TEST_SUCCESS;
}

int test_semistructured() {
    // An edge has one node inside at level 2, a quadrilateral face one, a hexahedron one.
    const std::vector<std::pair<std::vector<enum ElemType>, std::vector<int>>> meshes = {
            {{QUAD4}, {4 + 4 + 1}},
            {{TET4}, {4 + 6}},
            {{HEX8}, {8 + 12 + 6 + 1}},
            {{WEDGE6}, {6 + 9 + 3}},
            {{PYRAMID5}, {5 + 8 + 1}},
            {{HEX8, TET4}, {27, 10}},
            {{HEX8, TET4, WEDGE6, PYRAMID5}, {27, 10, 18, 14}}};
    for (const auto &m : meshes) {
        auto ss = to_semistructured(2, fan(m.first), false, false);
        SMESH_TEST_ASSERT(ss != nullptr);
        ptrdiff_t n_nodes = 1;
        for (const int nxe : m.second) n_nodes += N_ELEMENTS * (nxe - 1);
        SMESH_TEST_EQ(ss->n_nodes(), n_nodes);

        // The matrix graph couples the nodes of a micro hexahedron, of the whole macro element otherwise.
        if (m.first.size() > 1) continue;
        const int coupled = m.first[0] == HEX8 ? 8 : m.second[0];
        SMESH_TEST_EQ(static_cast<ptrdiff_t>(ss->node_to_node_graph()->rowptr()->data()[1]), 1 + N_ELEMENTS * (coupled - 1));
    }
    return SMESH_TEST_SUCCESS;
}

int main(int argc, char *argv[]) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_one_block);
    SMESH_RUN_TEST(test_several_blocks);
    SMESH_RUN_TEST(test_semistructured);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
