#include <algorithm>
#include <cstdlib>
#include <set>
#include <vector>

#include "smesh_elem_type.hpp"
#include "smesh_graph.hpp"
#include "smesh_multiblock_graph.hpp"
#include "smesh_test.hpp"

using namespace smesh;

// The elements at each node and the graphs between nodes, against ones built
// entry by entry on one thread.

namespace {

struct Blocks {
    ptrdiff_t                            n_nodes{0};
    std::vector<enum ElemType>           types;
    std::vector<ptrdiff_t>               n_elements;
    std::vector<std::vector<i32>>        nodes;     // block and node number: the elements' nodes
    std::vector<const i32 *>             columns;   // the same as pointers
    std::vector<const i32 *const *>      elements;

    void add(const enum ElemType type, const ptrdiff_t n) {
        types.push_back(type);
        n_elements.push_back(n);
        for (int v = 0; v < elem_num_nodes(type); ++v) nodes.emplace_back(n);
    }

    i32 &node(const size_t block, const int v, const ptrdiff_t e) {
        size_t first = 0;
        for (size_t b = 0; b < block; ++b) first += elem_num_nodes(types[b]);
        return nodes[first + v][e];
    }

    void finish() {
        for (const auto &c : nodes) columns.push_back(c.data());
        size_t first = 0;
        for (const auto t : types) {
            elements.push_back(&columns[first]);
            first += elem_num_nodes(t);
        }
    }
};

// Elements of nodes far apart, drawn by a linear congruence. One node has many
// elements, some have none, and an element has a node twice.
Blocks scattered(const std::vector<enum ElemType> &types, const ptrdiff_t n) {
    Blocks ret;
    ret.n_nodes = 2 * n;
    for (const auto t : types) ret.add(t, n);
    unsigned long long seed = 12345;
    for (size_t b = 0; b < types.size(); ++b) {
        for (ptrdiff_t e = 0; e < n; ++e) {
            for (int v = 0; v < elem_num_nodes(types[b]); ++v) {
                seed                = (seed * 6364136223846793005ULL) + 1442695040888963407ULL;
                ret.node(b, v, e) = static_cast<i32>((seed >> 33) % static_cast<unsigned long long>(2 * n - 7));
            }
            if (e % 5 == 0) ret.node(b, e % elem_num_nodes(types[b]), e) = 3;
        }
        ret.node(b, 0, 1) = 11;
        ret.node(b, 2, 1) = 11;
    }
    ret.finish();
    return ret;
}

// Two rows of quadrilaterals, a block each.
Blocks strip(const i32 n) {
    Blocks ret;
    ret.n_nodes = 3 * (n + 1);
    for (i32 b = 0; b < 2; ++b) {
        ret.add(QUAD4, n);
        for (i32 e = 0; e < n; ++e) {
            const i32 corner = b * (n + 1) + e;
            ret.node(b, 0, e) = corner;
            ret.node(b, 1, e) = corner + 1;
            ret.node(b, 2, e) = corner + n + 2;
            ret.node(b, 3, e) = corner + n + 1;
        }
    }
    ret.finish();
    return ret;
}

int same_rows(const std::vector<std::set<i32>> &expected, const i32 *const rowptr, const i32 *const colidx) {
    SMESH_TEST_EQ(rowptr[0], 0);
    for (size_t i = 0; i < expected.size(); ++i) {
        SMESH_TEST_EQ(static_cast<size_t>(rowptr[i + 1] - rowptr[i]), expected[i].size());
        SMESH_TEST_ASSERT(std::equal(expected[i].begin(), expected[i].end(), colidx + rowptr[i]));
    }
    return SMESH_TEST_SUCCESS;
}

int check(const Blocks &m) {
    const auto n_blocks = static_cast<block_idx_t>(m.types.size());

    // By block, then by the node's number in the element, then by element.
    std::vector<std::vector<i32>>         element(m.n_nodes), over_all(m.n_nodes);
    std::vector<std::vector<block_idx_t>> block(m.n_nodes);
    std::vector<std::set<i32>>            rows(m.n_nodes), upper(m.n_nodes);
    ptrdiff_t                             base = 0;
    for (block_idx_t b = 0; b < n_blocks; ++b) {
        const int nxe = elem_num_nodes(m.types[b]);
        for (int v = 0; v < nxe; ++v) {
            for (ptrdiff_t e = 0; e < m.n_elements[b]; ++e) {
                const i32 node = m.elements[b][v][e];
                element[node].push_back(static_cast<i32>(e));
                over_all[node].push_back(static_cast<i32>(base + e));
                block[node].push_back(b);
                for (int w = 0; w < nxe; ++w) {
                    rows[node].insert(m.elements[b][w][e]);
                    if (m.elements[b][w][e] > node) upper[node].insert(m.elements[b][w][e]);
                }
            }
        }
        base += m.n_elements[b];
    }

    block_idx_t *number{nullptr};
    i32         *ptr{nullptr}, *idx{nullptr}, *rowptr{nullptr}, *colidx{nullptr};
    const auto   same_lists = [&](const std::vector<std::vector<i32>> &expected) {
        for (ptrdiff_t i = 0; i < m.n_nodes; ++i) {
            SMESH_TEST_EQ(static_cast<size_t>(ptr[i + 1] - ptr[i]), expected[i].size());
            SMESH_TEST_ASSERT(std::equal(expected[i].begin(), expected[i].end(), idx + ptr[i]));
        }
        return SMESH_TEST_SUCCESS;
    };

    create_multiblock_n2e<i32, i32, i32>(
            n_blocks, m.types.data(), m.n_elements.data(), m.elements.data(), m.n_nodes, nullptr, &ptr, &idx);
    SMESH_TEST_EQ(same_lists(over_all), SMESH_TEST_SUCCESS);
    free(ptr);
    free(idx);

    create_multiblock_n2e<i32, i32, i32>(
            n_blocks, m.types.data(), m.n_elements.data(), m.elements.data(), m.n_nodes, &number, &ptr, &idx);
    SMESH_TEST_EQ(same_lists(element), SMESH_TEST_SUCCESS);
    for (ptrdiff_t i = 0; i < m.n_nodes; ++i) {
        SMESH_TEST_ASSERT(std::equal(block[i].begin(), block[i].end(), number + ptr[i]));
    }
    create_multiblock_crs_graph_from_n2e<i32, i32, i32>(n_blocks,
                                                        m.types.data(),
                                                        m.n_elements.data(),
                                                        m.n_nodes,
                                                        m.elements.data(),
                                                        ptr,
                                                        idx,
                                                        number,
                                                        &rowptr,
                                                        &colidx);
    SMESH_TEST_EQ(same_rows(rows, rowptr, colidx), SMESH_TEST_SUCCESS);
    free(rowptr);
    free(colidx);
    create_multiblock_crs_graph_upper_triangular_from_n2e<i32, i32, i32>(n_blocks,
                                                                         m.types.data(),
                                                                         m.n_elements.data(),
                                                                         m.n_nodes,
                                                                         m.elements.data(),
                                                                         ptr,
                                                                         idx,
                                                                         number,
                                                                         &rowptr,
                                                                         &colidx);
    SMESH_TEST_EQ(same_rows(upper, rowptr, colidx), SMESH_TEST_SUCCESS);
    free(rowptr);
    free(colidx);
    free(ptr);
    free(idx);
    free(number);

    if (n_blocks == 1) {
        const int nxe = elem_num_nodes(m.types[0]);
        create_n2e<i32, i32, i32>(m.n_elements[0], m.n_nodes, nxe, m.elements[0], &ptr, &idx);
        SMESH_TEST_EQ(same_lists(element), SMESH_TEST_SUCCESS);
        free(ptr);
        free(idx);
        create_crs_graph_for_elem_type<i32, i32>(m.types[0], m.n_elements[0], m.n_nodes, m.elements[0], &rowptr, &colidx);
        SMESH_TEST_EQ(same_rows(rows, rowptr, colidx), SMESH_TEST_SUCCESS);
        free(rowptr);
        free(colidx);
        create_crs_graph_upper_triangular_from_element<i32, i32>(
                m.n_elements[0], m.n_nodes, nxe, m.elements[0], &rowptr, &colidx);
        SMESH_TEST_EQ(same_rows(upper, rowptr, colidx), SMESH_TEST_SUCCESS);
        free(rowptr);
        free(colidx);
    }
    return SMESH_TEST_SUCCESS;
}

}  // namespace

int test_one_block() {
    for (const auto type : {TRI3, TET4, HEX8, TET10, HEX27}) {
        SMESH_TEST_EQ(check(scattered({type}, 3000)), SMESH_TEST_SUCCESS);
    }
    return SMESH_TEST_SUCCESS;
}

int test_several_blocks() {
    SMESH_TEST_EQ(check(scattered({HEX8, TET4, WEDGE6, PYRAMID5}, 2000)), SMESH_TEST_SUCCESS);
    return check(strip(50));
}

int test_fewer_nodes_than_threads() {
    Blocks one;
    one.n_nodes = 5;
    one.add(TET4, 1);
    for (int v = 0; v < 4; ++v) one.node(0, v, 0) = v;
    one.finish();
    SMESH_TEST_EQ(check(one), SMESH_TEST_SUCCESS);

    Blocks none;
    none.n_nodes = 3;
    none.add(TET4, 0);
    none.finish();
    return check(none);
}

// Every edge once, those on the boundary too, which one element has.
int test_edges_of_quadrilaterals() {
    constexpr i32 N = 50;
    const auto    m = strip(N);

    std::vector<std::set<i32>> edges(m.n_nodes);
    for (int b = 0; b < 2; ++b) {
        for (ptrdiff_t e = 0; e < N; ++e) {
            for (int v = 0; v < 4; ++v) {
                const i32 i = m.elements[b][v][e], j = m.elements[b][(v + 1) % 4][e];
                edges[std::min(i, j)].insert(std::max(i, j));
            }
        }
    }

    block_idx_t *number{nullptr};
    i32         *ptr{nullptr}, *idx{nullptr}, *rowptr{nullptr}, *colidx{nullptr};
    create_multiblock_n2e<i32, i32, i32>(
            2, m.types.data(), m.n_elements.data(), m.elements.data(), m.n_nodes, &number, &ptr, &idx);
    create_multiblock_edge_graph_from_n2e<i32, i32, i32>(
            2, m.types.data(), m.n_elements.data(), m.elements.data(), m.n_nodes, ptr, idx, number, &rowptr, &colidx);
    SMESH_TEST_EQ(same_rows(edges, rowptr, colidx), SMESH_TEST_SUCCESS);
    SMESH_TEST_EQ(rowptr[m.n_nodes], 3 * N + 2 * (N + 1));
    free(number);
    free(ptr);
    free(idx);
    free(rowptr);
    free(colidx);
    return SMESH_TEST_SUCCESS;
}

int main(int argc, char *argv[]) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_one_block);
    SMESH_RUN_TEST(test_several_blocks);
    SMESH_RUN_TEST(test_fewer_nodes_than_threads);
    SMESH_RUN_TEST(test_edges_of_quadrilaterals);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
