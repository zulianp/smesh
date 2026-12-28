#ifndef SMESH_MULTIBLOCK_GRAPH_IMPL_HPP
#define SMESH_MULTIBLOCK_GRAPH_IMPL_HPP

#include "smesh_multiblock_graph.hpp"
#include "smesh_node_graph.hpp"
#include "smesh_alloc.hpp"
#include "smesh_adjacency.hpp"
#include "smesh_graph.hpp"
#include "smesh_sort.hpp"

#include <algorithm>
#include <cstring>
#include <vector>

namespace smesh {

template <typename idx_t, typename count_t, typename element_idx_t>
int create_multiblock_n2e(const block_idx_t n_blocks,
                         const enum ElemType element_types[],
                         const ptrdiff_t n_elements[],
                         const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT elements[],
                         const ptrdiff_t n_nodes,
                         block_idx_t **out_block_number, count_t **out_n2eptr,
                         element_idx_t **out_elindex) {
  create_node_elements<idx_t, count_t, element_idx_t>(
      n_blocks,
      [=](const block_idx_t b) { return elem_num_nodes(element_types[b]); },
      n_elements, elements, n_nodes, out_block_number, out_n2eptr, out_elindex);
  return SMESH_SUCCESS;
}

inline int max_nodes_per_element(const block_idx_t n_blocks,
                                 const enum ElemType element_types[]) {
  int max_nxe = 0;
  for (block_idx_t b = 0; b < n_blocks; ++b) {
    max_nxe = std::max(max_nxe, elem_num_nodes(element_types[b]));
  }
  return max_nxe;
}

template <typename idx_t, typename count_t, typename element_idx_t>
int create_multiblock_crs_graph_from_n2e(
    const block_idx_t n_blocks, const enum ElemType element_types[],
    const ptrdiff_t n_elements[], const ptrdiff_t n_nodes,
    const idx_t *const SMESH_RESTRICT*const SMESH_RESTRICT elems[],
    const count_t *const SMESH_RESTRICT n2eptr,
    const element_idx_t *const SMESH_RESTRICT elindex,
    const block_idx_t *const SMESH_RESTRICT block_number, count_t **out_rowptr,
    idx_t **out_colidx) {
  SMESH_UNUSED(n_elements);
  create_node_rows<idx_t, count_t>(
      n_nodes, n2eptr, max_nodes_per_element(n_blocks, element_types),
      [=](const ptrdiff_t node, idx_t *const SMESH_RESTRICT out) {
        ptrdiff_t n = 0;
        for (count_t e = n2eptr[node]; e < n2eptr[node + 1]; ++e) {
          const element_idx_t eidx = elindex[e];
          const block_idx_t b = block_number[e];
          SMESH_ASSERT(b < n_blocks);
          SMESH_ASSERT(eidx < n_elements[b]);
          const int nnodesxelem = elem_num_nodes(element_types[b]);
          for (int edof_i = 0; edof_i < nnodesxelem; ++edof_i) {
            out[n++] = elems[b][edof_i][eidx];
          }
        }
        return n;
      },
      out_rowptr, out_colidx);
  return SMESH_SUCCESS;
}

template <typename idx_t, typename count_t, typename element_idx_t>
int create_multiblock_crs_graph(const block_idx_t n_blocks,
                               const enum ElemType element_types[],
                               const ptrdiff_t n_elements[],
                               const idx_t *const SMESH_RESTRICT*const SMESH_RESTRICT elems[],
                               const ptrdiff_t n_nodes,
                               count_t **out_rowptr, idx_t **out_colidx) {
  block_idx_t *block_number = 0;
  count_t *n2eptr = 0;
  element_idx_t *elindex = 0;

  create_multiblock_n2e(n_blocks, element_types, n_elements, elems, n_nodes,
                       &block_number, &n2eptr, &elindex);
  create_multiblock_crs_graph_from_n2e(n_blocks, element_types, n_elements,
                                      n_nodes, elems, n2eptr, elindex,
                                      block_number, out_rowptr, out_colidx);

  SMESH_FREE(block_number);
  SMESH_FREE(n2eptr);
  SMESH_FREE(elindex);

  return SMESH_SUCCESS;
}

template <typename idx_t, typename count_t, typename element_idx_t>
int create_multiblock_crs_graph_upper_triangular_from_n2e(
    const block_idx_t n_blocks, const enum ElemType element_types[],
    const ptrdiff_t n_elements[], const ptrdiff_t n_nodes,
    const idx_t *const SMESH_RESTRICT*const SMESH_RESTRICT elems[],
    const count_t *const SMESH_RESTRICT n2eptr,
    const element_idx_t *const SMESH_RESTRICT elindex,
    const block_idx_t *const SMESH_RESTRICT block_number, count_t **out_rowptr,
    idx_t **out_colidx) {
  SMESH_UNUSED(n_elements);
  create_node_rows<idx_t, count_t>(
      n_nodes, n2eptr, max_nodes_per_element(n_blocks, element_types),
      [=](const ptrdiff_t node, idx_t *const SMESH_RESTRICT out) {
        ptrdiff_t n = 0;
        for (count_t e = n2eptr[node]; e < n2eptr[node + 1]; ++e) {
          const element_idx_t eidx = elindex[e];
          const block_idx_t b = block_number[e];
          SMESH_ASSERT(b < n_blocks);
          SMESH_ASSERT(eidx < n_elements[b]);
          const int nnodesxelem = elem_num_nodes(element_types[b]);
          for (int edof_i = 0; edof_i < nnodesxelem; ++edof_i) {
            const idx_t neighnode = elems[b][edof_i][eidx];
            if (neighnode > node) {
              out[n++] = neighnode;
            }
          }
        }
        return n;
      },
      out_rowptr, out_colidx);
  return SMESH_SUCCESS;
}

template <typename idx_t, typename count_t, typename element_idx_t>
int create_multiblock_crs_graph_upper_triangular(
    const block_idx_t n_blocks, const enum ElemType element_types[],
    const ptrdiff_t n_elements[], const idx_t *const SMESH_RESTRICT*const SMESH_RESTRICT elems[],
    const ptrdiff_t n_nodes, count_t **out_rowptr, idx_t **out_colidx) {
  block_idx_t *block_number = 0;
  count_t *n2eptr = 0;
  element_idx_t *elindex = 0;

  create_multiblock_n2e(n_blocks, element_types, n_elements, elems, n_nodes,
                       &block_number, &n2eptr, &elindex);
  create_multiblock_crs_graph_upper_triangular_from_n2e(
      n_blocks, element_types, n_elements, n_nodes, elems, n2eptr, elindex,
      block_number, out_rowptr, out_colidx);

  SMESH_FREE(block_number);
  SMESH_FREE(n2eptr);
  SMESH_FREE(elindex);

  return SMESH_SUCCESS;
}

template <typename idx_t, typename count_t, typename element_idx_t>
int create_multiblock_dual_graph_from_n2e(
    const block_idx_t n_blocks, const enum ElemType element_types[],
    const ptrdiff_t n_elements[], const ptrdiff_t n_nodes,
    const idx_t *const SMESH_RESTRICT*const SMESH_RESTRICT elems[],
    const count_t *const SMESH_RESTRICT n2eptr,
    const element_idx_t *const SMESH_RESTRICT elindex,
    const block_idx_t *const SMESH_RESTRICT block_number,
    count_t **out_dual_eptr, element_idx_t **out_dual_eidx,
    block_idx_t **out_dual_eblock) {
  SMESH_UNUSED(n_nodes);

  element_idx_t *block_base =
      (element_idx_t *)SMESH_ALLOC((n_blocks + 1) * sizeof(element_idx_t));

  ptrdiff_t total_elements = 0;
  element_idx_t global_base = 0;
  for (block_idx_t b = 0; b < n_blocks; ++b) {
    block_base[b] = global_base;
    global_base += static_cast<element_idx_t>(n_elements[b]);
    total_elements += n_elements[b];
  }
  block_base[n_blocks] = global_base;

  int *nnodesxelem = (int *)SMESH_ALLOC(n_blocks * sizeof(int));
  int *nsides = (int *)SMESH_ALLOC(n_blocks * sizeof(int));

  ptrdiff_t n_overestimated_connections = 0;
  for (block_idx_t b = 0; b < n_blocks; ++b) {
    enum ElemType element_type_for_algo = element_types[b];
    if (element_type_for_algo == TET10) {
      element_type_for_algo = TET4;
    } else if (element_type_for_algo == TRI6) {
      element_type_for_algo = TRI3;
    }

    nsides[b] = elem_num_sides(element_type_for_algo);
    nnodesxelem[b] = elem_num_nodes(element_type_for_algo);

    n_overestimated_connections += n_elements[b] * nsides[b];
  }

  const ptrdiff_t extra_buffer_space = 1000;

  int *connection_counter = (int *)SMESH_CALLOC(
      static_cast<size_t>(total_elements), sizeof(int));

  count_t *dual_e_ptr =
      (count_t *)SMESH_ALLOC(static_cast<size_t>(total_elements + 1) * sizeof(count_t));
  dual_e_ptr[0] = 0;

  element_idx_t *dual_eidx = (element_idx_t *)SMESH_ALLOC(
      static_cast<size_t>(n_overestimated_connections + extra_buffer_space) *
      sizeof(element_idx_t));
  block_idx_t *dual_eblock = (block_idx_t *)SMESH_ALLOC(
      static_cast<size_t>(n_overestimated_connections + extra_buffer_space) *
      sizeof(block_idx_t));

  element_idx_t g = 0;
  for (block_idx_t b = 0; b < n_blocks; ++b) {
    for (ptrdiff_t e = 0; e < n_elements[b]; ++e, ++g) {
      const count_t offset = dual_e_ptr[g];
      element_idx_t *elist = &dual_eidx[offset];
      block_idx_t *blist = &dual_eblock[offset];

      int count_common = 0;

      for (int en = 0; en < nnodesxelem[b]; ++en) {
        const idx_t node = elems[b][en][e];

        for (count_t eii = n2eptr[node]; eii < n2eptr[node + 1]; ++eii) {
          const block_idx_t b_adj = block_number[eii];
          const element_idx_t e_adj = elindex[eii];

          SMESH_ASSERT(b_adj < n_blocks);
          SMESH_ASSERT(e_adj < n_elements[b_adj]);

          const element_idx_t g_adj = block_base[b_adj] + e_adj;
          const ptrdiff_t g_adj_p = static_cast<ptrdiff_t>(g_adj);
          SMESH_ASSERT(g_adj_p < total_elements);

          if (connection_counter[g_adj_p] == 0) {
            const ptrdiff_t write_pos =
                static_cast<ptrdiff_t>(offset) + count_common;
            SMESH_ASSERT(write_pos <
                         n_overestimated_connections + extra_buffer_space);
            SMESH_UNUSED(write_pos);

            elist[count_common] = g_adj;
            blist[count_common] = b_adj;
            ++count_common;
          }

          connection_counter[g_adj_p]++;
        }
      }

      connection_counter[static_cast<ptrdiff_t>(g)] = 0;

      int actual_count = 0;

      for (int ec = 0; ec < count_common; ++ec) {
        const element_idx_t g_adj = elist[ec];
        const ptrdiff_t g_adj_p = static_cast<ptrdiff_t>(g_adj);
        const int overlap = connection_counter[g_adj_p];
        const block_idx_t b_adj = blist[ec];

        if (elem_overlap_is_full_side(element_types[b], overlap) &&
            elem_overlap_is_full_side(element_types[b_adj], overlap)) {
          elist[actual_count] = g_adj - block_base[b_adj];
          blist[actual_count] = b_adj;
          ++actual_count;
        }

        connection_counter[g_adj_p] = 0;
      }

      dual_e_ptr[g + 1] = offset + actual_count;
    }
  }

  SMESH_FREE(block_base);
  SMESH_FREE(nnodesxelem);
  SMESH_FREE(nsides);
  SMESH_FREE(connection_counter);

  *out_dual_eptr = dual_e_ptr;
  *out_dual_eidx = dual_eidx;
  *out_dual_eblock = dual_eblock;

  return SMESH_SUCCESS;
}

template <typename idx_t, typename count_t, typename element_idx_t>
static enum ElemType element_type_for_adjacency(enum ElemType element_type) {
  if (element_type == TET10) {
    return TET4;
  }
  if (element_type == TRI6) {
    return TRI3;
  }
  return element_type;
}

template <typename idx_t, typename count_t, typename element_idx_t>
int create_multiblock_half_face_table_for_block(
    const block_idx_t target_block, const block_idx_t n_blocks,
    const enum ElemType element_types[], const ptrdiff_t n_elements[],
    const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT elems[],
    const count_t *const SMESH_RESTRICT global_dual_ptr,
    const element_idx_t *const SMESH_RESTRICT global_dual_idx,
    const block_idx_t *const SMESH_RESTRICT global_dual_block,
    const element_idx_t *const SMESH_RESTRICT block_base,
    element_idx_t **out_table, block_idx_t **out_neighbor_block) {
  SMESH_ASSERT(target_block < n_blocks);

  enum ElemType element_type =
      element_type_for_adjacency<idx_t, count_t, element_idx_t>(
          element_types[target_block]);
  if (is_semistructured_type(element_type)) {
    SMESH_ERROR(
        "create_multiblock_half_face_table_for_block: semistructured type "
        "not supported: %s\n",
        type_to_string(element_types[target_block]));
    return SMESH_FAILURE;
  }

  LocalSideTable lst_src;
  if (lst_src.fill(element_type) != SMESH_SUCCESS) {
    SMESH_ERROR("create_element_adj_table_multiblock: LocalSideTable has no layout for %s\n",
                type_to_string(element_type));
  }

  const int ns_src = elem_num_sides(element_type);
  const ptrdiff_t n_block_elements = n_elements[target_block];
  const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT elems_src =
      elems[target_block];

  element_idx_t *table = (element_idx_t *)SMESH_ALLOC(
      static_cast<size_t>(n_block_elements * ns_src) * sizeof(element_idx_t));
  block_idx_t *neighbor_block = (block_idx_t *)SMESH_ALLOC(
      static_cast<size_t>(n_block_elements * ns_src) * sizeof(block_idx_t));

  std::vector<LocalSideTable> lst_blocks(n_blocks);
  std::vector<int> ns_blocks(n_blocks);
  for (block_idx_t b = 0; b < n_blocks; ++b) {
    enum ElemType et =
        element_type_for_adjacency<idx_t, count_t, element_idx_t>(
            element_types[b]);
    if (lst_blocks[b].fill(et) != SMESH_SUCCESS) {
      SMESH_ERROR("create_element_adj_table_multiblock: LocalSideTable has no layout for %s\n",
                  type_to_string(et));
    }
    ns_blocks[b] = elem_num_sides(et);
  }

  const NeighborBuffers<int> buffers(n_block_elements, global_dual_ptr + block_base[target_block], 1);

#pragma omp parallel
  {
    idx_t *nodes1 = (idx_t *)SMESH_ALLOC(
        LocalSideTable::MAX_NUM_NODES_PER_SIDE * sizeof(idx_t));
    idx_t *nodes2 = (idx_t *)SMESH_ALLOC(
        LocalSideTable::MAX_NUM_NODES_PER_SIDE * sizeof(idx_t));
    int *assigned = buffers.local();

#pragma omp for
    for (ptrdiff_t e = 0; e < n_block_elements; ++e) {
      const element_idx_t g = block_base[target_block] + static_cast<element_idx_t>(e);
      const count_t begin = global_dual_ptr[g];
      const count_t end = global_dual_ptr[g + 1];
      const count_t range = end - begin;

      memset(assigned, 0, static_cast<size_t>(range) * sizeof(int));

      for (int s1 = 0; s1 < ns_src; ++s1) {
        table[static_cast<size_t>(e) * static_cast<size_t>(ns_src) +
              static_cast<size_t>(s1)] = invalid_idx<element_idx_t>();
        neighbor_block[static_cast<size_t>(e) * static_cast<size_t>(ns_src) +
                       static_cast<size_t>(s1)] = target_block;

        const int nn1 = lst_src.nnxs_side[s1];
        for (int j = 0; j < nn1; ++j) {
          nodes1[j] = elems_src[lst_src(s1, j)][e];
        }
        std::sort(nodes1, nodes1 + nn1);

        for (count_t k = 0; k < range; ++k) {
          if (assigned[k]) {
            continue;
          }

          const element_idx_t e_adj = global_dual_idx[begin + k];
          const block_idx_t b_adj = global_dual_block[begin + k];
          const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT elems_adj =
              elems[b_adj];
          const LocalSideTable &lst_adj = lst_blocks[b_adj];
          const int ns_adj = ns_blocks[b_adj];

          for (int s2 = 0; s2 < ns_adj; ++s2) {
            const int nn2 = lst_adj.nnxs_side[s2];
            if (nn2 != nn1) {
              continue;
            }
            for (int j = 0; j < nn2; ++j) {
              nodes2[j] = elems_adj[lst_adj(s2, j)][e_adj];
            }
            std::sort(nodes2, nodes2 + nn2);

            int diffs = 0;
            for (int j = 0; j < nn1; ++j) {
              diffs += nodes1[j] != nodes2[j];
            }

            if (!diffs) {
              table[static_cast<size_t>(e) * static_cast<size_t>(ns_src) +
                    static_cast<size_t>(s1)] = e_adj;
              neighbor_block[static_cast<size_t>(e) * static_cast<size_t>(ns_src) +
                             static_cast<size_t>(s1)] = b_adj;
              assigned[k] = 1;
              break;
            }
          }
        }
      }
    }

    SMESH_FREE(nodes1);
    SMESH_FREE(nodes2);
  }

  *out_table = table;
  *out_neighbor_block = neighbor_block;
  return SMESH_SUCCESS;
}

template <typename idx_t, typename count_t, typename element_idx_t>
int create_multiblock_edge_graph_from_n2e(
    const block_idx_t n_blocks, const enum ElemType element_types[],
    const ptrdiff_t n_elements[],
    const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT elems[],
    const ptrdiff_t n_nodes, const count_t *const SMESH_RESTRICT n2eptr,
    const element_idx_t *const SMESH_RESTRICT elindex,
    const block_idx_t *const SMESH_RESTRICT block_number, count_t **out_rowptr,
    idx_t **out_colidx) {
  SMESH_UNUSED(n_blocks);
  SMESH_UNUSED(n_elements);
  static constexpr int simplex_edges[6][2] = {{0, 1}, {1, 2}, {2, 0},
                                              {0, 3}, {1, 3}, {2, 3}};
  static constexpr int quad4_edges[4][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
  static constexpr int hex8_edges[12][2] = {
      {0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 5}, {5, 6},
      {6, 7}, {7, 4}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
  static constexpr int wedge6_edges[9][2] = {{0, 1}, {1, 2}, {2, 0},
                                             {3, 4}, {4, 5}, {5, 3},
                                             {0, 3}, {1, 4}, {2, 5}};
  static constexpr int pyramid5_edges[8][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0},
                                               {0, 4}, {1, 4}, {2, 4}, {3, 4}};
  // At most an edge twice, the element's nodes repeated.
  create_node_rows<idx_t, count_t>(
      n_nodes, n2eptr, 24,
      [=](const ptrdiff_t node, idx_t *const SMESH_RESTRICT out) {
        ptrdiff_t n = 0;
        for (count_t e = n2eptr[node]; e < n2eptr[node + 1]; ++e) {
          const block_idx_t b = block_number[e];
          const element_idx_t eidx = elindex[e];
          const int (*edges)[2] = nullptr;
          int n_edges = 0;
          switch (element_types[b]) {
          case TRI3:
          case TRISHELL3:
            edges = simplex_edges;
            n_edges = 3;
            break;
          case TET4:
            edges = simplex_edges;
            n_edges = 6;
            break;
          case QUAD4:
          case QUADSHELL4:
            edges = quad4_edges;
            n_edges = 4;
            break;
          case HEX8:
            edges = hex8_edges;
            n_edges = 12;
            break;
          case WEDGE6:
            edges = wedge6_edges;
            n_edges = 9;
            break;
          case PYRAMID5:
            edges = pyramid5_edges;
            n_edges = 8;
            break;
          default:
            SMESH_ERROR(
                "create_multiblock_edge_graph_from_n2e: unsupported element "
                "type %s\n",
                type_to_string(element_types[b]));
          }
          for (int k = 0; k < n_edges; ++k) {
            const idx_t n0 = elems[b][edges[k][0]][eidx];
            const idx_t n1 = elems[b][edges[k][1]][eidx];
            if (n0 == static_cast<idx_t>(node) &&
                static_cast<ptrdiff_t>(n1) > node) {
              out[n++] = n1;
            }
            if (n1 == static_cast<idx_t>(node) &&
                static_cast<ptrdiff_t>(n0) > node) {
              out[n++] = n0;
            }
          }
        }
        return n;
      },
      out_rowptr, out_colidx);
  return SMESH_SUCCESS;
}

} // namespace smesh

#endif // SMESH_MULTIBLOCK_GRAPH_IMPL_HPP
