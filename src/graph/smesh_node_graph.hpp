#ifndef SMESH_NODE_GRAPH_HPP
#define SMESH_NODE_GRAPH_HPP

#include "smesh_alloc.hpp"
#include "smesh_base.hpp"
#include "smesh_neighbor_buffers.hpp"
#include "smesh_sort.hpp"
#include "smesh_types.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace smesh {

inline int node_graph_max_threads() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}

inline int node_graph_num_threads() {
#ifdef _OPENMP
  return omp_get_num_threads();
#else
  return 1;
#endif
}

inline int node_graph_thread() {
#ifdef _OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}

/// The elements at each node, ordered by block, then by the node's number in
/// the element, then by element. With `out_block_number` an element is given by
/// its number in its block, without by its number over all blocks.
template <typename idx_t, typename count_t, typename element_idx_t,
          typename NodesPerElement>
void create_node_elements(
    const block_idx_t n_blocks, const NodesPerElement &nodes_per_element,
    const ptrdiff_t *const n_elements,
    const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT *const elements,
    const ptrdiff_t n_nodes, block_idx_t **out_block_number,
    count_t **out_n2eptr, element_idx_t **out_elindex) {
  count_t *const n2eptr = static_cast<count_t *>(
      SMESH_ALLOC(static_cast<size_t>(n_nodes + 1) * sizeof(count_t)));
  // Of node i: first the count, then where its next element goes, which ends up
  // as the end of its elements.
  count_t *const next = n2eptr + 1;
  n2eptr[0] = 0;

#pragma omp parallel for
  for (ptrdiff_t node = 0; node < n_nodes; ++node) {
    next[node] = 0;
  }

  for (block_idx_t b = 0; b < n_blocks; ++b) {
    const int nxe = nodes_per_element(b);
#pragma omp parallel for
    for (ptrdiff_t e = 0; e < n_elements[b]; ++e) {
      for (int v = 0; v < nxe; ++v) {
        const ptrdiff_t node = static_cast<ptrdiff_t>(elements[b][v][e]);
        SMESH_ASSERT(node >= 0 && node < n_nodes);
#pragma omp atomic update
        next[node]++;
      }
    }
  }

  count_t n_entries = 0;
  for (ptrdiff_t node = 0; node < n_nodes; ++node) {
    const count_t n = next[node];
    next[node] = n_entries;
    n_entries += n;
  }

  element_idx_t *const elindex = static_cast<element_idx_t *>(
      SMESH_ALLOC(static_cast<size_t>(n_entries) * sizeof(element_idx_t)));
  block_idx_t *const block_number =
      out_block_number || n_blocks > 1
          ? static_cast<block_idx_t *>(SMESH_ALLOC(
                static_cast<size_t>(n_entries) * sizeof(block_idx_t)))
          : nullptr;

  for (block_idx_t b = 0; b < n_blocks; ++b) {
    const int nxe = nodes_per_element(b);
#pragma omp parallel for
    for (ptrdiff_t e = 0; e < n_elements[b]; ++e) {
      for (int v = 0; v < nxe; ++v) {
        const ptrdiff_t node = static_cast<ptrdiff_t>(elements[b][v][e]);
        count_t k;
#pragma omp atomic capture
        k = next[node]++;
        elindex[k] = static_cast<element_idx_t>(e);
        if (block_number) {
          block_number[k] = b;
        }
      }
    }
  }

  ptrdiff_t *const block_begin = static_cast<ptrdiff_t *>(
      SMESH_ALLOC(static_cast<size_t>(n_blocks + 1) * sizeof(ptrdiff_t)));
  block_begin[0] = 0;
  for (block_idx_t b = 0; b < n_blocks; ++b) {
    block_begin[b + 1] =
        block_begin[b] + (out_block_number ? 0 : n_elements[b]);
  }

  // A node has the elements of a block together, in the order the threads came.
  constexpr int ELEMENT_BITS = 48;
  const NeighborBuffers<std::uint64_t> buffers(n_nodes, n2eptr, 1);
#pragma omp parallel
  {
    std::uint64_t *const keys = buffers.local();
#pragma omp for
    for (ptrdiff_t node = 0; node < n_nodes; ++node) {
      const ptrdiff_t end = static_cast<ptrdiff_t>(n2eptr[node + 1]);
      for (ptrdiff_t begin = static_cast<ptrdiff_t>(n2eptr[node]);
           begin < end;) {
        const block_idx_t b = block_number ? block_number[begin] : 0;
        ptrdiff_t n = 1;
        while (begin + n < end && (!block_number || block_number[begin + n] == b)) {
          ++n;
        }

        element_idx_t *const list = elindex + begin;
        std::sort(list, list + n);
        int v = 0;
        for (ptrdiff_t k = 0; k < n; ++k) {
          // An element with the node twice is there twice.
          v = k > 0 && list[k] == list[k - 1] ? v + 1 : 0;
          while (static_cast<ptrdiff_t>(elements[b][v][list[k]]) != node) {
            ++v;
          }
          keys[k] = (static_cast<std::uint64_t>(v) << ELEMENT_BITS) |
                    static_cast<std::uint64_t>(list[k]);
        }
        std::sort(keys, keys + n);
        for (ptrdiff_t k = 0; k < n; ++k) {
          list[k] = static_cast<element_idx_t>(
              block_begin[b] +
              static_cast<ptrdiff_t>(keys[k] &
                                     ((std::uint64_t(1) << ELEMENT_BITS) - 1)));
        }
        begin += n;
      }
    }
  }
  SMESH_FREE(block_begin);

  *out_n2eptr = n2eptr;
  *out_elindex = elindex;
  if (out_block_number) {
    *out_block_number = block_number;
  } else {
    SMESH_FREE(block_number);
  }
}

/// The rows, in ascending order, of a graph between nodes. `gather(node, out)`
/// writes the neighbors of a node to `out`, at most `per_element` for each of
/// its elements and repeated ones included, and returns how many it wrote.
template <typename idx_t, typename count_t, typename Gather>
void create_node_rows(const ptrdiff_t n_nodes,
                      const count_t *const SMESH_RESTRICT n2eptr,
                      const int per_element, const Gather &gather,
                      count_t **out_rowptr, idx_t **out_colidx) {
  count_t *const rowptr = static_cast<count_t *>(
      SMESH_ALLOC(static_cast<size_t>(n_nodes + 1) * sizeof(count_t)));
  idx_t *colidx = nullptr;
  rowptr[0] = 0;

  // Each thread writes its rows one after the other from where they would begin
  // with nothing repeated: only the pages of what it keeps are ever touched.
  const ptrdiff_t n_entries = static_cast<ptrdiff_t>(n2eptr[n_nodes]);
  idx_t *const rows = static_cast<idx_t *>(SMESH_ALLOC(
      static_cast<size_t>(n_entries) * per_element * sizeof(idx_t)));
  ptrdiff_t *const thread_begin = static_cast<ptrdiff_t *>(SMESH_ALLOC(
      static_cast<size_t>(node_graph_max_threads() + 1) * sizeof(ptrdiff_t)));

#pragma omp parallel
  {
    const int n_threads = node_graph_num_threads();
    const int thread = node_graph_thread();
    const auto first_node = [=](const int t) -> ptrdiff_t {
      if (t == n_threads) {
        return n_nodes;
      }
      return std::lower_bound(n2eptr, n2eptr + n_nodes,
                              static_cast<count_t>(n_entries * t / n_threads)) -
             n2eptr;
    };
    const ptrdiff_t begin = thread == 0 ? 0 : first_node(thread);
    const ptrdiff_t end = first_node(thread + 1);

    idx_t *const kept =
        rows + static_cast<ptrdiff_t>(n2eptr[begin]) * per_element;
    ptrdiff_t n = 0;
    for (ptrdiff_t node = begin; node < end; ++node) {
      n += static_cast<ptrdiff_t>(sort_and_unique(
          kept + n, static_cast<size_t>(gather(node, kept + n))));
      rowptr[node + 1] = static_cast<count_t>(n);
    }
    thread_begin[thread + 1] = n;

#pragma omp barrier
#pragma omp single
    {
      thread_begin[0] = 0;
      for (int t = 0; t < n_threads; ++t) {
        thread_begin[t + 1] += thread_begin[t];
      }
      colidx = static_cast<idx_t *>(SMESH_ALLOC(
          static_cast<size_t>(thread_begin[n_threads]) * sizeof(idx_t)));
    }

    for (ptrdiff_t node = begin; node < end; ++node) {
      rowptr[node + 1] += static_cast<count_t>(thread_begin[thread]);
    }
    if (n) {
      std::memcpy(colidx + thread_begin[thread], kept,
                  static_cast<size_t>(n) * sizeof(idx_t));
    }
  }

  SMESH_FREE(thread_begin);
  SMESH_FREE(rows);

  *out_rowptr = rowptr;
  *out_colidx = colidx;
}

} // namespace smesh

#endif // SMESH_NODE_GRAPH_HPP
