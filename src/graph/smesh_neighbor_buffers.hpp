#ifndef SMESH_NEIGHBOR_BUFFERS_HPP
#define SMESH_NEIGHBOR_BUFFERS_HPP

#include "smesh_alloc.hpp"
#include "smesh_base.hpp"

#include <cstddef>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace smesh {

/// For each thread a buffer that holds the neighbors of any node before the
/// repeated ones are removed: `per_element` for each of its elements. To be
/// created outside the parallel region.
template <typename idx_t> class NeighborBuffers final {
public:
  template <typename count_t>
  NeighborBuffers(const ptrdiff_t n_nodes, const count_t *const n2eptr,
                  const int per_element) {
    ptrdiff_t max_elements = 0;
#pragma omp parallel for reduction(max : max_elements)
    for (ptrdiff_t node = 0; node < n_nodes; ++node) {
      const ptrdiff_t n = n2eptr[node + 1] - n2eptr[node];
      max_elements = n > max_elements ? n : max_elements;
    }

    // Two cache lines of 64 bytes between the ends of two threads' buffers.
    size_ = max_elements * per_element;
    stride_ = size_ + 128 / static_cast<ptrdiff_t>(sizeof(idx_t));
    int n_threads = 1;
#ifdef _OPENMP
    n_threads = omp_get_max_threads();
#endif
    data_ = static_cast<idx_t *>(
        SMESH_ALLOC(static_cast<size_t>(stride_ * n_threads) * sizeof(idx_t)));
  }

  ~NeighborBuffers() { SMESH_FREE(data_); }
  NeighborBuffers(const NeighborBuffers &) = delete;
  NeighborBuffers &operator=(const NeighborBuffers &) = delete;

  idx_t *local() const {
#ifdef _OPENMP
    return data_ + omp_get_thread_num() * stride_;
#else
    return data_;
#endif
  }

  ptrdiff_t size() const { return size_; }

private:
  idx_t *data_{nullptr};
  ptrdiff_t size_{0};
  ptrdiff_t stride_{0};
};

} // namespace smesh

#endif // SMESH_NEIGHBOR_BUFFERS_HPP
