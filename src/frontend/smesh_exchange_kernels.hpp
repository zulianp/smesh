#ifndef SMESH_EXCHANGE_KERNELS_HPP
#define SMESH_EXCHANGE_KERNELS_HPP

#include "smesh_types.hpp"

#include <cstddef>

namespace smesh {
namespace device {

/// out[i * block_size + c] = in[idx[i] * block_size + c] for i < n, all on the device: a gather's
/// pack, queued on `stream` (a cudaStream_t; null: the legacy default stream). Elements are copied
/// as `element_size` bytes (1, 2, 4 or 8).
int gather_by_index(const ptrdiff_t n, const ptrdiff_t block_size,
                    const size_t element_size, const idx_t *const idx,
                    const void *const in, void *const out, void *const stream);

/// out[idx[i] * block_size + c] = in[i * block_size + c]: a gather's unpack, queued on `stream`.
int scatter_by_index(const ptrdiff_t n, const ptrdiff_t block_size,
                     const size_t element_size, const idx_t *const idx,
                     const void *const in, void *const out, void *const stream);

/// Copies `nbytes` from `in` to `out`, both on the device, queued on `stream`: a ghosts-only
/// gather's unpack, from the exchange's receive buffer into the caller's ghosts.
int copy_bytes(const size_t nbytes, const void *const in, void *const out, void *const stream);

/// Waits for the work queued on `stream`, as before handing its memory to MPI.
int synchronize(void *const stream);

} // namespace device
} // namespace smesh

#endif // SMESH_EXCHANGE_KERNELS_HPP
