#ifndef SMESH_ALLOC_HPP
#define SMESH_ALLOC_HPP

#include "smesh_config.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdlib>

namespace smesh {
namespace internal_ {
// Prints the failed request and ends the job (MPI_Abort on more than one rank).
[[noreturn]] void alloc_failed(size_t nbytes, const char *file, int line);

// The allocators never return NULL. A request for 0 bytes gets a pointer of its own (malloc(0)
// may return NULL, which callers would take for a failure on a rank with nothing to hold), and a
// failure ends the job: a rank returning from between collectives would leave the others waiting.
inline void *checked_malloc(size_t nbytes, const char *file, int line) {
  void *ptr = std::malloc(nbytes ? nbytes : 1);
  if (!ptr) alloc_failed(nbytes, file, line);
  return ptr;
}
inline void *checked_calloc(size_t n, size_t size, const char *file, int line) {
  // No object exceeds PTRDIFF_MAX bytes: a larger request (a negative count cast to size_t, or an
  // overflowing product) fails here, which also bounds n for the compiler's size check.
  if (size && n > static_cast<size_t>(PTRDIFF_MAX) / size)
    alloc_failed(SIZE_MAX, file, line);
  void *ptr = (n && size) ? std::calloc(n, size) : std::calloc(1, 1);
  if (!ptr) alloc_failed(n * size, file, line);
  return ptr;
}
inline void *checked_realloc(void *ptr, size_t nbytes, const char *file, int line) {
  void *out = std::realloc(ptr, nbytes ? nbytes : 1);
  if (!out) alloc_failed(nbytes, file, line);
  return out;
}

void *track_malloc(size_t nbytes, const char *file, int line);
void track_free(void *ptr, const char *file, int line);
void *track_realloc(void *ptr, size_t nbytes, const char *file, int line);
void *track_calloc(size_t n, size_t size, const char *file, int line);
void track_external_alloc(void *ptr, size_t nbytes, const char *file, int line);
} // namespace internal_
} // namespace smesh

#ifndef SMESH_ENABLE_MEM_DIAGNOSTICS

#define SMESH_ALLOC(_nbytes)                                                   \
  smesh::internal_::checked_malloc(_nbytes, __FILE__, __LINE__)
#define SMESH_FREE(_ptr) free(_ptr)
#define SMESH_REALLOC(_ptr, _nbytes)                                           \
  smesh::internal_::checked_realloc(_ptr, _nbytes, __FILE__, __LINE__)
#define SMESH_CALLOC(_n, _size)                                                \
  smesh::internal_::checked_calloc(_n, _size, __FILE__, __LINE__)
#define SMESH_TRACK_EXTERNAL_ALLOC(_p, _size)

#else // SMESH_ENABLE_MEM_DIAGNOSTICS

#define SMESH_ALLOC(_nbytes)                                                   \
  smesh::internal_::track_malloc(_nbytes, __FILE__, __LINE__)
#define SMESH_FREE(_ptr) smesh::internal_::track_free(_ptr, __FILE__, __LINE__)
#define SMESH_REALLOC(_ptr, _nbytes)                                           \
  smesh::internal_::track_realloc(_ptr, _nbytes, __FILE__, __LINE__)
#define SMESH_CALLOC(_n, _size)                                                \
  smesh::internal_::track_calloc(_n, _size, __FILE__, __LINE__)
#define SMESH_TRACK_EXTERNAL_ALLOC(_p, _size)                                  \
  smesh::internal_::track_external_alloc(_p, _size, __FILE__, __LINE__)
#endif // SMESH_ENABLE_MEM_DIAGNOSTICS

#endif // SMESH_ALLOC_HPP
