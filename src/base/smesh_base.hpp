#ifndef SMESH_BASE_HPP
#define SMESH_BASE_HPP

#include "smesh_config.hpp"

#include <assert.h>
#include <cassert>
#include <chrono>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#if defined(__GNUC__) && !defined(__EMSCRIPTEN__)
#include <execinfo.h>
#include <sys/time.h>
#endif
#if defined(__HIPCC__)
#include "smesh_gpu_runtime.cuh"
#elif defined(__CUDACC__)
#include <cuda_runtime.h>
#endif

#define SMESH_SUCCESS 0
#define SMESH_FAILURE 1

#ifdef SMESH_ENABLE_MPI
#include <mpi.h>
#endif

namespace smesh {
// Ends the job. With MPI running on more than one rank, MPI_Abort comes first: an assert or a
// signal on one rank alone would leave the others waiting for it in their next collective. A
// serial run (or one without MPI, or before MPI_Init or after MPI_Finalize) stops at the assert in
// a debug build, for the debugger, and aborts.
[[noreturn]] inline void abort_job() {
#ifdef SMESH_ENABLE_MPI
  int initialized = 0, finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  const bool mpi_running = initialized && !finalized;
  if (mpi_running) {
    int size = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    if (size > 1) {
      MPI_Abort(MPI_COMM_WORLD, SMESH_FAILURE);
    }
  }
#endif
  assert(0);
#ifdef SMESH_ENABLE_MPI
  if (mpi_running) {
    MPI_Abort(MPI_COMM_WORLD, SMESH_FAILURE);
  }
#endif
  abort();
}
} // namespace smesh

#define SMESH_ABORT() smesh::abort_job()

#ifndef __PRETTY_FUNCTION__
#if defined(__func__)
#define __PRETTY_FUNCTION__ __func__
#else
#define __PRETTY_FUNCTION__ __FUNCTION__
#endif
#endif

#define SMESH_READ_ENV(name, conversion)                                       \
  do {                                                                         \
    char *var = getenv(#name);                                                 \
    if (var) {                                                                 \
      name = conversion(var);                                                  \
    }                                                                          \
  } while (0)

#define SMESH_REQUIRE_ENV(name, conversion)                                    \
  do {                                                                         \
    char *var = getenv(#name);                                                 \
    if (var) {                                                                 \
      name = conversion(var);                                                  \
    } else {                                                                   \
      fprintf(stderr, "[Error] %s is required (%s:%d)", #name, __FILE__,       \
              __LINE__);                                                       \
      SMESH_ABORT();                                                           \
    }                                                                          \
  } while (0)

#define SMESH_ERROR(...)                                                       \
  do {                                                                         \
    fprintf(stderr, __VA_ARGS__);                                              \
    fprintf(stderr, "Aborting at %s:%d\n", __FILE__, __LINE__);                \
    fflush(stderr);                                                            \
    SMESH_ABORT();                                                             \
  } while (0)

#define SMESH_CATCH(err)                                                       \
  do {                                                                         \
    int err__ = err;                                                           \
    if (err__ != SMESH_SUCCESS) {                                              \
      SMESH_ERROR("SMESH error: %s:%d", __FILE__, __LINE__);                   \
    }                                                                          \
  } while (0)

#define SMESH_IMPLEMENT_ME() SMESH_ERROR("Implement me!\n")

// #ifdef NDEBUG
#define SMESH_INLINE inline
#define SMESH_FORCE_INLINE inline __attribute__((always_inline))
// #else
// #define SMESH_INLINE       // No inline in debug mode
// #define SMESH_FORCE_INLINE // No force inline in debug mode
// #endif

#define SMESH_UNUSED(var) (void)var
#ifndef _WIN32
#define SMESH_RESTRICT __restrict__
#else
#define SMESH_RESTRICT __restrict
#endif

#if defined(__CUDACC__)
#define SMESH_DEVICE __device__
#define SMESH_HOST __host__
#elif defined(__HIPCC__)
#define SMESH_DEVICE __device__
#define SMESH_HOST __host__
#else
#define SMESH_DEVICE /* ignore */
#define SMESH_HOST   /* ignore */
#endif

#ifndef NDEBUG
#define SMESH_ASSERT(cond) assert(cond)
#else
#define SMESH_ASSERT(cond)
#endif

#define SMESH_HOST_DEVICE SMESH_HOST SMESH_DEVICE

namespace smesh {
inline SMESH_HOST_DEVICE int32_t div_round_up(int32_t a, int32_t b) {
  return (a + b - 1) / b;
}

inline SMESH_HOST_DEVICE uint32_t div_round_up(uint32_t a, uint32_t b) {
  return (a + b - 1) / b;
}

inline SMESH_HOST_DEVICE int64_t div_round_up(int64_t a, int64_t b) {
  return (a + b - 1) / b;
}

inline SMESH_HOST_DEVICE uint64_t div_round_up(uint64_t a, uint64_t b) {
  return (a + b - 1) / b;
}

inline double time_milliseconds() {
  auto now = std::chrono::high_resolution_clock::now();
  auto duration = now.time_since_epoch();
  return std::chrono::duration<double, std::milli>(duration).count();
}

inline double time_seconds() { return time_milliseconds() / 1000.0; }

#if defined(__CUDACC__) || defined(__HIPCC__)
#define SMESH_CUDA_CHECK(call)                                                 \
  {                                                                            \
    cudaError_t rc = call;                                                     \
    if (rc != cudaSuccess) {                                                   \
      fprintf(stderr, "CUDA call (%s) failed with code %d (line %d): %s\n",    \
              #call, rc, __LINE__, cudaGetErrorString(rc));                    \
      SMESH_ERROR("fatal cuda error");                                         \
    }                                                                          \
  }
#endif

#define SMESH_DEFAULT_STREAM 0

} // namespace smesh

#endif // SMESH_BASE_HPP
