#ifndef SMESH_CONTEXT_HPP
#define SMESH_CONTEXT_HPP

#include "smesh_base.hpp"

#include <memory>

#ifdef SMESH_ENABLE_MPI
#include <mpi.h>
#endif

namespace smesh {
class Communicator;

class Context {
public:
  Context(int argc, char *argv[]);
  ~Context();
  std::shared_ptr<Communicator> communicator();

  class Impl;
  std::unique_ptr<Impl> impl_;

#ifdef SMESH_ENABLE_MPI
  Context(int argc, char *argv[], MPI_Comm comm);
#endif
};

std::shared_ptr<Context> initialize(int argc, char *argv[]);
std::shared_ptr<Context> initialize_serial(int argc, char *argv[]);

#if defined(__HIP_PLATFORM_SPIRV__)
// chipStar (HIP on SPIR-V, Intel GPUs) faults when device memory is freed after main returns: exit
// destroys the thread_local state of the main thread, chipStar's among it, before any static's
// destructor or atexit handler runs. A static that keeps device memory for the process (a cache)
// registers its release here, once, and does not free in its destructor. The destructor of the
// last context alive (made by either initialize, the wrapper of a communicator too) runs the
// releases while the runtime is whole, newest first, with any registered while they run. A cache
// that allocates after that fails if it checks first (require_context_teardown); one that does not
// is not released: its memory goes with the process. That context must therefore be destroyed
// before main returns: one held by a static, or otherwise destroyed at exit, would run the releases,
// and free, there.
void at_context_teardown(void (*release)());

// Fails (SMESH_ERROR) unless a context is alive (made by either initialize) and none is tearing
// down the caches: called by a cache before it allocates device memory, so that what it allocates
// is released by the last context's destructor and never goes with the process. Without a context
// (none created, or the last one destroyed or running its releases) nothing could free the
// memory, since chipStar cannot after main returns. `cache` names the cache in the message.
void require_context_teardown(const char *cache);
#endif

#ifdef SMESH_ENABLE_MPI
std::shared_ptr<Context> initialize(int argc, char *argv[], MPI_Comm comm);
#endif
} // namespace smesh

#endif // SMESH_CONTEXT_HPP
