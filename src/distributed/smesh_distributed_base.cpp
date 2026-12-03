#include "smesh_distributed_base.hpp"

#include <algorithm>
#include <mutex>
#include <vector>

namespace smesh {

MPI_Datatype SMESH_MPI_F16 = MPI_DATATYPE_NULL;

int register_mpi_datatypes() {
  // f16 is treated as an opaque 16-bit payload for MPI transfers.
  MPI_Type_contiguous(static_cast<int>(sizeof(f16)), MPI_BYTE, &SMESH_MPI_F16);
  MPI_Type_commit(&SMESH_MPI_F16);
  return SMESH_SUCCESS;
}

int unregister_mpi_datatypes() {
  MPI_Type_free(&SMESH_MPI_F16);
  return SMESH_SUCCESS;
}

namespace {
std::mutex &finalize_mutex() {
  static std::mutex m;
  return m;
}

std::vector<void (*)()> &finalize_releases() {
  static std::vector<void (*)()> releases;
  return releases;
}

// Set while an attribute of MPI_COMM_SELF waits for MPI_Finalize to run the releases.
bool finalize_armed = false;

// The attribute's delete callback, which MPI_Finalize runs before it tears MPI down. A release may
// register another (a handle first made there), so they run outside the lock, until none is new.
int release_at_mpi_finalize(MPI_Comm, int, void *, void *) {
  for (;;) {
    std::vector<void (*)()> releases;
    {
      std::lock_guard<std::mutex> lock(finalize_mutex());
      releases.swap(finalize_releases());
      if (releases.empty()) {
        finalize_armed = false;
        break;
      }
    }
    for (auto it = releases.rbegin(); it != releases.rend(); ++it) (*it)();
  }
  return MPI_SUCCESS;
}
} // namespace

void at_mpi_finalize(void (*release)()) {
  int initialized = 0, finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  if (!initialized || finalized) {
    SMESH_ERROR("at_mpi_finalize: MPI is not initialized, or already finalized: nothing would "
                "free the handles\n");
  }
  std::lock_guard<std::mutex> lock(finalize_mutex());
  auto &releases = finalize_releases();
  if (std::find(releases.begin(), releases.end(), release) != releases.end()) return;
  releases.push_back(release);
  if (finalize_armed) return;
  // The key is freed at once: MPI keeps it until the attribute that uses it is deleted, in
  // MPI_Finalize, so neither outlives MPI.
  int keyval = MPI_KEYVAL_INVALID;
  SMESH_MPI_CATCH(MPI_Comm_create_keyval(MPI_COMM_NULL_COPY_FN, &release_at_mpi_finalize, &keyval,
                                         nullptr));
  SMESH_MPI_CATCH(MPI_Comm_set_attr(MPI_COMM_SELF, keyval, nullptr));
  SMESH_MPI_CATCH(MPI_Comm_free_keyval(&keyval));
  finalize_armed = true;
}
} // namespace smesh
