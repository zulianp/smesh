#include "smesh_device_communicator.hpp"

#include "smesh_communicator.hpp"

#if defined(SMESH_ENABLE_MPI) && defined(SMESH_ENABLE_NCCL)

#include "smesh_cuda_base.cuh"
#include "smesh_tracer.hpp"

#include <mpi.h>
#include <nccl.h>

#include <pthread.h>
#include <sched.h>

#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <thread>
#include <vector>

namespace smesh {

#define SMESH_NCCL_CHECK(call)                                                   \
  do {                                                                           \
    const ncclResult_t smesh_nccl_result_ = (call);                              \
    if (smesh_nccl_result_ != ncclSuccess) {                                     \
      SMESH_ERROR("%s: %s\n", #call, ncclGetErrorString(smesh_nccl_result_));   \
    }                                                                            \
  } while (0)

class DeviceCommunicator::Impl {
public:
  ncclComm_t comm{nullptr};
  // NCCL's set-up, on a thread of its own from Communicator::enable_device() to the first use (ready()):
  // the first in a process takes about 3 s on Alps, which the caller's set-up then hides. It ends
  // with the ranks connected for reductions (a first reduction, by every rank of the node).
  std::thread init;
  double init_seconds{0};
  // The first reduction's stream and buffer, released with the communicator, on the thread that
  // owns it: the set-up thread makes only NCCL's calls and waits for that stream, and a release
  // at the first use could fall inside the caller's graph capture (cudaFree is illegal there).
  cudaStream_t init_stream{nullptr};
  double *init_buffer{nullptr};
  bool init_pools{false};
  int rank{0};
  int size{1};
  bool whole{true};
  // The node rank of each rank of the communicator, -1 off the node.
  std::vector<int> node_rank;
};

DeviceCommunicator::DeviceCommunicator() : impl_(std::make_unique<Impl>()) {}

// The result is not checked: at exit CUDA may have been torn down already. Not during a graph
// capture (see the declaration): ncclCommDestroy, and cudaFree on a device without memory pools,
// are illegal there; cudaFreeAsync on the set-up's stream is not.
DeviceCommunicator::~DeviceCommunicator() {
  if (impl_->init.joinable()) impl_->init.join();
  if (impl_->init_buffer) {
    (void)(impl_->init_pools ? cudaFreeAsync(impl_->init_buffer, impl_->init_stream)
                             : cudaFree(impl_->init_buffer));
  }
  if (impl_->init_stream) (void)cudaStreamDestroy(impl_->init_stream);
  if (impl_->comm) (void)ncclCommDestroy(impl_->comm);
}

namespace {
// The communicator once its set-up has ended, connected for reductions. Traced: the wait
// (DeviceCommunicator::ready) and the set-up's own time (DeviceCommunicator::init).
ncclComm_t ready(DeviceCommunicator::Impl &impl) {
  if (impl.init.joinable()) {
    SMESH_TRACE_SCOPE("DeviceCommunicator::ready");
    impl.init.join();
#ifdef SMESH_ENABLE_TRACE
    Tracer::instance().record_event("DeviceCommunicator::init", impl.init_seconds);
#endif
  }
  return impl.comm;
}

// A failure on the set-up thread ends the job there: a rank that never uses the communicator
// never joins the thread, and its node peers would wait in NCCL's set-up for it forever. The one
// accepted exception to the thread level MPI was initialised with (SINGLE or FUNNELED, neither of
// which allows another thread to call MPI): MPI_Abort from this thread, and no other MPI call
// (abort_job would ask MPI_Comm_size first). Waiting to report it on the main thread is no
// option, since that thread may never look. It ends the job under Cray MPICH (Alps), MPICH
// (Aurora) and Open MPI 5.
// MPI_Initialized and MPI_Finalized may be called from any thread; with MPI not running (a
// context that does not own MPI, finalized first) there is no job to end but this process.
[[noreturn]] void set_up_failed(const char *what, const char *why) {
  fprintf(stderr, "DeviceCommunicator set-up: %s: %s\n", what, why);
  fflush(stderr);
  int initialized = 0, finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  if (initialized && !finalized) MPI_Abort(MPI_COMM_WORLD, SMESH_FAILURE);
  abort(); // MPI_Abort does not return; and the process ends if MPI is not running.
}

// Test hook, for device_communicator_failure_probe: SMESH_DEVICE_COMMUNICATOR_FAIL="<rank>:<stage>"
// makes that stage of the set-up fail on that rank of the communicator; stage is alloc (on the
// calling thread), init (ncclCommInitRank) or connect (the first reduction), both on the set-up
// thread. 0 when unset or another rank.
int forced_failure(const int comm_rank) {
  const char *const v = std::getenv("SMESH_DEVICE_COMMUNICATOR_FAIL");
  if (!v) return 0;
  int rank = -1;
  char stage[16] = {0};
  if (std::sscanf(v, "%d:%15s", &rank, stage) != 2 || rank != comm_rank) return 0;
  if (!std::strcmp(stage, "alloc")) return 1;
  if (!std::strcmp(stage, "init")) return 2;
  if (!std::strcmp(stage, "connect")) return 3;
  return 0;
}
} // namespace

int DeviceCommunicator::rank() const { return impl_->rank; }
int DeviceCommunicator::size() const { return impl_->size; }
bool DeviceCommunicator::whole() const { return impl_->whole; }

int DeviceCommunicator::node_rank(const int comm_rank) const {
  return impl_->node_rank[comm_rank];
}

namespace {
ncclDataType_t nccl_type(const enum PrimitiveType type) {
  switch (type) {
  case SMESH_FLOAT32:
    return ncclFloat32;
  case SMESH_FLOAT64:
    return ncclFloat64;
  default:
    SMESH_ERROR("DeviceCommunicator: reductions of f32 or f64\n");
    return ncclFloat64;
  }
}

size_t nccl_bytes(const enum PrimitiveType type) {
  return type == SMESH_FLOAT32 ? 4 : 8;
}

void require_whole(const bool whole) {
  if (!whole) {
    SMESH_ERROR("DeviceCommunicator: a reduction over ranks on more than one node\n");
  }
}

int peer_on_node(const std::vector<int> &node_rank, const int comm_rank) {
  const int peer = node_rank[comm_rank];
  if (peer < 0) {
    SMESH_ERROR("DeviceCommunicator: rank %d is on another node\n", comm_rank);
  }
  return peer;
}

// The CPUs next to `device` (its PCI device's local_cpulist), as NCCL places its own threads; false
// where the system does not say.
bool cpus_near(const int device, cpu_set_t *const cpus) {
  char bus[32];
  if (cudaDeviceGetPCIBusId(bus, (int)sizeof(bus), device) != cudaSuccess) return false;
  std::string id(bus);
  for (char &c : id) c = (char)std::tolower((unsigned char)c);
  FILE *const f = std::fopen(("/sys/bus/pci/devices/" + id + "/local_cpulist").c_str(), "r");
  if (!f) return false;
  CPU_ZERO(cpus);
  int first = 0, last = 0, n = 0;
  char sep = 0;
  while (std::fscanf(f, "%d", &first) == 1) {
    last = first;
    if (std::fscanf(f, "%c", &sep) == 1 && sep == '-') {
      if (std::fscanf(f, "%d", &last) != 1) break;
      if (std::fscanf(f, "%c", &sep) != 1) sep = 0;
    }
    for (int c = first; c <= last && c < CPU_SETSIZE; c++, n++) CPU_SET(c, cpus);
    if (sep != ',') break;
  }
  std::fclose(f);
  return n > 0;
}

std::map<MPI_Comm, std::shared_ptr<DeviceCommunicator>> &registry() {
  static std::map<MPI_Comm, std::shared_ptr<DeviceCommunicator>> communicators;
  return communicators;
}

// The registry is keyed by the MPI handle, which MPI reuses once the communicator is freed: an
// attribute on the communicator takes its entry out when it is freed, so a later communicator
// with the same handle does not find this one's NCCL communicator.
int registry_keyval = MPI_KEYVAL_INVALID;

int unregister_on_free(MPI_Comm comm, int, void *, void *) {
  registry().erase(comm);
  return MPI_SUCCESS;
}
} // namespace

void DeviceCommunicator::sum(void *const buffer, const int count,
                             const enum PrimitiveType type,
                             void *const stream) const {
  require_whole(impl_->whole);
  if (count <= 0) return;
  SMESH_NCCL_CHECK(ncclAllReduce(buffer, buffer, (size_t)count, nccl_type(type),
                                 ncclSum, ready(*impl_),
                                 static_cast<cudaStream_t>(stream)));
}

void DeviceCommunicator::sum_and_min_last(void *const buffer, const int count,
                                          const enum PrimitiveType type,
                                          void *const stream) const {
  require_whole(impl_->whole);
  if (count <= 0) return;
  char *const b = static_cast<char *>(buffer);
  const cudaStream_t s = static_cast<cudaStream_t>(stream);
  ncclComm_t comm = ready(*impl_);
  // Two reductions launched as one.
  SMESH_NCCL_CHECK(ncclGroupStart());
  if (count > 1) {
    SMESH_NCCL_CHECK(ncclAllReduce(b, b, (size_t)count - 1, nccl_type(type),
                                   ncclSum, comm, s));
  }
  char *const last = b + (size_t)(count - 1) * nccl_bytes(type);
  SMESH_NCCL_CHECK(ncclAllReduce(last, last, 1, nccl_type(type), ncclMin,
                                 comm, s));
  SMESH_NCCL_CHECK(ncclGroupEnd());
}

void DeviceCommunicator::group_begin() const {
  ready(*impl_); // outside the group
  SMESH_NCCL_CHECK(ncclGroupStart());
}
void DeviceCommunicator::group_end() const { SMESH_NCCL_CHECK(ncclGroupEnd()); }

void DeviceCommunicator::send(const void *const buffer, const std::size_t bytes,
                              const int comm_rank, void *const stream) const {
  SMESH_NCCL_CHECK(ncclSend(buffer, bytes, ncclChar,
                            peer_on_node(impl_->node_rank, comm_rank), ready(*impl_),
                            static_cast<cudaStream_t>(stream)));
}

void DeviceCommunicator::recv(void *const buffer, const std::size_t bytes,
                              const int comm_rank, void *const stream) const {
  SMESH_NCCL_CHECK(ncclRecv(buffer, bytes, ncclChar,
                            peer_on_node(impl_->node_rank, comm_rank), ready(*impl_),
                            static_cast<cudaStream_t>(stream)));
}

std::shared_ptr<DeviceCommunicator> Communicator::device() const {
  auto &communicators = registry();
  auto it = communicators.find(const_cast<Communicator *>(this)->get());
  return it == communicators.end() ? nullptr : it->second;
}

void Communicator::enable_device() const {
  MPI_Comm comm = const_cast<Communicator *>(this)->get();
  auto &communicators = registry();
  if (communicators.count(comm)) return;

  std::shared_ptr<DeviceCommunicator> ret(new DeviceCommunicator());
  auto &impl = *ret->impl_;
  int comm_rank = 0, comm_size = 1;
  MPI_Comm_rank(comm, &comm_rank);
  MPI_Comm_size(comm, &comm_size);
  MPI_Comm node;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, comm_rank, MPI_INFO_NULL, &node);
  MPI_Comm_rank(node, &impl.rank);
  MPI_Comm_size(node, &impl.size);
  impl.whole = impl.size == comm_size;

  // Every rank of the communicator, by its rank there, to its rank on this node.
  MPI_Group comm_group, node_group;
  MPI_Comm_group(comm, &comm_group);
  MPI_Comm_group(node, &node_group);
  std::vector<int> all(comm_size);
  for (int r = 0; r < comm_size; r++) all[r] = r;
  impl.node_rank.resize(comm_size);
  MPI_Group_translate_ranks(comm_group, comm_size, all.data(), node_group,
                            impl.node_rank.data());
  for (int &r : impl.node_rank) {
    if (r == MPI_UNDEFINED) r = -1;
  }
  MPI_Group_free(&comm_group);
  MPI_Group_free(&node_group);

  // The communicator spans one node, so NCCL's network plugin is never used; loading the
  // Slingshot one (aws-ofi-nccl) costs set-up time and crashed a probe at ncclCommDestroy.
  setenv("NCCL_NET_PLUGIN", "none", 0);
  // Without graph mixing NCCL records no external events in a stream capture, which a graph's
  // conditional body cannot hold (instantiation fails: "invalid argument"), so a captured loop of
  // CG steps can complete its sums by NCCL. Its condition holds here: a graph launch that calls
  // NCCL is waited for before any NCCL call outside it, and graphs are not launched in parallel.
  setenv("NCCL_GRAPH_MIXING_SUPPORT", "0", 0);
  ncclUniqueId id;
  if (impl.rank == 0) SMESH_NCCL_CHECK(ncclGetUniqueId(&id));
  MPI_Bcast(&id, (int)sizeof(id), MPI_BYTE, 0, node);
  MPI_Comm_free(&node);
  int device = 0;
  SMESH_CUDA_CHECK(cudaGetDevice(&device));
  const int fail = forced_failure(comm_rank);
  // NCCL connects the ranks at the first reduction (up to 0.5 s on Alps), made on the set-up
  // thread by every rank of the node, which all enter here: made at a rank's first use instead,
  // it would wait for ranks that never use the communicator (a gather with no peers on the node).
  // Its stream and buffer are queued here, where a failure ends the job by SMESH_ERROR; the
  // thread queues NCCL's reduction on that stream and waits for it alone. Stream-ordered
  // (cudaMallocAsync, and cudaFreeAsync with the communicator), nothing here or there synchronises
  // with the caller's work on its own streams. A device without stream-ordered memory pools takes
  // cudaMalloc, and cudaFree with the communicator. CUDA only: a HIP build has no NCCL
  // (cmake/SMESHDependencies.cmake), so this file is not built there.
  if (fail == 1) {
    SMESH_ERROR("DeviceCommunicator set-up: allocation: forced (SMESH_DEVICE_COMMUNICATOR_FAIL)\n");
  }
  cudaStream_t stream = nullptr;
  double *warm = nullptr;
  SMESH_CUDA_CHECK(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
  int pools = 0;
  SMESH_CUDA_CHECK(cudaDeviceGetAttribute(&pools, cudaDevAttrMemoryPoolsSupported, device));
  if (pools) {
    SMESH_CUDA_CHECK(cudaMallocAsync(&warm, sizeof(double), stream));
  } else {
    SMESH_CUDA_CHECK(cudaMalloc(&warm, sizeof(double)));
  }
  SMESH_CUDA_CHECK(cudaMemsetAsync(warm, 0, sizeof(double), stream));
  impl.init_stream = stream;
  impl.init_buffer = warm;
  impl.init_pools = pools != 0;
  DeviceCommunicator::Impl *const p = &impl;
  // The thread inherits this one's CPUs, under OpenMP's binding a single core, which the two
  // would share: the caller's set-up then took the 3 s longer (mesh input 1.0 -> 4.3 s, FF200 on 4
  // GPUs). It runs next to the GPU instead.
  cpu_set_t cpus;
  const bool near = cpus_near(device, &cpus);
  impl.init = std::thread([p, id, device, near, cpus, stream, warm, fail]() {
    const double start = time_seconds();
    if (near) pthread_setaffinity_np(pthread_self(), sizeof(cpus), &cpus);
    if (cudaSetDevice(device) != cudaSuccess) set_up_failed("cudaSetDevice", "failed");
    if (fail == 2) set_up_failed("ncclCommInitRank", "forced (SMESH_DEVICE_COMMUNICATOR_FAIL)");
    ncclResult_t r = ncclCommInitRank(&p->comm, p->size, id, p->rank);
    if (r != ncclSuccess) set_up_failed("ncclCommInitRank", ncclGetErrorString(r));
    if (fail == 3) set_up_failed("ncclAllReduce", "forced (SMESH_DEVICE_COMMUNICATOR_FAIL)");
    r = ncclAllReduce(warm, warm, 1, ncclFloat64, ncclSum, p->comm, stream);
    if (r != ncclSuccess) set_up_failed("ncclAllReduce", ncclGetErrorString(r));
    const cudaError_t c = cudaStreamSynchronize(stream);
    if (c != cudaSuccess) set_up_failed("the first reduction", cudaGetErrorString(c));
    p->init_seconds = time_seconds() - start;
  });

  if (registry_keyval == MPI_KEYVAL_INVALID) {
    MPI_Comm_create_keyval(MPI_COMM_NULL_COPY_FN, unregister_on_free, &registry_keyval, nullptr);
  }
  MPI_Comm_set_attr(comm, registry_keyval, nullptr);
  communicators[comm] = ret;
}

void release_device_communicators() {
  registry().clear();
  int initialized = 0, finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  if (registry_keyval != MPI_KEYVAL_INVALID && initialized && !finalized) {
    // The attributes still set call unregister_on_free when their communicators go: a no-op then.
    MPI_Comm_free_keyval(&registry_keyval);
  }
}

} // namespace smesh

#endif
