#include "smesh_exchange.hpp"
#include "smesh_buffer.hpp"
#include "smesh_communicator.hpp"
#include "smesh_mesh.hpp"
#include "smesh_tracer.hpp"
#include "smesh_types.hpp"

#include <algorithm>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#if defined(SMESH_ENABLE_MPI)
#include "smesh_alltoallv.impl.hpp"
#include "smesh_distributed_aura.hpp"
#include <mpi.h>
#if __has_include(<mpi-ext.h>)
#include <mpi-ext.h>
#endif
#endif

#if defined(SMESH_ENABLE_CUDA)
#include "smesh_device_buffer.hpp"
#include "smesh_exchange_kernels.hpp"
#if defined(SMESH_ENABLE_MPI)
#include "smesh_device_communicator.hpp"
#endif
#endif

#if defined(SMESH_ENABLE_MPI) && defined(SMESH_ENABLE_CUDA) && defined(__HIP_PLATFORM_SPIRV__)
#include <hip/hip_interop.h>
#include <hip/hip_runtime.h>
#endif

namespace smesh {

template <typename T>
static void ensure_exchange_buffer(SharedBuffer<char> &buffer,
                                   const ptrdiff_t entries,
                                   const ExecutionSpace es = EXECUTION_SPACE_HOST) {
  const size_t nbytes = (size_t)entries * sizeof(T);
  if (!buffer || buffer->size() < nbytes) {
#if defined(SMESH_ENABLE_CUDA)
    if (es == EXECUTION_SPACE_DEVICE) {
      buffer = create_device_buffer<char>(nbytes);
      return;
    }
#endif
    SMESH_UNUSED(es);
    buffer = create_host_buffer<char>(nbytes);
  }
}

#if defined(SMESH_ENABLE_MPI) && defined(SMESH_ENABLE_CUDA)
#if defined(__HIP_PLATFORM_SPIRV__) && defined(MPIX_GPU_SUPPORT_ZE)
// Whether chipStar runs on Level Zero. It runs on Level Zero or OpenCL: CHIP_BE, or by default
// the first that starts (OpenCL first in recent versions). Its interop API names the backend in
// the first of a stream's native handles, 6 on Level Zero: "level0" from chipStar 1.3, the CHIP_BE
// value in 1.2 (unset, "default": not known). chipStar 1.1 refuses the count query. The stream is
// made for the question: chipStar synchronises a stream whose handles were handed out more
// conservatively.
static bool chipstar_runs_on_level_zero() {
  hipStream_t stream = nullptr;
  if (hipStreamCreate(&stream) != hipSuccess) {
    SMESH_ERROR("hipStreamCreate failed: %s\n", hipGetErrorString(hipGetLastError()));
  }
  bool level_zero = false;
  int n = 0;
  if (hipGetBackendNativeHandles((uintptr_t)stream, nullptr, &n) != hipSuccess) {
    // The refusal is also the runtime's last error, which smesh's checks would report.
    (void)hipGetLastError();
  } else if (n == 6) {
    std::vector<uintptr_t> handles(n, 0);
    if (hipGetBackendNativeHandles((uintptr_t)stream, handles.data(), nullptr) != hipSuccess) {
      SMESH_ERROR("hipGetBackendNativeHandles failed: %s\n", hipGetErrorString(hipGetLastError()));
    }
    level_zero = handles[0] && std::string((const char *)handles[0]) == "level0";
  }
  if (hipStreamDestroy(stream) != hipSuccess) {
    SMESH_ERROR("hipStreamDestroy failed: %s\n", hipGetErrorString(hipGetLastError()));
  }
  return level_zero;
}
#endif

// Whether this MPI moves device memory, at run time.
static bool mpi_takes_device_memory() {
#if defined(CRAY_MPICH_VERSION)
  // Cray MPICH's MPIX queries answer 0 whether or not its GPU support is on (8.1.30 on Alps,
  // where device-to-device messages then arrive intact); the support is its environment's.
  const char *const enabled = std::getenv("MPICH_GPU_SUPPORT_ENABLED");
  return enabled && std::string(enabled) == "1";
#elif defined(__HIP_PLATFORM_SPIRV__)
  // chipStar (HIP on SPIR-V, Intel GPUs): MPICH's Level Zero support (Aurora) moves the memory
  // chipStar allocates on Level Zero, not on OpenCL. SMESH_MPI_GPU_SUPPORT=1 or 0 overrides the
  // answer, for an MPI the query misjudges.
  const char *const forced = std::getenv("SMESH_MPI_GPU_SUPPORT");
  if (forced && (std::string(forced) == "0" || std::string(forced) == "1")) {
    return std::string(forced) == "1";
  }
#if defined(MPIX_GPU_SUPPORT_ZE)
  int supported = 0;
  MPIX_GPU_query_support(MPIX_GPU_SUPPORT_ZE, &supported);
  return supported != 0 && chipstar_runs_on_level_zero();
#else
  return false;
#endif
#elif defined(MPIX_GPU_SUPPORT_CUDA)
  int supported = 0;
  MPIX_GPU_query_support(MPIX_GPU_SUPPORT_CUDA, &supported);
  return supported != 0;
#elif defined(MPIX_CUDA_AWARE_SUPPORT) && MPIX_CUDA_AWARE_SUPPORT
  return MPIX_Query_cuda_support() != 0;
#else
  return false;
#endif
}
#endif

#if defined(SMESH_ENABLE_MPI)
namespace {
// The exchanges alive (their Impl), listed so that one still alive when MPI is finalized (an
// exchange that outlives the context) gives up its gather inside MPI_Finalize (at_mpi_finalize),
// then frees its communicator, after which the exchange holds MPI_COMM_NULL. The list and its lock
// are trivially destructible, so an exchange destroyed by a static's destructor still finds them.
// The lock is held only to link and unlink, never across an MPI call.
std::atomic_flag gathers_lock = ATOMIC_FLAG_INIT;
Exchange::Impl *gathers_head = nullptr;

struct GathersLock {
  GathersLock() {
    while (gathers_lock.test_and_set(std::memory_order_acquire)) {
    }
  }
  ~GathersLock() { gathers_lock.clear(std::memory_order_release); }
};

void release_gathers();
void hold_gather(Exchange::Impl *impl);
void drop_gather(Exchange::Impl *impl);
bool give_up_gather(Exchange::Impl *impl, bool keep);
} // namespace
#endif

class Exchange::Impl {
public:
  ExchangeScope exchange_scope = ExchangeScope::GhostsOnly;
  std::shared_ptr<Communicator> comm;
  ptrdiff_t nnodes{0};
  ptrdiff_t n_owned_nodes{0};
  SharedBuffer<i64> send_count;
  SharedBuffer<i64> send_displs;
  SharedBuffer<i64> recv_count;
  SharedBuffer<i64> recv_displs;
  SharedBuffer<idx_t> sparse_idx;
  SharedBuffer<idx_t> import_idx;
  SharedBuffer<char> send_buffer;
  SharedBuffer<char> recv_buffer;
  // Where gathers' buffers live; on the device, sparse_idx and import_idx copied there.
  ExecutionSpace execution_space{EXECUTION_SPACE_HOST};
  SharedBuffer<idx_t> device_sparse_idx;
  SharedBuffer<idx_t> device_import_idx;

#if defined(SMESH_ENABLE_MPI)
  // A gather is point-to-point with the ranks that take part, nobody else: a collective over
  // the communicator would touch every rank on every gather. Its messages travel on a
  // duplicate of the communicator, where no other traffic can match them.
  struct Peer {
    int rank;
    i64 offset; // in nodes, into the packed sends or the received values
    i64 count;  // nodes
    bool on_node{false}; // a device exchange's peer on this node: through NCCL
  };
  std::vector<Peer> gather_sends;
  std::vector<Peer> gather_recvs;
  std::vector<MPI_Request> gather_requests;
  // The receives' requests come first in gather_requests, this many of them.
  size_t gather_recv_requests{0};
  MPI_Comm gather_comm{MPI_COMM_NULL};
  bool gather_pending{false};
  // NCCL's messages of a pending device gather were queued on its stream.
  bool gather_device_posted{false};
#if defined(SMESH_ENABLE_CUDA)
  // With the communicator's device communication enabled, a device exchange's messages to peers
  // on this node by NCCL, queued on the stream; to the others (any_remote) by GPU-aware MPI.
  std::shared_ptr<DeviceCommunicator> device_comm;
  bool any_remote{true};
#endif
  std::function<int()> gather_finish;
#endif

  Impl(const std::shared_ptr<Communicator> &comm) : comm(comm) {}

#if defined(SMESH_ENABLE_MPI)
  // In the list of exchanges alive (hold_gather) while it holds gather_comm.
  Impl *gathers_prev{nullptr};
  Impl *gathers_next{nullptr};
  bool gathers_listed{false};
#endif

  ~Impl() {
#if defined(SMESH_ENABLE_MPI)
    drop_gather(this);
    // Once MPI is finalized nothing is left to do or free (release_gathers did) and no MPI call may
    // be made.
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (finalized) return;
    // A gather still pending, or posted in part, is given up without waiting for its peers, which
    // may never post theirs (give_up_gather); unless that left nothing behind, the communicator is
    // kept with the buffers.
    if (give_up_gather(this, true) && gather_comm != MPI_COMM_NULL) {
      MPI_Comm_free(&gather_comm);
    }
#endif
  }
};

#if defined(SMESH_ENABLE_MPI)
namespace {
// What a destroyed exchange's gather, given up with messages still in MPI's (or NCCL's) hands,
// leaves behind, kept until MPI_Finalize releases it (release_kept): the buffers a send never
// matched or NCCL's queued messages still use, and the communicator, whose context a new one must
// not take over while a peer's message may still arrive on it (a cancelled receive's).
struct Kept {
  std::vector<SharedBuffer<char>> buffers;
  std::vector<MPI_Comm> comms;
};

std::atomic_flag kept_lock = ATOMIC_FLAG_INIT;

Kept &kept() {
  static Kept k;
  return k;
}

void release_kept() {
  Kept k;
  while (kept_lock.test_and_set(std::memory_order_acquire)) {
  }
  std::swap(k, kept());
  kept_lock.clear(std::memory_order_release);
  for (MPI_Comm &comm : k.comms) MPI_Comm_free(&comm);
}

void keep_until_finalize(Exchange::Impl *const impl, const bool buffers) {
  at_mpi_finalize(&release_kept);
  while (kept_lock.test_and_set(std::memory_order_acquire)) {
  }
  if (buffers && impl->send_buffer) kept().buffers.push_back(impl->send_buffer);
  if (buffers && impl->recv_buffer) kept().buffers.push_back(impl->recv_buffer);
  if (impl->gather_comm != MPI_COMM_NULL) kept().comms.push_back(impl->gather_comm);
  kept_lock.clear(std::memory_order_release);
  impl->gather_comm = MPI_COMM_NULL;
}

// Gives up the gather an exchange has pending or posted in part, without waiting for any peer, as
// one being destroyed or finalized must: a peer may never post its side. A request that has
// completed is done with. A receive that has not is cancelled, which completes locally (MPI_Wait
// returns whatever its peer does), so it writes nothing after this. A send that has not is
// released to MPI (MPI_Request_free). With `keep` (an exchange being destroyed), unless nothing
// was left behind, its communicator is kept until MPI_Finalize, and its buffers too if a send was
// left or NCCL's messages are queued. What was cancelled or left is reported on stderr. Returns
// whether nothing was left behind.
bool give_up_gather(Exchange::Impl *const impl, const bool keep) {
  int cancelled = 0, sends_left = 0;
  auto &requests = impl->gather_requests;
  for (size_t i = 0; i < requests.size(); i++) {
    if (requests[i] == MPI_REQUEST_NULL) continue;
    int done = 0;
    MPI_Test(&requests[i], &done, MPI_STATUS_IGNORE);
    if (done) continue;
    if (i < impl->gather_recv_requests) {
      MPI_Cancel(&requests[i]);
      MPI_Status status;
      MPI_Wait(&requests[i], &status);
      int was_cancelled = 0;
      MPI_Test_cancelled(&status, &was_cancelled);
      cancelled += was_cancelled;
    } else {
      MPI_Request_free(&requests[i]);
      sends_left++;
    }
  }
  requests.clear();
  impl->gather_recv_requests = 0;
  const bool device_posted = impl->gather_device_posted;
  impl->gather_device_posted = false;
  const bool clean = !cancelled && !sends_left && !device_posted;
  if (keep && !clean) keep_until_finalize(impl, sends_left || device_posted);
  if (!clean) {
    fprintf(stderr,
            "smesh::Exchange: a gather was given up before it was finished: %d receives "
            "cancelled, %d sends never completed%s\n",
            cancelled, sends_left,
            device_posted ? ", NCCL's messages left on the stream" : "");
  }
  return clean;
}

// In MPI_Finalize: gives up each listed exchange's gather (give_up_gather; the exchange keeps its
// buffers) and frees its communicator. The list is taken under the lock, which no MPI call holds.
// An exchange may not be destroyed meanwhile on another thread.
void release_gathers() {
  Exchange::Impl *head = nullptr;
  {
    GathersLock lock;
    head = gathers_head;
    gathers_head = nullptr;
    for (Exchange::Impl *impl = head; impl; impl = impl->gathers_next) impl->gathers_listed = false;
  }
  for (Exchange::Impl *impl = head; impl;) {
    Exchange::Impl *const next = impl->gathers_next;
    impl->gathers_prev = impl->gathers_next = nullptr;
    give_up_gather(impl, false);
    if (impl->gather_pending) {
      // Fails, without SMESH_ERROR: MPI_Abort may not be called once MPI is finalized.
      impl->gather_finish = []() -> int {
        fprintf(stderr, "Exchange::gather_wait: MPI was finalized while the gather was pending; "
                        "it was given up then\n");
        return SMESH_FAILURE;
      };
    }
    if (impl->gather_comm != MPI_COMM_NULL) MPI_Comm_free(&impl->gather_comm);
    impl = next;
  }
}

void hold_gather(Exchange::Impl *const impl) {
  at_mpi_finalize(&release_gathers);
  GathersLock lock;
  impl->gathers_next = gathers_head;
  if (gathers_head) gathers_head->gathers_prev = impl;
  gathers_head = impl;
  impl->gathers_listed = true;
}

void drop_gather(Exchange::Impl *const impl) {
  GathersLock lock;
  if (!impl->gathers_listed) return;
  if (impl->gathers_prev) impl->gathers_prev->gathers_next = impl->gathers_next;
  else gathers_head = impl->gathers_next;
  if (impl->gathers_next) impl->gathers_next->gathers_prev = impl->gathers_prev;
  impl->gathers_prev = impl->gathers_next = nullptr;
  impl->gathers_listed = false;
}
} // namespace
#endif

Exchange::Exchange(const std::shared_ptr<Communicator> &comm)
    : impl_(std::make_unique<Impl>(comm)) {}

Exchange::~Exchange() = default;

std::shared_ptr<Exchange>
Exchange::create_nodal(const std::shared_ptr<Mesh> &mesh,
                       const ExchangeScope exchange_scope,
                       const ExecutionSpace execution_space) {
#if defined(SMESH_ENABLE_MPI)
  auto dist = mesh->distributed();
  if (!dist) {
    // A mesh on one rank is not distributed (distributed() is null): it has nothing to exchange,
    // and callers create an exchange only for a distributed mesh (as smesh_restrict.cpp does).
    SMESH_ERROR("Exchange::create_nodal: the mesh is not distributed\n");
    return nullptr;
  }
  const bool with_aura = exchange_scope == ExchangeScope::GhostsAndAura;
  const ptrdiff_t n_local_nodes = dist->n_nodes_owned() +
                                  dist->n_nodes_ghosts() +
                                  (with_aura ? dist->n_nodes_aura() : 0);
  const idx_t *const import_idx =
      with_aura ? dist->ghosts_and_aura()->data() : dist->ghosts()->data();
  auto ret = create(mesh->comm(), exchange_scope, n_local_nodes,
                    dist->n_nodes_owned(), dist->node_owner()->data(),
                    dist->node_offsets()->data(), import_idx);

  // The neighbours' requests (sparse_idx: the nodes this rank sends) name its nodes by
  // the positions they were created at; a renumbering of the owned-not-shared prefix
  // (packing) moved those, which the aura reaches. Send from where each is now.
  auto renumbering = dist->owned_renumbering();
  if (ret && renumbering && ret->impl_->sparse_idx) {
    const ptrdiff_t n_moved = static_cast<ptrdiff_t>(renumbering->size());
    const idx_t *const ren = renumbering->data();
    idx_t *const sends = ret->impl_->sparse_idx->data();
    const ptrdiff_t n_sends = static_cast<ptrdiff_t>(ret->impl_->sparse_idx->size());
    for (ptrdiff_t i = 0; i < n_sends; i++) {
      if (sends[i] < n_moved) sends[i] = ren[sends[i]];
    }
  }

  if (ret && execution_space == EXECUTION_SPACE_DEVICE) {
#if defined(SMESH_ENABLE_CUDA)
    // Where the run enabled it, peers on this node through NCCL and the others through
    // GPU-aware MPI: NCCL is the faster within a node and not to be trusted between nodes
    // (smesh_device_communicator.hpp). A rank with no peer to reach through MPI (one rank, or
    // only NCCL's peers) hands MPI no device memory and needs no GPU-aware MPI.
    auto &impl = *ret->impl_;
    impl.device_comm = mesh->comm()->device();
    impl.any_remote = false;
    for (auto *peers : {&impl.gather_sends, &impl.gather_recvs}) {
      for (auto &peer : *peers) {
        peer.on_node = impl.device_comm && impl.device_comm->node_rank(peer.rank) >= 0;
        impl.any_remote = impl.any_remote || !peer.on_node;
      }
    }
    if (impl.any_remote && !mpi_takes_device_memory()) {
      SMESH_ERROR("Exchange::create_nodal: a device exchange with ranks on other nodes needs "
                  "GPU-aware MPI, which this MPI does not provide (with Cray MPICH: "
                  "MPICH_GPU_SUPPORT_ENABLED=1; with chipStar: CHIP_BE=level0 and MPICH's Level "
                  "Zero support, or SMESH_MPI_GPU_SUPPORT=1)\n");
    }
    ret->impl_->execution_space = EXECUTION_SPACE_DEVICE;
    ret->impl_->device_sparse_idx = to_device(ret->impl_->sparse_idx);
    if (ret->impl_->import_idx) {
      ret->impl_->device_import_idx = to_device(ret->impl_->import_idx);
    }
#else
    SMESH_ERROR("Exchange::create_nodal: a device exchange in a build without CUDA\n");
#endif
  }
  return ret;

#else
  SMESH_UNUSED(exchange_scope);
  SMESH_UNUSED(execution_space);
  return std::make_shared<Exchange>(mesh->comm());
#endif
}

#if defined(SMESH_ENABLE_MPI)
std::shared_ptr<Exchange> Exchange::create(
    const std::shared_ptr<Communicator> &comm,
    const ExchangeScope exchange_scope, const ptrdiff_t n_local_nodes,
    const ptrdiff_t n_owned_nodes, const int *const node_owner,
    const ptrdiff_t *const node_offsets, const idx_t *const ghosts) {
  int size = comm->size();
  auto ret = std::make_shared<Exchange>(comm);
  ret->impl_->exchange_scope = exchange_scope;
  ret->impl_->nnodes = n_local_nodes;
  ret->impl_->n_owned_nodes = n_owned_nodes;
  ret->impl_->send_count = create_host_buffer<i64>(size);
  ret->impl_->send_displs = create_host_buffer<i64>(size + 1);
  ret->impl_->recv_count = create_host_buffer<i64>(size);
  ret->impl_->recv_displs = create_host_buffer<i64>(size + 1);

  idx_t *sparse_idx = nullptr;
  idx_t *import_idx = nullptr;
  SMESH_ASSERT(n_local_nodes >= n_owned_nodes);
  if (exchange_scope == ExchangeScope::GhostsAndAura) {
    exchange_create(comm->get(), n_local_nodes, n_owned_nodes, node_owner,
                    node_offsets, ghosts, ret->impl_->send_count->data(),
                    ret->impl_->send_displs->data(),
                    ret->impl_->recv_count->data(),
                    ret->impl_->recv_displs->data(), &sparse_idx, &import_idx);
  } else {
    exchange_create_ghosts(
        comm->get(), n_local_nodes, n_owned_nodes, node_owner, node_offsets,
        ghosts, ret->impl_->send_count->data(), ret->impl_->send_displs->data(),
        ret->impl_->recv_count->data(), ret->impl_->recv_displs->data(),
        &sparse_idx);
  }

  auto send_displs = ret->impl_->send_displs->data();
  auto recv_displs = ret->impl_->recv_displs->data();
  const ptrdiff_t send_total = send_displs[size];

  ret->impl_->sparse_idx =
      manage_host_buffer<idx_t>((ptrdiff_t)recv_displs[size], sparse_idx);
  if (exchange_scope == ExchangeScope::GhostsAndAura) {
    ret->impl_->import_idx = manage_host_buffer<idx_t>(send_total, import_idx);
  }

  // A gather sends what the others asked for (recv_count, from sparse_idx) and receives
  // what this rank asked for (send_count, into ghosts and aura).
  const i64 *const send_count = ret->impl_->send_count->data();
  const i64 *const recv_count = ret->impl_->recv_count->data();
  for (int r = 0; r < size; r++) {
    if (recv_count[r] > 0) {
      ret->impl_->gather_sends.push_back({r, recv_displs[r], recv_count[r]});
    }
    if (send_count[r] > 0) {
      ret->impl_->gather_recvs.push_back({r, send_displs[r], send_count[r]});
    }
  }
  ret->impl_->gather_requests.reserve(ret->impl_->gather_sends.size() +
                                      ret->impl_->gather_recvs.size());
  SMESH_MPI_CATCH(MPI_Comm_dup(comm->get(), &ret->impl_->gather_comm));
  hold_gather(ret->impl_.get());

  return ret;
}
#endif

template <typename T> int Exchange::scatter_add(T *const inout) {
  return scatter_add(inout, 1);
}

template <typename T>
int Exchange::scatter_add(T *const inout, const ptrdiff_t block_size) {
#if defined(SMESH_ENABLE_MPI)
  SMESH_TRACE_SCOPE("Exchange::scatter_add");
  if (impl_->execution_space != EXECUTION_SPACE_HOST) {
    SMESH_ERROR("Exchange::scatter_add: host buffers only\n");
  }
  const int size = impl_->comm->size();
  const ptrdiff_t send_total = impl_->send_displs->data()[size];
  const ptrdiff_t recv_total = impl_->recv_displs->data()[size];
  if (impl_->exchange_scope == ExchangeScope::GhostsOnly) {
    ensure_exchange_buffer<T>(impl_->recv_buffer, recv_total * block_size);
    return exchange_scatter_add_ghosts(
        impl_->comm->get(), impl_->n_owned_nodes, impl_->send_count->data(),
        impl_->send_displs->data(), impl_->recv_count->data(),
        impl_->recv_displs->data(), impl_->sparse_idx->data(), inout,
        (T *)impl_->recv_buffer->data(), block_size);
  }
  ensure_exchange_buffer<T>(impl_->send_buffer, send_total * block_size);
  ensure_exchange_buffer<T>(impl_->recv_buffer, recv_total * block_size);
  return exchange_scatter_add(
      impl_->comm->get(), impl_->n_owned_nodes, impl_->send_count->data(),
      impl_->send_displs->data(), impl_->recv_count->data(),
      impl_->recv_displs->data(), impl_->sparse_idx->data(),
      impl_->import_idx->data(), inout, (T *)impl_->send_buffer->data(),
      (T *)impl_->recv_buffer->data(), block_size);
#else
  SMESH_UNUSED(inout);
  SMESH_UNUSED(block_size);
  return SMESH_SUCCESS;
#endif
}

template <typename T> int Exchange::gather(T *const inout) {
  return gather(inout, 1);
}

template <typename T>
int Exchange::gather(T *const inout, const ptrdiff_t block_size) {
  if (gather_begin(inout, block_size) != SMESH_SUCCESS) {
    return SMESH_FAILURE;
  }
  return gather_wait();
}

template <typename T>
int Exchange::gather_begin(T *const inout, const ptrdiff_t block_size, void *const stream) {
#if defined(SMESH_ENABLE_MPI)
  SMESH_TRACE_SCOPE("Exchange::gather_begin");
  if (impl_->gather_pending) {
    SMESH_ERROR("Exchange::gather_begin: gather already pending\n");
    return SMESH_FAILURE;
  }

  const int size = impl_->comm->size();
  const ptrdiff_t send_total = impl_->send_displs->data()[size];
  const ptrdiff_t recv_total = impl_->recv_displs->data()[size];
  const bool ghosts_only = impl_->exchange_scope == ExchangeScope::GhostsOnly;

  const ExecutionSpace es = impl_->execution_space;
  // Pack: recv_count/displs are used as send side for gather (see exchange_gather).
  ensure_exchange_buffer<T>(impl_->send_buffer, recv_total * block_size, es);
  // Received into the exchange's buffer, ghosts only too, and unpacked by gather_wait: the
  // caller's array is not written while the messages are in MPI's (or NCCL's) hands, so a gather
  // given up (an exchange destroyed or finalized with it pending) writes nothing there.
  ensure_exchange_buffer<T>(impl_->recv_buffer, send_total * block_size, es);

  T *const send_buf = (T *)impl_->send_buffer->data();
  T *const recv_buf = (T *)impl_->recv_buffer->data();

  const idx_t *const gather_idx = impl_->sparse_idx->data();
#if defined(SMESH_ENABLE_CUDA)
  if (es == EXECUTION_SPACE_DEVICE) {
    // Packed on the device, and finished before MPI reads the buffer; NCCL's messages follow
    // the packing on the stream.
    if (device::gather_by_index(recv_total, block_size, sizeof(T),
                                impl_->device_sparse_idx->data(), inout,
                                send_buf, stream) != SMESH_SUCCESS ||
        (impl_->any_remote && device::synchronize(stream) != SMESH_SUCCESS)) {
      return SMESH_FAILURE;
    }
  } else
#endif
  {
    // One thread: a gather packs a few ten thousand values, too few to repay a parallel region
    // (measured on Grace, 4 ranks x 72 threads and 8 x 36 pack faster serially).
    for (ptrdiff_t i = 0; i < recv_total; i++) {
      const ptrdiff_t src = (ptrdiff_t)gather_idx[i] * block_size;
      const ptrdiff_t dst = i * block_size;
      for (ptrdiff_t c = 0; c < block_size; ++c) {
        send_buf[dst + c] = inout[src + c];
      }
    }
  }

  T *const recv_ptr = recv_buf;

  // Counted in elements of T, in messages of at most INT_MAX of them.
  auto post = [&](const bool send, T *const buf, const i64 n, const int rank) -> int {
    const i64 chunk = std::numeric_limits<int>::max();
    for (i64 b = 0; b < n; b += chunk) {
      const int m = (int)std::min(chunk, n - b);
      MPI_Request request;
      if (send) {
        SMESH_MPI_CATCH(MPI_Isend(buf + b, m, mpi_type<T>(), rank, 0,
                                  impl_->gather_comm, &request));
      } else {
        SMESH_MPI_CATCH(MPI_Irecv(buf + b, m, mpi_type<T>(), rank, 0,
                                  impl_->gather_comm, &request));
      }
      impl_->gather_requests.push_back(request);
    }
    return SMESH_SUCCESS;
  };
#if defined(SMESH_ENABLE_CUDA)
  if (impl_->device_comm) {
    const auto &device = *impl_->device_comm;
    device.group_begin();
    for (const auto &peer : impl_->gather_recvs) {
      if (peer.on_node) {
        device.recv(recv_ptr + peer.offset * block_size,
                    (size_t)(peer.count * block_size) * sizeof(T), peer.rank, stream);
      }
    }
    for (const auto &peer : impl_->gather_sends) {
      if (peer.on_node) {
        device.send(send_buf + peer.offset * block_size,
                    (size_t)(peer.count * block_size) * sizeof(T), peer.rank, stream);
      }
    }
    device.group_end();
    impl_->gather_device_posted = true;
  }
#endif
  impl_->gather_requests.clear();
  for (const auto &peer : impl_->gather_recvs) {
    if (peer.on_node) continue;
    if (post(false, recv_ptr + peer.offset * block_size, peer.count * block_size,
             peer.rank) != SMESH_SUCCESS) {
      return SMESH_FAILURE;
    }
  }
  impl_->gather_recv_requests = impl_->gather_requests.size();
  for (const auto &peer : impl_->gather_sends) {
    if (peer.on_node) continue;
    if (post(true, send_buf + peer.offset * block_size, peer.count * block_size,
             peer.rank) != SMESH_SUCCESS) {
      return SMESH_FAILURE;
    }
  }

  impl_->gather_pending = true;
  const ptrdiff_t bs = block_size;
  const bool use_aura = !ghosts_only;
  impl_->gather_finish = [this, inout, bs, use_aura, recv_buf, send_total, stream]() -> int {
    SMESH_UNUSED(stream);  // the device unpack's
    // Blocks: a gather the caller finishes was posted in full, and its peers post theirs.
    SMESH_MPI_CATCH(MPI_Waitall((int)impl_->gather_requests.size(),
                                impl_->gather_requests.data(),
                                MPI_STATUSES_IGNORE));
    impl_->gather_requests.clear();
    impl_->gather_recv_requests = 0;
    impl_->gather_device_posted = false;
    if (!use_aura) {
      // The ghosts follow the owned nodes, in the order received.
      T *const ghosts = &inout[impl_->n_owned_nodes * bs];
#if defined(SMESH_ENABLE_CUDA)
      if (impl_->execution_space == EXECUTION_SPACE_DEVICE) {
        if (device::copy_bytes((size_t)(send_total * bs) * sizeof(T), recv_buf, ghosts, stream) !=
            SMESH_SUCCESS) {
          return SMESH_FAILURE;
        }
        impl_->gather_pending = false;
        impl_->gather_finish = nullptr;
        return SMESH_SUCCESS;
      }
#endif
      std::copy(recv_buf, recv_buf + send_total * bs, ghosts);
    } else {
      const int size_local = impl_->comm->size();
      const ptrdiff_t n_import = impl_->send_displs->data()[size_local];
#if defined(SMESH_ENABLE_CUDA)
      if (impl_->execution_space == EXECUTION_SPACE_DEVICE) {
        if (device::scatter_by_index(n_import, bs, sizeof(T),
                                     impl_->device_import_idx->data(), recv_buf,
                                     inout, stream) != SMESH_SUCCESS) {
          return SMESH_FAILURE;
        }
        impl_->gather_pending = false;
        impl_->gather_finish = nullptr;
        return SMESH_SUCCESS;
      }
#endif
      const idx_t *const import_idx = impl_->import_idx->data();
      for (ptrdiff_t i = 0; i < n_import; ++i) {
        const ptrdiff_t dst = (ptrdiff_t)import_idx[i] * bs;
        const ptrdiff_t src = i * bs;
        for (ptrdiff_t c = 0; c < bs; ++c) {
          inout[dst + c] = recv_buf[src + c];
        }
      }
    }
    impl_->gather_pending = false;
    impl_->gather_finish = nullptr;
    return SMESH_SUCCESS;
  };

  return SMESH_SUCCESS;
#else
  SMESH_UNUSED(inout);
  SMESH_UNUSED(block_size);
  SMESH_UNUSED(stream);
  return SMESH_SUCCESS;
#endif
}

int Exchange::gather_wait() {
#if defined(SMESH_ENABLE_MPI)
  SMESH_TRACE_SCOPE("Exchange::gather_wait");
  if (!impl_->gather_pending) {
    return SMESH_SUCCESS;
  }
  if (!impl_->gather_finish) {
    SMESH_ERROR("Exchange::gather_wait: missing finish callback\n");
    return SMESH_FAILURE;
  }
  return impl_->gather_finish();
#else
  return SMESH_SUCCESS;
#endif
}

template int Exchange::gather_begin<f16>(f16 *const inout,
                                         const ptrdiff_t block_size,
                                         void *const stream);
template int Exchange::gather_begin<f32>(f32 *const inout,
                                         const ptrdiff_t block_size,
                                         void *const stream);
template int Exchange::gather_begin<f64>(f64 *const inout,
                                         const ptrdiff_t block_size,
                                         void *const stream);
template int Exchange::gather_begin<i8>(i8 *const inout,
                                        const ptrdiff_t block_size,
                                        void *const stream);
template int Exchange::gather_begin<i16>(i16 *const inout,
                                         const ptrdiff_t block_size,
                                         void *const stream);
template int Exchange::gather_begin<i32>(i32 *const inout,
                                         const ptrdiff_t block_size,
                                         void *const stream);
template int Exchange::gather_begin<i64>(i64 *const inout,
                                         const ptrdiff_t block_size,
                                         void *const stream);
template int Exchange::gather_begin<u8>(u8 *const inout,
                                        const ptrdiff_t block_size,
                                        void *const stream);
template int Exchange::gather_begin<u16>(u16 *const inout,
                                         const ptrdiff_t block_size,
                                         void *const stream);
template int Exchange::gather_begin<u32>(u32 *const inout,
                                         const ptrdiff_t block_size,
                                         void *const stream);
template int Exchange::gather_begin<u64>(u64 *const inout,
                                         const ptrdiff_t block_size,
                                         void *const stream);
template int Exchange::gather_begin<char>(char *const inout,
                                          const ptrdiff_t block_size,
                                          void *const stream);
#if defined(__clang__)
template int Exchange::gather_begin<long>(long *const inout,
                                          const ptrdiff_t block_size,
                                          void *const stream);
#endif

template int Exchange::gather<f16>(f16 *const inout);
template int Exchange::gather<f16>(f16 *const inout,
                                   const ptrdiff_t block_size);
template int Exchange::gather<f32>(f32 *const inout);
template int Exchange::gather<f32>(f32 *const inout,
                                   const ptrdiff_t block_size);
template int Exchange::gather<f64>(f64 *const inout);
template int Exchange::gather<f64>(f64 *const inout,
                                   const ptrdiff_t block_size);
template int Exchange::gather<i8>(i8 *const inout);
template int Exchange::gather<i8>(i8 *const inout, const ptrdiff_t block_size);
template int Exchange::gather<i16>(i16 *const inout);
template int Exchange::gather<i16>(i16 *const inout,
                                   const ptrdiff_t block_size);
template int Exchange::gather<i32>(i32 *const inout);
template int Exchange::gather<i32>(i32 *const inout,
                                   const ptrdiff_t block_size);
template int Exchange::gather<i64>(i64 *const inout);
template int Exchange::gather<i64>(i64 *const inout,
                                   const ptrdiff_t block_size);
template int Exchange::gather<u8>(u8 *const inout);
template int Exchange::gather<u8>(u8 *const inout, const ptrdiff_t block_size);
template int Exchange::gather<u16>(u16 *const inout);
template int Exchange::gather<u16>(u16 *const inout,
                                   const ptrdiff_t block_size);
template int Exchange::gather<u32>(u32 *const inout);
template int Exchange::gather<u32>(u32 *const inout,
                                   const ptrdiff_t block_size);
template int Exchange::gather<u64>(u64 *const inout);
template int Exchange::gather<u64>(u64 *const inout,
                                   const ptrdiff_t block_size);
template int Exchange::gather<char>(char *const inout);
template int Exchange::gather<char>(char *const inout,
                                    const ptrdiff_t block_size);

#if defined(__clang__)
template int Exchange::gather<long>(long *const inout);
template int Exchange::gather<long>(long *const inout,
                                    const ptrdiff_t block_size);
#endif

template int Exchange::scatter_add<f16>(f16 *const inout);
template int Exchange::scatter_add<f16>(f16 *const inout,
                                        const ptrdiff_t block_size);
template int Exchange::scatter_add<f32>(f32 *const inout);
template int Exchange::scatter_add<f32>(f32 *const inout,
                                        const ptrdiff_t block_size);
template int Exchange::scatter_add<f64>(f64 *const inout);
template int Exchange::scatter_add<f64>(f64 *const inout,
                                        const ptrdiff_t block_size);
template int Exchange::scatter_add<i8>(i8 *const inout);
template int Exchange::scatter_add<i8>(i8 *const inout,
                                       const ptrdiff_t block_size);
template int Exchange::scatter_add<i16>(i16 *const inout);
template int Exchange::scatter_add<i16>(i16 *const inout,
                                        const ptrdiff_t block_size);
template int Exchange::scatter_add<i32>(i32 *const inout);
template int Exchange::scatter_add<i32>(i32 *const inout,
                                        const ptrdiff_t block_size);
template int Exchange::scatter_add<i64>(i64 *const inout);
template int Exchange::scatter_add<i64>(i64 *const inout,
                                        const ptrdiff_t block_size);
template int Exchange::scatter_add<u8>(u8 *const inout);
template int Exchange::scatter_add<u8>(u8 *const inout,
                                       const ptrdiff_t block_size);
template int Exchange::scatter_add<u16>(u16 *const inout);
template int Exchange::scatter_add<u16>(u16 *const inout,
                                        const ptrdiff_t block_size);
template int Exchange::scatter_add<u32>(u32 *const inout);
template int Exchange::scatter_add<u32>(u32 *const inout,
                                        const ptrdiff_t block_size);
template int Exchange::scatter_add<u64>(u64 *const inout);
template int Exchange::scatter_add<u64>(u64 *const inout,
                                        const ptrdiff_t block_size);
template int Exchange::scatter_add<char>(char *const inout);
template int Exchange::scatter_add<char>(char *const inout,
                                         const ptrdiff_t block_size);

#if defined(__clang__)
template int Exchange::scatter_add<long>(long *const inout);
template int Exchange::scatter_add<long>(long *const inout,
                                         const ptrdiff_t block_size);
#endif

} // namespace smesh
