// A gather still pending when its exchange is destroyed, or when MPI is finalized, is completed
// there: every rank posted its side in gather_begin, so each message has its match and the wait
// ends (ctest *_np1.._np4, each under a timeout: a hang is a failure). Its values are not
// unpacked, but a ghosts-only gather's arrive in its ghosts, in place, and are checked.
//
// Host: 8 MiB messages (MPI's rendezvous path, where a send completes only once matched).
//   (a) every rank begins a gather, then destroys the exchange without gather_wait;
//   (b) every rank begins a gather on an exchange that outlives the context: MPI_Finalize
//       completes it, and the exchange is destroyed after, calling no MPI.
// Device (a build with NCCL, more than one rank): the same on a cube's nodal exchange with device
// buffers, through NCCL to the ranks on this node, MPI to the others.
// The gather communicators made are counted (PMPI, where the interposition sees smesh's calls):
// none may be alive after MPI_Finalize.

#include "smesh_communicator.hpp"
#include "smesh_context.hpp"
#include "smesh_exchange.hpp"
#include "smesh_mesh.hpp"
#include "smesh_test.hpp"

#if defined(SMESH_ENABLE_NCCL)
#include "smesh_gpu_runtime.cuh"
#endif
#include <mpi.h>

#include <cstdio>
#include <set>
#include <vector>

using namespace smesh;

namespace {
std::set<MPI_Comm> live_comms;
int                made_comms = 0;
}  // namespace

extern "C" {
int MPI_Comm_dup(MPI_Comm comm, MPI_Comm *newcomm) {
    const int err = PMPI_Comm_dup(comm, newcomm);
    if (err == MPI_SUCCESS) {
        live_comms.insert(*newcomm);
        made_comms++;
    }
    return err;
}

int MPI_Comm_free(MPI_Comm *comm) {
    const MPI_Comm c   = *comm;
    const int      err = PMPI_Comm_free(comm);
    if (err == MPI_SUCCESS) live_comms.erase(c);
    return err;
}
}

// n_owned nodes per rank, and as ghosts the next rank's first n_ghosts (none on one rank): a
// gather sends n_ghosts values to the previous rank and receives as many from the next.
static std::shared_ptr<Exchange> make_exchange(const std::shared_ptr<Communicator> &comm,
                                               const ptrdiff_t                       n_owned,
                                               const ptrdiff_t                       n_ghosts) {
    const int              size = comm->size();
    const int              next = (comm->rank() + 1) % size;
    const ptrdiff_t        ng   = size > 1 ? n_ghosts : 0;
    std::vector<int>       owner((size_t)(n_owned + ng), comm->rank());
    std::vector<ptrdiff_t> offsets((size_t)size + 1);
    for (int r = 0; r <= size; r++) offsets[(size_t)r] = r * n_owned;
    std::vector<idx_t> ghosts((size_t)ng + 1);
    for (ptrdiff_t i = 0; i < ng; i++) {
        ghosts[(size_t)i]            = (idx_t)(offsets[(size_t)next] + i);
        owner[(size_t)(n_owned + i)] = next;
    }
    return Exchange::create(
            comm, Exchange::ExchangeScope::GhostsOnly, n_owned + ng, n_owned, owner.data(), offsets.data(), ghosts.data());
}

// Owned values rank * 1e7 + i; a ghost i must hold the next rank's.
static void fill(std::vector<f64> &v, const int rank, const ptrdiff_t n_owned) {
    for (ptrdiff_t i = 0; i < (ptrdiff_t)v.size(); i++) v[(size_t)i] = i < n_owned ? rank * 1e7 + (double)i : -1;
}

static long wrong_ghosts(const std::vector<f64> &v, const int rank, const int size, const ptrdiff_t n_owned) {
    long       wrong = 0;
    const int  next  = (rank + 1) % size;
    for (ptrdiff_t i = n_owned; i < (ptrdiff_t)v.size(); i++) wrong += v[(size_t)i] != next * 1e7 + (double)(i - n_owned);
    return wrong;
}

#if defined(SMESH_ENABLE_NCCL)
// A cube's nodal exchange on the device, its owned values each node's coordinates, gathered into
// its ghosts.
struct DeviceCase {
    std::shared_ptr<Mesh>     mesh;
    std::shared_ptr<Exchange> exchange;
    ptrdiff_t                 n_owned{0}, n_local{0};
    std::vector<f64>          expected;
    f64                      *d{nullptr};

    explicit DeviceCase(const std::shared_ptr<Communicator> &comm) {
        mesh     = Mesh::create_hex8_cube(comm, 24, 24, 24);
        exchange = Exchange::create_nodal(mesh, Exchange::ExchangeScope::GhostsOnly, EXECUTION_SPACE_DEVICE);
        auto dist = mesh->distributed();
        n_owned   = dist->n_nodes_owned();
        n_local   = n_owned + dist->n_nodes_ghosts();
        auto x    = mesh->points()->data();
        expected.resize((size_t)n_local);
        for (ptrdiff_t i = 0; i < n_local; i++) expected[(size_t)i] = x[0][i] + 10 * x[1][i] + 100 * x[2][i];
        std::vector<f64> v(expected);
        for (ptrdiff_t i = n_owned; i < n_local; i++) v[(size_t)i] = -1;
        cudaMalloc(&d, (size_t)n_local * sizeof(f64));
        cudaMemcpy(d, v.data(), (size_t)n_local * sizeof(f64), cudaMemcpyHostToDevice);
    }
    ~DeviceCase() { cudaFree(d); }

    long wrong() const {
        std::vector<f64> v((size_t)n_local);
        cudaMemcpy(v.data(), d, (size_t)n_local * sizeof(f64), cudaMemcpyDeviceToHost);
        long w = 0;
        for (ptrdiff_t i = 0; i < n_local; i++) w += v[(size_t)i] != expected[(size_t)i];
        return w;
    }
};
#endif

int main(int argc, char *argv[]) {
    const ptrdiff_t big = ptrdiff_t(1) << 20;  // 8 MiB of f64 per message.

    std::shared_ptr<Exchange> survivor;
    std::vector<f64>          survivor_values((size_t)(2 * big));
    long                      wrong = 0;
    int                       rank = 0, size = 1;
#if defined(SMESH_ENABLE_NCCL)
    std::unique_ptr<DeviceCase> device_survivor;
#endif
    {
        auto context = initialize(argc, argv);
        auto comm    = context->communicator();
        rank         = comm->rank();
        size         = comm->size();

        // (a) Destroyed with the gather pending: completed there.
        {
            std::vector<f64> v((size_t)(2 * big));
            fill(v, rank, big);
            {
                auto x = make_exchange(comm, big, big);
                SMESH_TEST_ASSERT(x->gather_begin(v.data()) == SMESH_SUCCESS);
            }
            if (size > 1) {
                const long w = wrong_ghosts(v, rank, size, big);
                if (w) fprintf(stderr, "[%d] (a) host: %ld ghosts wrong\n", rank, w);
                wrong += w;
            }
        }

#if defined(SMESH_ENABLE_NCCL)
        if (size > 1) {
            comm->enable_device();
            {
                DeviceCase c(comm);
                SMESH_TEST_ASSERT(c.exchange->gather_begin(c.d, 1, nullptr) == SMESH_SUCCESS);
                c.exchange.reset();
                const long w = c.wrong();
                if (w) fprintf(stderr, "[%d] (a) device: %ld values wrong\n", rank, w);
                wrong += w;
            }
            // (b) on the device: pending when the context releases NCCL and finalizes MPI.
            device_survivor = std::make_unique<DeviceCase>(comm);
            SMESH_TEST_ASSERT(device_survivor->exchange->gather_begin(device_survivor->d, 1, nullptr) == SMESH_SUCCESS);
            device_survivor->mesh.reset();  // Only the exchange outlives the context.
        }
#endif

        // (b) Pending when the context finalizes MPI: completed there.
        fill(survivor_values, rank, big);
        survivor = make_exchange(comm, big, big);
        SMESH_TEST_ASSERT(survivor->gather_begin(survivor_values.data()) == SMESH_SUCCESS);
    }  // The context finalizes MPI.

    if (size > 1) {
        const long w = wrong_ghosts(survivor_values, rank, size, big);
        if (w) fprintf(stderr, "[%d] (b) host: %ld ghosts wrong\n", rank, w);
        wrong += w;
    }
    // MPI is finalized: gather_wait reports that, and destroying the exchange calls no MPI.
    SMESH_TEST_ASSERT(survivor->gather_wait() != SMESH_SUCCESS);
    survivor.reset();
#if defined(SMESH_ENABLE_NCCL)
    if (device_survivor) {
        const long w = device_survivor->wrong();
        if (w) fprintf(stderr, "[%d] (b) device: %ld values wrong\n", rank, w);
        wrong += w;
        device_survivor.reset();
    }
    const char *const device = size > 1 ? ", device (NCCL) too" : "";
#else
    const char *const device = "";
#endif

    if (made_comms && !live_comms.empty()) {
        fprintf(stderr, "[%d] %zu of %d communicators alive after MPI_Finalize\n", rank, live_comms.size(), made_comms);
        wrong++;
    }
    if (!wrong) {
        printf("[%d] exchange_pending_gather_mpi_test: pending gathers completed at destroy and at "
               "MPI_Finalize, ghosts right%s; %d communicators made, %s\n",
               rank,
               device,
               made_comms,
               made_comms ? "none alive after MPI_Finalize" : "not seen (no interposition)");
    }
    return wrong ? SMESH_TEST_FAILURE : SMESH_TEST_SUCCESS;
}
