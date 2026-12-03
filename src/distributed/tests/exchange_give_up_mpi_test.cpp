// A gather given up never waits on its peers (ctest *_np1.._np4, each under a timeout).
//
// (b) Rank 0 posts a gather no peer matches, then destroys the exchange.
// (a) Rank 0 posts a gather no peer matches, and the exchange outlives MPI_Finalize.
// Their messages, 8 MiB, take MPI's rendezvous path, where a send completes only once matched.
// Neither may hang, here or in MPI_Finalize.

#include "smesh_communicator.hpp"
#include "smesh_context.hpp"
#include "smesh_exchange.hpp"
#include "smesh_test.hpp"

#include <mpi.h>

#include <cstdio>
#include <vector>

using namespace smesh;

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
        ghosts[(size_t)i]          = (idx_t)(offsets[(size_t)next] + i);
        owner[(size_t)(n_owned + i)] = next;
    }
    return Exchange::create(
            comm, Exchange::ExchangeScope::GhostsOnly, n_owned + ng, n_owned, owner.data(), offsets.data(), ghosts.data());
}

int main(int argc, char *argv[]) {
    const ptrdiff_t big = ptrdiff_t(1) << 20;  // 8 MiB of f64 per message.

    std::shared_ptr<Exchange> survivor;
    std::vector<f64>          survivor_values((size_t)(2 * big), 0);
    int                       err  = 0;
    int                       rank = 0;
    {
        auto context = initialize(argc, argv);
        auto comm    = context->communicator();
        rank         = comm->rank();

        // (b) Posted by rank 0 alone, then the exchange is destroyed.
        {
            auto             x = make_exchange(comm, big, big);
            std::vector<f64> v((size_t)(2 * big), 1);
            if (rank == 0) SMESH_TEST_ASSERT(x->gather_begin(v.data()) == SMESH_SUCCESS);
        }
        MPI_Barrier(comm->get());

        // (a) Posted by rank 0 alone, and still pending when the context finalizes MPI.
        survivor = make_exchange(comm, big, big);
        if (rank == 0) SMESH_TEST_ASSERT(survivor->gather_begin(survivor_values.data()) == SMESH_SUCCESS);
    }
    survivor.reset();  // MPI is finalized: frees what is left, calls no MPI.

    if (!err) printf("[%d] exchange_give_up_mpi_test: no gather given up waited\n", rank);
    return err ? SMESH_TEST_FAILURE : SMESH_TEST_SUCCESS;
}
