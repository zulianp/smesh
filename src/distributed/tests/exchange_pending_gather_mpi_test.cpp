// A gather left pending is a usage error that aborts, and never hangs (a death test: ctest
// exchange_pending_gather_mpi_test_<case>_np1.._np4 run it through cmake/smesh_expect_abort.cmake,
// which requires a nonzero exit, the message, and termination within a timeout).
//
// destroy:  rank 0 posts a gather no peer matches, then destroys the exchange.
// finalize: rank 0 posts a gather no peer matches, and the exchange is alive at MPI_Finalize.
// Their messages, 8 MiB, take MPI's rendezvous path, where a send completes only once matched.

#include "smesh_communicator.hpp"
#include "smesh_context.hpp"
#include "smesh_exchange.hpp"
#include "smesh_test.hpp"

#include <mpi.h>

#include <cstdio>
#include <string>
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
    std::string which;
    for (int i = 1; i < argc; i++) {
        if (std::string(argv[i]) == "destroy" || std::string(argv[i]) == "finalize") which = argv[i];
    }
    if (which != "destroy" && which != "finalize") {
        fprintf(stderr, "usage: %s destroy|finalize\n", argv[0]);
        return SMESH_TEST_FAILURE;
    }
    const ptrdiff_t big = ptrdiff_t(1) << 20;  // 8 MiB of f64 per message.

    std::shared_ptr<Exchange> survivor;
    std::vector<f64>          values((size_t)(2 * big), 1);
    int                       rank = 0;
    {
        auto context = initialize(argc, argv);
        auto comm    = context->communicator();
        rank         = comm->rank();

        if (which == "destroy") {
            {
                auto x = make_exchange(comm, big, big);
                if (rank == 0) SMESH_TEST_ASSERT(x->gather_begin(values.data()) == SMESH_SUCCESS);
            }  // Rank 0 aborts here.
            MPI_Barrier(comm->get());
        } else {
            survivor = make_exchange(comm, big, big);
            if (rank == 0) SMESH_TEST_ASSERT(survivor->gather_begin(values.data()) == SMESH_SUCCESS);
        }
    }  // The context finalizes MPI: rank 0 aborts there with "finalize".
    survivor.reset();

    printf("[%d] exchange_pending_gather_mpi_test %s: not aborted\n", rank, which.c_str());
    return SMESH_TEST_SUCCESS;
}
