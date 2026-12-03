// No MPI handle smesh makes outlives MPI_Finalize (ctest *_np1.._np4).
//
// The test interposes the MPI calls that make and free the handles smesh keeps (PMPI): datatypes,
// operations, communicators and attribute keys, and lists those alive. It makes the ones kept
// across calls (Communicator::sum_and_min_last's operations and tuple types, an Exchange's gather
// communicator), keeps one Exchange alive past the context, and after the context's destructor has
// called MPI_Finalize requires that none is left. The Exchange is then destroyed with MPI
// finalized, which must not call MPI.
//
// An Exchange destroyed with a gather pending completes its messages. The surviving Exchange has a
// gather pending at MPI_Finalize (a ghost node owned by the next rank): MPI_Finalize must complete
// its messages, so the ghost holds the next rank's value after, and no interposed call may come
// after it.
//
// Where the interposition sees none of smesh's calls (macOS's two-level namespace binds them to
// the MPI library) the test can prove nothing and is skipped (77, ctest's SKIP_RETURN_CODE).

#include "smesh_communicator.hpp"
#include "smesh_context.hpp"
#include "smesh_exchange.hpp"
#include "smesh_test.hpp"

#include <mpi.h>

#include <cmath>
#include <cstdio>
#include <set>
#include <vector>

using namespace smesh;

namespace {
std::set<MPI_Datatype> live_types;
std::set<MPI_Op>       live_ops;
std::set<MPI_Comm>     live_comms;
int                    live_keyvals   = 0;
int                    made_types     = 0;
int                    made_ops       = 0;
int                    made_comms     = 0;
int                    made_keyvals   = 0;
bool                   finalized_here = false;
int                    after_finalize = 0;  // Interposed calls made after MPI_Finalize.

constexpr int skipped = 77;

void count_after_finalize() {
    if (finalized_here) after_finalize++;
}
}  // namespace

extern "C" {
int MPI_Type_commit(MPI_Datatype *type) {
    const int err = PMPI_Type_commit(type);
    if (err == MPI_SUCCESS) {
        live_types.insert(*type);
        made_types++;
    }
    return err;
}

int MPI_Type_free(MPI_Datatype *type) {
    const MPI_Datatype t   = *type;
    const int          err = PMPI_Type_free(type);
    if (err == MPI_SUCCESS) live_types.erase(t);
    return err;
}

int MPI_Op_create(MPI_User_function *user_fn, int commute, MPI_Op *op) {
    const int err = PMPI_Op_create(user_fn, commute, op);
    if (err == MPI_SUCCESS) {
        live_ops.insert(*op);
        made_ops++;
    }
    return err;
}

int MPI_Op_free(MPI_Op *op) {
    const MPI_Op o   = *op;
    const int    err = PMPI_Op_free(op);
    if (err == MPI_SUCCESS) live_ops.erase(o);
    return err;
}

int MPI_Comm_dup(MPI_Comm comm, MPI_Comm *newcomm) {
    const int err = PMPI_Comm_dup(comm, newcomm);
    if (err == MPI_SUCCESS) {
        live_comms.insert(*newcomm);
        made_comms++;
    }
    return err;
}

int MPI_Comm_free(MPI_Comm *comm) {
    count_after_finalize();
    const MPI_Comm c   = *comm;
    const int      err = PMPI_Comm_free(comm);
    if (err == MPI_SUCCESS) live_comms.erase(c);
    return err;
}

int MPI_Comm_create_keyval(MPI_Comm_copy_attr_function   *copy_fn,
                           MPI_Comm_delete_attr_function *delete_fn,
                           int                           *keyval,
                           void                          *extra_state) {
    const int err = PMPI_Comm_create_keyval(copy_fn, delete_fn, keyval, extra_state);
    if (err == MPI_SUCCESS) {
        live_keyvals++;
        made_keyvals++;
    }
    return err;
}

int MPI_Comm_free_keyval(int *keyval) {
    const int err = PMPI_Comm_free_keyval(keyval);
    if (err == MPI_SUCCESS) live_keyvals--;
    return err;
}

int MPI_Waitall(int count, MPI_Request requests[], MPI_Status statuses[]) {
    count_after_finalize();
    return PMPI_Waitall(count, requests, statuses);
}

int MPI_Finalize(void) {
    const int err  = PMPI_Finalize();
    finalized_here = err == MPI_SUCCESS;
    return err;
}
}

static constexpr ptrdiff_t n_owned = 4;

// An exchange of n_owned nodes per rank, with the next rank's first node as a ghost when there is
// a next rank (`ghost`): its gather sends one value to the previous rank, receives one from the next.
static std::shared_ptr<Exchange> make_exchange(const std::shared_ptr<Communicator> &comm, const bool ghost) {
    const int              size     = comm->size();
    const int              next     = (comm->rank() + 1) % size;
    const ptrdiff_t        n_ghosts = ghost && size > 1 ? 1 : 0;
    std::vector<int>       owner((size_t)(n_owned + n_ghosts), comm->rank());
    std::vector<ptrdiff_t> offsets((size_t)size + 1);
    for (int r = 0; r <= size; r++) offsets[(size_t)r] = r * n_owned;
    idx_t ghosts[1] = {(idx_t)offsets[(size_t)next]};
    if (n_ghosts) owner[(size_t)n_owned] = next;
    return Exchange::create(comm,
                            Exchange::ExchangeScope::GhostsOnly,
                            n_owned + n_ghosts,
                            n_owned,
                            owner.data(),
                            offsets.data(),
                            ghosts);
}

template <typename T>
static int check_sum_and_min_last(const std::shared_ptr<Communicator> &comm, const int count) {
    const int      rank = comm->rank();
    const int      size = comm->size();
    std::vector<T> v((size_t)count);
    for (int i = 0; i < count; i++) v[(size_t)i] = (T)(rank + 1 + i);
    comm->sum_and_min_last(v.data(), count, TypeToEnum<T>::value());
    for (int i = 0; i < count - 1; i++) {
        const double expected = size * (size + 1) / 2.0 + (double)size * i;
        SMESH_TEST_ASSERT(std::fabs((double)v[(size_t)i] - expected) < 1e-6 * expected);
    }
    SMESH_TEST_ASSERT(v[(size_t)count - 1] == (T)count);
    return SMESH_TEST_SUCCESS;
}

int main(int argc, char *argv[]) {
    std::shared_ptr<Exchange> survivor;
    std::vector<f64>          values((size_t)n_owned + 1, -1);  // The survivor's gather's.
    int                       err  = 0;
    int                       rank = 0;
    int                       size = 1;
    {
        auto context = initialize(argc, argv);
        auto comm    = context->communicator();
        rank         = comm->rank();
        size         = comm->size();

        // Made once per (type, count) and operation, then reused.
        for (int repeat = 0; repeat < 2; repeat++) {
            for (int count = 2; count <= 4; count++) {
                err |= check_sum_and_min_last<f64>(comm, count);
                err |= check_sum_and_min_last<f32>(comm, count);
            }
        }

        { auto destroyed_first = make_exchange(comm, false); }
        survivor = make_exchange(comm, true);

        // The interposition sees smesh's calls (it does not where symbols are bound to the MPI
        // library, as macOS's two-level namespace does): else this test proves nothing.
        if (made_ops == 0 && made_types == 0 && made_comms == 0) {
            if (rank == 0) printf("interposed MPI calls not seen: skipped\n");
            return skipped;
        }
        if (made_ops != 2 || made_types < 6 || made_comms < 2) {
            fprintf(stderr,
                    "[%d] interposed MPI calls not seen: %d operations, %d types, %d communicators\n",
                    rank,
                    made_ops,
                    made_types,
                    made_comms);
            return SMESH_TEST_FAILURE;
        }

        // Destroyed with a gather pending: its messages are completed, without unpacking.
        {
            std::vector<f64> scratch((size_t)n_owned + 1, 0);
            auto             pending = make_exchange(comm, true);
            if (pending->gather_begin(scratch.data()) != SMESH_SUCCESS) return SMESH_TEST_FAILURE;
        }

        // Left pending: the context's MPI_Finalize completes it.
        for (ptrdiff_t i = 0; i < n_owned; i++) values[(size_t)i] = rank * 10.0 + (double)i;
        if (survivor->gather_begin(values.data()) != SMESH_SUCCESS) return SMESH_TEST_FAILURE;
    }  // The context finalizes MPI.

    if (!finalized_here) {
        fprintf(stderr, "[%d] MPI_Finalize was not called by the context\n", rank);
        return SMESH_TEST_FAILURE;
    }

    const size_t live = live_types.size() + live_ops.size() + live_comms.size() + (size_t)live_keyvals;
    if (live) {
        fprintf(stderr,
                "[%d] MPI handles alive after MPI_Finalize: %zu types, %zu operations, %zu "
                "communicators, %d keys\n",
                rank,
                live_types.size(),
                live_ops.size(),
                live_comms.size(),
                live_keyvals);
        err = 1;
    }

    // The pending gather's message arrived in MPI_Finalize (received in place, into the ghost).
    if (size > 1 && values[(size_t)n_owned] != ((rank + 1) % size) * 10.0) {
        fprintf(stderr,
                "[%d] the gather pending at MPI_Finalize was not completed: ghost %g\n",
                rank,
                values[(size_t)n_owned]);
        err = 1;
    }

    // With MPI finalized: the exchange frees nothing (MPI_Finalize did) and calls no MPI.
    survivor.reset();
    if (after_finalize) {
        fprintf(stderr, "[%d] %d interposed MPI calls after MPI_Finalize\n", rank, after_finalize);
        err = 1;
    }

    if (!err) {
        printf("[%d] made %d types, %d operations, %d communicators, %d keys: none alive after "
               "MPI_Finalize\n",
               rank,
               made_types,
               made_ops,
               made_comms,
               made_keyvals);
    }
    return err ? SMESH_TEST_FAILURE : SMESH_TEST_SUCCESS;
}
