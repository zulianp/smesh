// No MPI handle smesh makes outlives MPI_Finalize (ctest *_np1.._np4).
//
// The test interposes the MPI calls that make and free the handles smesh keeps (PMPI): datatypes,
// operations, communicators and attribute keys, and lists those alive. It makes the ones kept
// across calls (Communicator::sum_and_min_last's operations and tuple types, an Exchange's gather
// communicator), keeps one Exchange alive past the context, and after the context's destructor has
// called MPI_Finalize requires that none is left. The Exchange is then destroyed with MPI
// finalized, which must not call MPI.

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

int MPI_Finalize(void) {
    const int err  = PMPI_Finalize();
    finalized_here = err == MPI_SUCCESS;
    return err;
}
}

// An exchange of `n` owned nodes per rank and no ghosts: enough to make its gather communicator.
static std::shared_ptr<Exchange> make_exchange(const std::shared_ptr<Communicator> &comm) {
    const int              size = comm->size();
    const ptrdiff_t        n    = 4;
    std::vector<int>       owner((size_t)n, comm->rank());
    std::vector<ptrdiff_t> offsets((size_t)size + 1);
    for (int r = 0; r <= size; r++) offsets[(size_t)r] = r * n;
    idx_t no_ghost = 0;
    return Exchange::create(
            comm, Exchange::ExchangeScope::GhostsOnly, n, n, owner.data(), offsets.data(), &no_ghost);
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
    int                       err  = 0;
    int                       rank = 0;
    {
        auto context = initialize(argc, argv);
        auto comm    = context->communicator();
        rank         = comm->rank();

        // Made once per (type, count) and operation, then reused.
        for (int repeat = 0; repeat < 2; repeat++) {
            for (int count = 2; count <= 4; count++) {
                err |= check_sum_and_min_last<f64>(comm, count);
                err |= check_sum_and_min_last<f32>(comm, count);
            }
        }

        { auto destroyed_first = make_exchange(comm); }
        survivor = make_exchange(comm);

        // The interposition sees smesh's calls (it does not where symbols are bound to the MPI
        // library, as macOS's two-level namespace does): else this test proves nothing.
        if (made_ops != 2 || made_types < 6 || made_comms < 2) {
            fprintf(stderr,
                    "[%d] interposed MPI calls not seen: %d operations, %d types, %d communicators\n",
                    rank,
                    made_ops,
                    made_types,
                    made_comms);
            return SMESH_TEST_FAILURE;
        }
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

    // With MPI finalized: the exchange frees nothing (MPI_Finalize did) and calls no MPI.
    survivor.reset();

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
