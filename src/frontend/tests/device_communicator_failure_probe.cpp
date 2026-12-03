// A death test, run by cmake/smesh_expect_abort.cmake under SMESH_DEVICE_COMMUNICATOR_FAIL =
// "<rank>:<stage>": the device communicator's set-up failing on one rank (its allocation, NCCL's
// set-up or the first reduction) must end the job, not leave its node peers waiting. Every rank
// enables the device communicator and leaves it idle: none takes it up (ready()), so a failure kept
// on the set-up thread would surface nowhere, and the peers would wait at teardown for ever. Exits
// 0 when the set-up succeeded (the expect-abort test then fails), 77 (skipped) on a node with fewer
// devices than ranks, where NCCL's set-up would fail for that reason alone. A build with MPI and
// NCCL.

#include "smesh_communicator.hpp"
#include "smesh_context.hpp"

#if defined(SMESH_ENABLE_MPI) && defined(SMESH_ENABLE_NCCL)
#include "smesh_device_communicator.hpp"
#include "smesh_gpu_runtime.cuh"
#include <mpi.h>
#endif

#include <cstdio>

int main(int argc, char *argv[]) {
    int ret = 0;
    auto ctx = smesh::initialize(argc, argv);
#if defined(SMESH_ENABLE_MPI) && defined(SMESH_ENABLE_NCCL)
    {
        auto comm = ctx->communicator();
        // One device per rank of the node: NCCL rejects two ranks on one device.
        MPI_Comm node;
        MPI_Comm_split_type(comm->get(), MPI_COMM_TYPE_SHARED, comm->rank(), MPI_INFO_NULL, &node);
        int node_rank = 0, node_size = 1, n_devices = 0;
        MPI_Comm_rank(node, &node_rank);
        MPI_Comm_size(node, &node_size);
        MPI_Comm_free(&node);
        if (cudaGetDeviceCount(&n_devices) != cudaSuccess) n_devices = 0;
        // Alike on every rank of the node; the tests run on one node.
        if (n_devices < node_size) {
            if (comm->rank() == 0) {
                printf("device_communicator_failure_probe: skipped: %d devices for %d ranks on the node\n",
                       n_devices, node_size);
            }
            ret = 77;
        } else {
            cudaSetDevice(node_rank);
            comm->enable_device();
            comm->barrier();
            if (comm->rank() == 0) printf("device_communicator_failure_probe: set-up left idle, no failure\n");
        }
    }
#endif
    return ret;
}
