// A death test, run by cmake/smesh_expect_abort.cmake under SMESH_DEVICE_COMMUNICATOR_FAIL =
// "<rank>:<stage>": the device communicator's set-up failing on one rank (its allocation, NCCL's
// set-up or the first reduction) must end the job, not leave its node peers waiting. Every rank
// enables the device communicator and leaves it idle: none takes it up (ready()), so a failure kept
// on the set-up thread would surface nowhere, and the peers would wait at teardown for ever. Exits
// 0 when the set-up succeeded (the expect-abort test then fails), 77 (skipped) when two ranks of a
// node would share a device, where NCCL's set-up would fail for that reason alone, or when a rank
// sees no device; 1 when a CUDA query fails otherwise. A build with MPI and NCCL.

#include "smesh_communicator.hpp"
#include "smesh_context.hpp"

#if defined(SMESH_ENABLE_MPI) && defined(SMESH_ENABLE_NCCL)
#include "smesh_device_communicator.hpp"
#include "smesh_gpu_runtime.cuh"
#include <mpi.h>
#endif

#include <cstdio>
#include <set>
#include <string>
#include <vector>

int main(int argc, char *argv[]) {
    int ret = 0;
    auto ctx = smesh::initialize(argc, argv);
#if defined(SMESH_ENABLE_MPI) && defined(SMESH_ENABLE_NCCL)
    {
        auto comm = ctx->communicator();
        // One device per rank of the node: NCCL rejects two ranks on one device. A launcher may
        // show each rank its own device (srun's GPU binding) or all of them; the ranks compare
        // the devices they would use, by PCI bus id.
        MPI_Comm node;
        MPI_Comm_split_type(comm->get(), MPI_COMM_TYPE_SHARED, comm->rank(), MPI_INFO_NULL, &node);
        int node_rank = 0, node_size = 1, n_devices = 0;
        MPI_Comm_rank(node, &node_rank);
        MPI_Comm_size(node, &node_size);
        // No device, or no driver for it, skips the probe; any other failing query fails it (1).
        int failed = 0, no_device = 0;
        cudaError_t e = cudaGetDeviceCount(&n_devices);
        if (e == cudaErrorNoDevice || e == cudaErrorInsufficientDriver || (e == cudaSuccess && n_devices < 1)) {
            no_device = 1;
            n_devices = 0;
            e = cudaSuccess;
        }
        const int device = n_devices > 0 ? node_rank % n_devices : 0;
        char bus[32] = {0};
        if (e == cudaSuccess && n_devices > 0) e = cudaDeviceGetPCIBusId(bus, sizeof(bus), device);
        if (e != cudaSuccess) {
            fprintf(stderr, "device_communicator_failure_probe: rank %d: CUDA query failed: %s\n", comm->rank(),
                    cudaGetErrorString(e));
            failed = 1;
        }
        std::vector<char> buses(32 * size_t(node_size));
        MPI_Allgather(bus, 32, MPI_CHAR, buses.data(), 32, MPI_CHAR, node);
        MPI_Comm_free(&node);
        std::set<std::string> distinct;
        for (int r = 0; r < node_size; ++r) distinct.insert(std::string(&buses[32 * size_t(r)], 32));
        int flags[3] = {failed, no_device, int(distinct.size()) < node_size ? 1 : 0};
        // Alike on every rank: the job's ranks decide together.
        MPI_Allreduce(MPI_IN_PLACE, flags, 3, MPI_INT, MPI_MAX, comm->get());
        if (flags[0]) {
            ret = 1;
        } else if (flags[1]) {
            if (comm->rank() == 0) printf("device_communicator_failure_probe: skipped: a rank sees no device\n");
            ret = 77;
        } else if (flags[2]) {
            if (comm->rank() == 0) {
                printf("device_communicator_failure_probe: skipped: %d distinct devices for %d ranks on a node\n",
                       int(distinct.size()), node_size);
            }
            ret = 77;
        } else {
            cudaSetDevice(device);
            comm->enable_device();
            comm->barrier();
            if (comm->rank() == 0) printf("device_communicator_failure_probe: set-up left idle, no failure\n");
        }
        // A launcher may end the job at the first rank's nonzero exit (srun): the verdict is out
        // before any rank leaves.
        fflush(stdout);
        fflush(stderr);
        MPI_Barrier(comm->get());
    }
#endif
    return ret;
}
