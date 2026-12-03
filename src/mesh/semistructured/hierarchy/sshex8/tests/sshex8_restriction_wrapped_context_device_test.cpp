// The device restriction in a program that embeds smesh: it initializes MPI itself and holds smesh
// by a context wrapping its communicator (Python bindings, a PETSc host). The restriction's shape
// pool allocates there, which under chipStar requires a context to release it
// (require_context_teardown), and the wrapping context's destructor, the last, releases it
// (at_context_teardown) before the program finalizes MPI.

#include "smesh_buffer.hpp"
#include "smesh_communicator.hpp"
#include "smesh_context.hpp"
#include "smesh_mesh.hpp"
#include "smesh_restrict.hpp"
#include "smesh_semistructured.hpp"

#ifdef SMESH_ENABLE_CUDA
#include "smesh_cuda_base.cuh"
#include "smesh_device_buffer.hpp"
#endif

#include <cmath>
#include <cstdio>

using namespace smesh;

#if defined(SMESH_ENABLE_CUDA) && defined(SMESH_ENABLE_MPI)

#if defined(__HIP_PLATFORM_SPIRV__)
static int releases_run = 0;
static void count_release() { releases_run++; }
#endif

// from_level -> to_level on the device (the tile-of-8 kernel, which takes its shape functions from
// the pool) against the host.
static bool restriction_matches(const int from_level, const int to_level) {
    auto comm   = Communicator::self();
    auto linear = Mesh::create_hex8_cube(comm, 5, 2, 1, 0, 0, 0, 2.5, 1, 0.5);
    auto fine   = to_semistructured(from_level, linear, true, false);
    auto coarse = derefine(fine, to_level);

    auto host_restrict   = Restrict<real_t>::create(fine, coarse, EXECUTION_SPACE_HOST, 1);
    auto device_restrict = Restrict<real_t>::create(fine, coarse, EXECUTION_SPACE_DEVICE, 1);

    const ptrdiff_t n_from = fine->n_nodes();
    const ptrdiff_t n_to   = coarse->n_nodes();
    auto            x      = create_host_buffer<real_t>(n_from);
    auto            y_host = create_host_buffer<real_t>(n_to);
    auto            y_zero = create_host_buffer<real_t>(n_to);
    for (ptrdiff_t i = 0; i < n_from; i++) x->data()[i] = (real_t)std::sin(0.1 * (double)i);
    for (ptrdiff_t i = 0; i < n_to; i++) y_host->data()[i] = y_zero->data()[i] = 0;

    if (host_restrict->apply(x->data(), y_host->data()) != SMESH_SUCCESS) return false;
    auto d_x = to_device(x);
    auto d_y = to_device(y_zero);
    if (device_restrict->apply(d_x->data(), d_y->data()) != SMESH_SUCCESS) return false;
    SMESH_CUDA_CHECK(cudaDeviceSynchronize());
    auto y_device = to_host(d_y);

    const double tol  = sizeof(real_t) == 4 ? 1e-5 : 1e-12;
    double       norm = 0;
    for (ptrdiff_t i = 0; i < n_to; i++) norm = fmax(norm, fabs((double)y_host->data()[i]));
    for (ptrdiff_t i = 0; i < n_to; i++) {
        if (fabs((double)y_device->data()[i] - (double)y_host->data()[i]) > tol * norm) {
            fprintf(stderr, "L%d -> L%d: entry %ld differs\n", from_level, to_level, (long)i);
            return false;
        }
    }
    return norm > 0;
}

int main(int argc, char *argv[]) {
    MPI_Init(&argc, &argv);
    bool ok = true;
#if defined(__HIP_PLATFORM_SPIRV__)
    at_context_teardown(&count_release);
#endif
    {
        auto context = initialize(argc, argv, MPI_COMM_WORLD);
        ok           = restriction_matches(8, 2) && restriction_matches(4, 2);
    }  // The last context: releases the pool.
#if defined(__HIP_PLATFORM_SPIRV__)
    if (releases_run != 1) {
        fprintf(stderr, "the wrapping context ran the releases %d times, not once\n", releases_run);
        ok = false;
    }
#endif
    MPI_Finalize();
    printf("sshex8_restriction_wrapped_context_device_test: %s\n", ok ? "passed" : "FAILED");
    return ok ? 0 : 1;
}

#else

int main() {
    printf("sshex8_restriction_wrapped_context_device_test: needs the device and MPI, skipped\n");
    return 0;
}

#endif
