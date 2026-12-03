// ThreadScratch frees every thread's payload by the end of the process: the main thread's with its
// thread_local, and those of OpenMP's worker threads, which run until the process ends, at exit.
//
// Each payload counts itself while it holds memory. The check runs in the destructor of a static
// made before the first payload, so after ThreadScratch's own static, and fails the process
// (_exit) if any payload still holds.

#include "smesh_thread_scratch.hpp"

#include <atomic>
#include <cstdio>
#include <unistd.h>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
std::atomic<int> holding{0};

// Holds "memory" from acquire() until it is destroyed or assigned a default one.
struct Payload {
    bool holds{false};

    Payload() = default;
    Payload(const Payload &)            = delete;
    Payload &operator=(const Payload &) = delete;
    Payload &operator=(Payload &&other) {
        if (holds) holding--;
        holds       = other.holds;
        other.holds = false;
        return *this;
    }
    ~Payload() {
        if (holds) holding--;
    }

    void acquire() {
        if (!holds) {
            holds = true;
            holding++;
        }
    }
};

struct CheckAtExit {
    ~CheckAtExit() {
        const int left = holding.load();
        if (left != 0) {
            fprintf(stderr, "thread_scratch_test: %d thread payloads not freed at exit\n", left);
            fflush(stderr);
            _exit(1);
        }
        printf("thread_scratch_test: every thread payload freed by exit\n");
        fflush(stdout);
    }
};
}  // namespace

int main() {
    static CheckAtExit check;  // Made before the first payload: destroyed after ThreadScratch's static.
    (void)check;

    int threads = 1;
#ifdef _OPENMP
#pragma omp parallel
    {
#pragma omp single
        threads = omp_get_num_threads();
    }
    // Twice: the second region reuses each thread's payload.
    for (int repeat = 0; repeat < 2; repeat++) {
#pragma omp parallel
        smesh::ThreadScratch<Payload>::get().acquire();
    }
#else
    smesh::ThreadScratch<Payload>::get().acquire();
#endif

    if (holding.load() != threads) {
        fprintf(stderr, "thread_scratch_test: %d payloads held by %d threads\n", holding.load(), threads);
        return 1;
    }
    printf("thread_scratch_test: %d payloads held by %d threads\n", holding.load(), threads);

    // release_all frees every thread's payload at once; a later use acquires again, and exit frees that.
    smesh::ThreadScratch<Payload>::release_all();
    if (holding.load() != 0) {
        fprintf(stderr, "thread_scratch_test: %d payloads held after release_all\n", holding.load());
        return 1;
    }
    smesh::ThreadScratch<Payload>::get().acquire();
    if (holding.load() != 1) {
        fprintf(stderr, "thread_scratch_test: %d payloads held after reuse\n", holding.load());
        return 1;
    }
    printf("thread_scratch_test: release_all freed every payload\n");
    return 0;
}
