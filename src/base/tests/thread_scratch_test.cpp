// ThreadScratch frees every thread's payload by the end of the process: the main thread's with its
// thread_local, and those of OpenMP's worker threads, which run until the process ends, at exit.
//
// Each payload counts itself while it holds memory. The check runs in the destructor of a static
// made before the first payload, so after ThreadScratch's own static, and fails the process
// (_exit) if any payload still holds.
//
// release_all frees the payloads not in use and leaves one that another thread's Use holds.

#include "smesh_thread_scratch.hpp"

#include <atomic>
#include <cstdio>
#include <thread>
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

    // release_all frees every payload not in use.
    smesh::ThreadScratch<Payload>::release_all();
    if (holding.load() != 0) {
        fprintf(stderr, "thread_scratch_test: %d payloads held after release_all\n", holding.load());
        return 1;
    }

    // ... and leaves one in use: a thread holds its payload in a Use across a release_all.
    std::atomic<int> step{0};
    std::thread      user([&step] {
        const smesh::ThreadScratch<Payload>::Use use;
        use->acquire();
        step = 1;
        while (step.load() != 2) {
        }
        if (!use->holds) {
            fprintf(stderr, "thread_scratch_test: a payload in use was freed\n");
            _exit(1);
        }
    });
    while (step.load() != 1) {
    }
    smesh::ThreadScratch<Payload>::release_all();  // Reports the payload in use.
    if (holding.load() != 1) {
        fprintf(stderr, "thread_scratch_test: %d payloads held, 1 in use, after release_all\n", holding.load());
        return 1;
    }
    step = 2;
    user.join();  // Its thread's end frees it.
    if (holding.load() != 0) {
        fprintf(stderr, "thread_scratch_test: %d payloads held after the user thread ended\n", holding.load());
        return 1;
    }

    // A later use acquires again; exit frees that.
    smesh::ThreadScratch<Payload>::get().acquire();
    printf("thread_scratch_test: release_all freed the idle payloads and left the one in use\n");
    return 0;
}
