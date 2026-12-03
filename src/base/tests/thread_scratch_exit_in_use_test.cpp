// exit called while another thread uses its ThreadScratch payload (holds a Use): the release at
// exit must leave that payload alone. The user thread fails the process (_exit) if its payload is
// freed under it; the check, in the destructor of a static made before the first payload and so run
// after ThreadScratch's, fails it if the payload was freed and passes it otherwise, before the
// thread can see a later free.

#include "smesh_thread_scratch.hpp"

#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <unistd.h>

namespace {
std::atomic<bool> freed_in_use{false};
std::atomic<bool> in_use{false};

// holds is atomic: the user thread reads it in a loop that a release could write it under (and a
// loop of plain reads only, having no side effect, may be assumed to end).
struct Payload {
    std::atomic<bool> holds{false};

    Payload()                           = default;
    Payload(const Payload &)            = delete;
    Payload &operator=(const Payload &) = delete;
    Payload &operator=(Payload &&other) {
        if (holds && in_use.load()) freed_in_use = true;
        holds       = other.holds.load();
        other.holds = false;
        return *this;
    }
    ~Payload() {
        if (holds && in_use.load()) freed_in_use = true;
    }
};

struct CheckAtExit {
    ~CheckAtExit() {
        if (freed_in_use.load()) {
            fprintf(stderr, "thread_scratch_exit_in_use_test: the release at exit freed a payload in use\n");
            fflush(stderr);
            _exit(1);
        }
        printf("thread_scratch_exit_in_use_test: the payload in use was left alone at exit\n");
        fflush(stdout);
        _exit(0);  // Ends the process with the user thread still in its use.
    }
};
}  // namespace

int main() {
    static CheckAtExit check;  // Made before the first payload: destroyed after ThreadScratch's static.
    (void)check;

    std::thread user([] {
        const smesh::ThreadScratch<Payload>::Use use;
        use->holds = true;
        in_use     = true;
        for (;;) {
            if (!use->holds) {
                fprintf(stderr, "thread_scratch_exit_in_use_test: a payload in use was freed\n");
                fflush(stderr);
                _exit(1);
            }
        }
    });
    while (!in_use.load()) {
    }
    user.detach();
    std::exit(0);  // While the user thread is in its use.
}
