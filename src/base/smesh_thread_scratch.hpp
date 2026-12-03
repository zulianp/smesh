#ifndef SMESH_THREAD_SCRATCH_HPP
#define SMESH_THREAD_SCRATCH_HPP

#include <atomic>

namespace smesh {

// A Payload per thread, kept across calls (its buffers grow once, then are reused) and freed when
// the thread ends or, for a thread still running at exit, at exit. A plain thread_local would not
// free the second: exit runs only the main thread's thread_local destructors, and OpenMP's worker
// threads run until the process ends. So each thread's payload is listed when the thread first
// uses it, and the destructor of a static frees those still listed at exit. Payload is default
// constructible, and assigning a default one frees what it holds (vectors do).
//
// get() costs what a thread_local does: the list is touched once per thread, at its first use and
// at its end.
template <class Payload>
class ThreadScratch {
public:
    static Payload &get() {
        static thread_local Node node;
        return node.payload;
    }

    // Frees every listed thread's payload now, the caller's included, as at exit: for payloads that
    // must be freed before exit, device memory under chipStar (smesh_context.hpp,
    // at_context_teardown). No other thread may be using its payload meanwhile. A later get()
    // returns the emptied payload, which grows again.
    static void release_all() {
        Lock lock;
        for (Node *n = head(); n; n = n->next) n->payload = Payload();
    }

private:
    struct Node {
        Payload payload;
        Node   *prev{nullptr};
        Node   *next{nullptr};

        Node() {
            reaper();  // Made with the first node, so that one exists at exit.
            Lock lock;
            next = head();
            if (next) next->prev = this;
            head() = this;
        }

        ~Node() {
            Lock lock;
            if (prev) prev->next = next;
            else head() = next;
            if (next) next->prev = prev;
        }
    };

    // Frees the payloads of the threads still listed at exit (the main thread's node was
    // destroyed before it, its own thread_local). The nodes stay listed: a thread that ends after
    // this unlinks its node, now holding nothing.
    struct Reaper {
        ~Reaper() { release_all(); }
    };

    // The list and its lock are trivially destructible, so they stay valid for threads that end
    // after the static destructors have run.
    struct Lock {
        Lock() {
            while (flag().test_and_set(std::memory_order_acquire)) {
            }
        }
        ~Lock() { flag().clear(std::memory_order_release); }
    };

    static std::atomic_flag &flag() {
        static std::atomic_flag f = ATOMIC_FLAG_INIT;
        return f;
    }

    static Node *&head() {
        static Node *h = nullptr;
        return h;
    }

    static Reaper &reaper() {
        static Reaper r;
        return r;
    }
};

}  // namespace smesh

#endif  // SMESH_THREAD_SCRATCH_HPP
