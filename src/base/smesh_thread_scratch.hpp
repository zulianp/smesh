#ifndef SMESH_THREAD_SCRATCH_HPP
#define SMESH_THREAD_SCRATCH_HPP

#include <atomic>
#include <cstdio>

namespace smesh {

// A Payload per thread, kept across calls (its buffers grow once, then are reused) and freed when
// the thread ends or, for a thread still running at exit, at exit. A plain thread_local would not
// free the second: exit runs only the main thread's thread_local destructors, and OpenMP's worker
// threads run until the process ends. So each thread's payload is listed when the thread first
// uses it, and the destructor of a static frees those still listed at exit. Payload is default
// constructible, and assigning a default one frees what it holds (vectors do).
//
// A thread may still be running when exit is called (from a worker, or during a parallel region).
// Its payload is only freed at exit, or by release_all, while no Use of it is alive: hold a Use for
// as long as the payload is used. One that is in use is skipped and reported on stderr; it stays
// listed, so its thread frees it when it ends (at exit, a thread still running never does). get()
// alone marks no use.
//
// get() costs what a thread_local does: the list is touched once per thread, at its first use and
// at its end. A Use adds two atomic operations on a counter only its thread and a release touch.
template <class Payload>
class ThreadScratch {
    struct Node;

public:
    // The calling thread's payload, unguarded: release_all and the release at exit free it unless
    // a Use of it is alive. So release_all must not be called while other threads work with
    // payloads they took by get() alone, and exit must not come while they do.
    static Payload &get() { return node().payload; }

    // The calling thread's payload, in use while this lives (nested uses on one thread are fine).
    class Use {
    public:
        Use() : node_(node()) { node_.begin_use(); }
        ~Use() { node_.end_use(); }
        Use(const Use &)            = delete;
        Use &operator=(const Use &) = delete;

        Payload &operator*() const { return node_.payload; }
        Payload *operator->() const { return &node_.payload; }

    private:
        Node &node_;
    };

    // Frees every listed thread's payload now, the caller's included, as at exit: for payloads that
    // must be freed before exit, device memory under chipStar (smesh_context.hpp,
    // at_context_teardown). A payload in use (a Use alive) is left alone and reported. A later get()
    // returns the emptied payload, which grows again.
    static void release_all() { report_in_use(release_idle(), "release_all"); }

private:
    struct Node {
        Payload payload;
        Node   *prev{nullptr};
        Node   *next{nullptr};
        // The uses alive, or -1 while a release frees the payload.
        std::atomic<int> uses{0};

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

        // Waits while a release frees the payload, then counts the use.
        void begin_use() {
            int u = uses.load(std::memory_order_relaxed);
            for (;;) {
                if (u < 0) {
                    u = uses.load(std::memory_order_relaxed);
                } else if (uses.compare_exchange_weak(u, u + 1, std::memory_order_acquire, std::memory_order_relaxed)) {
                    return;
                }
            }
        }

        void end_use() { uses.fetch_sub(1, std::memory_order_release); }

        // Frees the payload unless it is in use; false if it is.
        bool release_if_idle() {
            int idle = 0;
            if (!uses.compare_exchange_strong(idle, -1, std::memory_order_acquire, std::memory_order_relaxed)) return false;
            payload = Payload();
            uses.store(0, std::memory_order_release);
            return true;
        }
    };

    static Node &node() {
        static thread_local Node n;
        return n;
    }

    // The payloads left because they were in use.
    static int release_idle() {
        Lock lock;
        int  in_use = 0;
        for (Node *n = head(); n; n = n->next) {
            if (!n->release_if_idle()) in_use++;
        }
        return in_use;
    }

    static void report_in_use(const int in_use, const char *when) {
        if (in_use) {
            fprintf(stderr,
                    "smesh::ThreadScratch %s: %d thread payload(s) in use by their thread left unfreed\n",
                    when,
                    in_use);
        }
    }

    // Frees the payloads of the threads still listed at exit (the main thread's node was
    // destroyed before it, its own thread_local), except those in use. The nodes stay listed: a
    // thread that ends after this unlinks its node.
    struct Reaper {
        ~Reaper() { report_in_use(release_idle(), "at exit"); }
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
