// A transfer whose kernel cannot start must end the job: it wrote nothing, and
// the caller goes on with what was in the output before.

#include <cstdio>
#include <functional>
#include <utility>
#include <vector>

#include "smesh_test.hpp"

#ifdef SMESH_ENABLE_CUDA
#include <sys/wait.h>
#include <unistd.h>

#include "smesh_sshex8_prolongation.cuh"
#include "smesh_sshex8_restriction.cuh"
#include "smesh_ssquad4_prolongation.cuh"
#include "smesh_ssquad4_restriction.cuh"
#include "smesh_tet4_prolongation_restriction.cuh"
#endif

using namespace smesh;

#ifdef SMESH_ENABLE_CUDA

static int device_available() {
    int n = 0;
    return cudaGetDeviceCount(&n) == cudaSuccess && n > 0;
}

// Runs in a process of its own; true when that process ended with an error.
static pid_t start(const std::function<int()> &call) {
    fflush(stdout);
    fflush(stderr);
    const pid_t pid = fork();
    if (pid == 0) _exit(call() == SMESH_SUCCESS ? 0 : 3);
    return pid;
}

static int exit_status(const pid_t pid) {
    int status = 0;
    if (pid < 0 || waitpid(pid, &status, 0) != pid) return -1;
    return WIFEXITED(status) ? WEXITSTATUS(status) : 128 + WTERMSIG(status);
}

// Before anything of this process touches the device: a forked process cannot use its parent's.
int launch_failures() {
    const pid_t probe = start([]() { return device_available() ? SMESH_SUCCESS : SMESH_FAILURE; });
    if (exit_status(probe) != 0) {
        printf("no device: skipped\n");
        return SMESH_TEST_SKIPPED;
    }

    // More blocks than a grid holds, for whichever number of elements a block takes.
    const ptrdiff_t n = ptrdiff_t(1) << 42;
    const auto      t = SMESH_FLOAT64;

    const std::vector<std::pair<const char *, std::function<int()>>> transfers = {
            {"sshex8_hierarchical_prolongation",
             [=]() { return cu_sshex8_hierarchical_prolongation(2, n, nullptr, 1, t, 1, nullptr, t, 1, nullptr, nullptr); }},
            {"sshex8_hierarchical_restriction",
             [=]() {
                 return cu_sshex8_hierarchical_restriction(2, n, nullptr, nullptr, 1, t, 1, nullptr, t, 1, nullptr, nullptr);
             }},
            {"sshex8_prolongate",
             [=]() {
                 return cu_sshex8_prolongate(n, 2, 1, nullptr, 4, 1, nullptr, 1, t, 1, nullptr, t, 1, nullptr, nullptr);
             }},
            {"sshex8_restrict 4 to 2",
             [=]() {
                 return cu_sshex8_restrict(n, 4, 1, nullptr, nullptr, 2, 1, nullptr, 1, t, 1, nullptr, t, 1, nullptr, nullptr);
             }},
            {"sshex8_restrict 8 to 4",
             [=]() {
                 return cu_sshex8_restrict(n, 8, 1, nullptr, nullptr, 4, 1, nullptr, 1, t, 1, nullptr, t, 1, nullptr, nullptr);
             }},
            {"ssquad4_hierarchical_prolongation",
             [=]() { return cu_ssquad4_hierarchical_prolongation(2, n, 1, nullptr, 1, t, 1, nullptr, t, 1, nullptr, nullptr); }},
            {"ssquad4_hierarchical_restriction",
             [=]() {
                 return cu_ssquad4_hierarchical_restriction(
                         2, n, 1, nullptr, nullptr, 1, t, 1, nullptr, t, 1, nullptr, nullptr);
             }},
            {"ssquad4_prolongate",
             [=]() {
                 return cu_ssquad4_prolongate(n, 1, 2, 1, nullptr, 4, 1, nullptr, 1, t, 1, nullptr, t, 1, nullptr, nullptr);
             }},
            {"ssquad4_restrict",
             [=]() {
                 return cu_ssquad4_restrict(n, 4, 1, nullptr, nullptr, 2, 1, nullptr, 1, t, 1, nullptr, t, 1, nullptr, nullptr);
             }},
            {"tet4_to_macrotet4_prolongation",
             [=]() { return cu_tet4_to_macrotet4_prolongation(n, nullptr, nullptr, nullptr, 1, t, nullptr, t, nullptr, nullptr); }},
            {"macrotet4_to_tet4_restriction",
             [=]() { return cu_macrotet4_to_tet4_restriction(n, nullptr, nullptr, nullptr, 1, t, nullptr, t, nullptr, nullptr); }},
            {"macrotet4_to_tet4_prolongation_element_based",
             [=]() {
                 return cu_macrotet4_to_tet4_prolongation_element_based(n, nullptr, 1, t, 1, nullptr, t, 1, nullptr, nullptr);
             }},
            {"macrotet4_to_tet4_restriction_element_based",
             [=]() {
                 return cu_macrotet4_to_tet4_restriction_element_based(
                         n, nullptr, nullptr, 1, t, 1, nullptr, t, 1, nullptr, nullptr);
             }}};

    std::vector<pid_t> pids;
    for (const auto &transfer : transfers) pids.push_back(start(transfer.second));
    int went_on = 0;
    for (size_t i = 0; i < transfers.size(); ++i) {
        if (exit_status(pids[i]) == 0) {
            printf("%s: went on after a launch that did not start\n", transfers[i].first);
            ++went_on;
        }
    }
    return went_on ? SMESH_TEST_FAILURE : SMESH_TEST_SUCCESS;
}

#else

int launch_failures() { return SMESH_TEST_SKIPPED; }

#endif

static int outcome;

int test_launch_failures() { return outcome; }

int main(int argc, char *argv[]) {
    outcome = launch_failures();
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_launch_failures);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
