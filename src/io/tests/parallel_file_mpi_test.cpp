// smesh::ParallelFile and Path::rename_to / remove: each rank writes its own segment of one file
// (two slices, rank-dependent sizes, one rank none), reads it back collectively and alone, the
// non-blocking write, the failure of a missing file on every rank. Builds with and without MPI.

#include "smesh_communicator.hpp"
#include "smesh_parallel_file.hpp"
#include "smesh_path.hpp"
#include "smesh_test.hpp"

#include <cstdio>
#include <cstring>
#include <vector>

using namespace smesh;

namespace {

/// Rank r's two slices: r + 3 doubles and 2 r ints (rank 0: no ints)
void fill(const int rank, std::vector<double> *a, std::vector<int> *b, const int salt) {
  a->resize(size_t(rank + 3));
  b->resize(size_t(2 * rank));
  for (size_t i = 0; i < a->size(); ++i) (*a)[i] = 1000.0 * rank + double(i) + 0.25 * salt;
  for (size_t i = 0; i < b->size(); ++i) (*b)[i] = -(100 * rank + int(i)) - salt;
}

/// This rank's offset: the bytes of the ranks before it
i64 offset_of(const Communicator &comm, const i64 bytes) {
  std::vector<i64> all(size_t(comm.size()));
  comm.allgather(&bytes, all.data(), 1);
  i64 o = 0;
  for (int r = 0; r < comm.rank(); ++r) o += all[size_t(r)];
  return o;
}

Path tmp_path(const Communicator &comm, const char *name) {
  char buf[256];
  std::snprintf(buf, sizeof(buf), "parallel_file_test_np%d_%s", comm.size(), name);
  return Path(buf);
}

/// The four ways to write: collective or per rank, blocking or not.
enum Way { AT_ALL = 0, IAT_ALL = 1, AT = 2, IAT = 3 };

int round_trip(const Way way) {
  auto comm = Communicator::world();
  const int rank = comm->rank();
  const char *names[] = {"at_all.bin", "iat_all.bin", "at.bin", "iat.bin"};
  const Path path = tmp_path(*comm, names[way]);

  std::vector<double> a;
  std::vector<int> b;
  fill(rank, &a, &b, int(way));
  const i64 bytes = i64(a.size() * sizeof(double) + b.size() * sizeof(int));
  const i64 offset = offset_of(*comm, bytes);

  {
    auto f = ParallelFile::open(comm, path, ParallelFile::WRITE);
    SMESH_TEST_ASSERT(f != nullptr);
    FileSlice s[2] = {{a.data(), i64(a.size() * sizeof(double))}, {b.data(), i64(b.size() * sizeof(int))}};
    const int n = b.empty() ? 1 : 2;
    switch (way) {
    case AT_ALL:
      SMESH_TEST_ASSERT(f->write_at_all(offset, s, n) == SMESH_SUCCESS);
      break;
    case IAT_ALL:
      SMESH_TEST_ASSERT(f->iwrite_at_all(offset, s, n) == SMESH_SUCCESS);
      SMESH_TEST_ASSERT(f->wait() == SMESH_SUCCESS);
      break;
    case AT:
      SMESH_TEST_ASSERT(f->write_at(offset, s, n) == SMESH_SUCCESS);
      break;
    case IAT:
      SMESH_TEST_ASSERT(f->iwrite_at(offset, s, n) == SMESH_SUCCESS);
      SMESH_TEST_ASSERT(f->wait() == SMESH_SUCCESS);
      break;
    }
    SMESH_TEST_ASSERT(f->sync() == SMESH_SUCCESS);
    SMESH_TEST_ASSERT(f->close() == SMESH_SUCCESS);
  }

  auto f = ParallelFile::open(comm, path, ParallelFile::READ);
  SMESH_TEST_ASSERT(f != nullptr);
  SMESH_TEST_ASSERT(f->size() == comm->sum(bytes));

  std::vector<double> ra(a.size(), 0);
  std::vector<int> rb(b.size(), 0);
  FileSlice s[2] = {{ra.data(), i64(ra.size() * sizeof(double))}, {rb.data(), i64(rb.size() * sizeof(int))}};
  SMESH_TEST_ASSERT(f->read_at_all(offset, s, rb.empty() ? 1 : 2) == SMESH_SUCCESS);
  SMESH_TEST_ASSERT(std::memcmp(ra.data(), a.data(), a.size() * sizeof(double)) == 0);
  SMESH_TEST_ASSERT(rb.empty() || std::memcmp(rb.data(), b.data(), b.size() * sizeof(int)) == 0);

  // This rank alone: its last double
  double last = 0;
  SMESH_TEST_ASSERT(f->read_at(offset + i64((a.size() - 1) * sizeof(double)), &last, sizeof(double)) ==
                    SMESH_SUCCESS);
  SMESH_TEST_ASSERT(last == a.back());

  // Past the end: fails on every rank
  double past = 0;
  FileSlice p = {&past, sizeof(double)};
  SMESH_TEST_ASSERT(f->read_at_all(f->size(), &p, 1) == SMESH_FAILURE);
  SMESH_TEST_ASSERT(f->close() == SMESH_SUCCESS);

  comm->barrier();
  if (rank == 0) SMESH_TEST_ASSERT(path.remove());
  return SMESH_TEST_SUCCESS;
}

int test_write_at_all() { return round_trip(AT_ALL); }
int test_iwrite_at_all() { return round_trip(IAT_ALL); }
int test_write_at() { return round_trip(AT); }
int test_iwrite_at() { return round_trip(IAT); }

int test_missing_file() {
  auto comm = Communicator::world();
  SMESH_TEST_ASSERT(ParallelFile::open(comm, tmp_path(*comm, "missing.bin"), ParallelFile::READ) == nullptr);
  return SMESH_TEST_SUCCESS;
}

int test_rename_and_remove() {
  auto comm = Communicator::world();
  if (comm->rank() != 0) return SMESH_TEST_SUCCESS;
  const Path from = tmp_path(*comm, "from.txt"), to = tmp_path(*comm, "to.txt");
  for (const Path *p : {&from, &to}) {
    FILE *fp = std::fopen(p->c_str(), "w");
    SMESH_TEST_ASSERT(fp != nullptr);
    std::fputs(p == &from ? "new" : "old", fp);
    std::fclose(fp);
  }
  SMESH_TEST_ASSERT(from.rename_to(to)); // replaces the file there
  SMESH_TEST_ASSERT(!from.exists());
  char buf[8] = {0};
  FILE *fp = std::fopen(to.c_str(), "r");
  SMESH_TEST_ASSERT(fp != nullptr);
  SMESH_TEST_ASSERT(std::fgets(buf, sizeof(buf), fp) != nullptr);
  std::fclose(fp);
  SMESH_TEST_ASSERT(std::strcmp(buf, "new") == 0);
  SMESH_TEST_ASSERT(to.remove());
  SMESH_TEST_ASSERT(!to.exists());
  SMESH_TEST_ASSERT(!to.remove());

  const Path dir = tmp_path(*comm, "dir");
  SMESH_TEST_ASSERT(dir.make_dir());
  SMESH_TEST_ASSERT(dir.remove());
  SMESH_TEST_ASSERT(!dir.exists());
  return SMESH_TEST_SUCCESS;
}

} // namespace

int main(int argc, char *argv[]) {
  SMESH_UNIT_TEST_INIT(argc, argv);
  SMESH_RUN_TEST(test_write_at_all);
  SMESH_RUN_TEST(test_iwrite_at_all);
  SMESH_RUN_TEST(test_write_at);
  SMESH_RUN_TEST(test_iwrite_at);
  SMESH_RUN_TEST(test_missing_file);
  SMESH_RUN_TEST(test_rename_and_remove);
  SMESH_UNIT_TEST_FINALIZE();
  return SMESH_UNIT_TEST_ERR();
}
