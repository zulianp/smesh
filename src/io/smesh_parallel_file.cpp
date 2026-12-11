#include "smesh_parallel_file.hpp"

#include "smesh_base.hpp"

#include <algorithm>
#include <cerrno>
#include <climits>
#include <thread>
#include <vector>

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#ifdef SMESH_ENABLE_MPI
#include <mpi.h>
#endif

namespace smesh {

namespace {

/// Largest piece one block of a datatype (an int count of bytes) carries, and the most bytes a rank
/// moves in one collective call: ROMIO sizes a call's datatype with an int (MPI_Type_size), so a
/// rank's 2 GiB in one call breaks it (a crash on Cray MPICH).
constexpr i64 kMaxPiece = i64(1) << 30;
#ifdef SMESH_ENABLE_MPI
constexpr i64 kMaxCall = i64(1) << 30;
#endif

/// POSIX writes of the slices from offset; 0 or 1.
int pwrite_all(const int fd, i64 offset, const FileSlice *slices, const int n) {
  for (int s = 0; s < n; ++s) {
    const char *p = static_cast<const char *>(slices[s].data);
    i64 left = slices[s].bytes;
    while (left > 0) {
      const ssize_t w = ::pwrite(fd, p, size_t(std::min(left, kMaxPiece)), off_t(offset));
      if (w < 0 && errno == EINTR) continue;
      if (w <= 0) return 1;
      p += w;
      offset += w;
      left -= w;
    }
  }
  return 0;
}

/// This rank's slices written with POSIX I/O through a descriptor of its own (the file exists),
/// synced when asked; 0 or 1.
int posix_write(const Path &path, const i64 offset, const FileSlice *slices, const int n, const bool sync) {
  i64 bytes = 0;
  for (int s = 0; s < n; ++s) bytes += slices[s].bytes;
  if (bytes == 0) return 0;
  const int fd = ::open(path.c_str(), O_WRONLY);
  if (fd < 0) return 1;
  int err = pwrite_all(fd, offset, slices, n);
  if (sync) err = ::fsync(fd) != 0 || err;
  err = ::close(fd) != 0 || err;
  return err;
}

/// Agreement over the ranks: SMESH_FAILURE everywhere when some rank failed.
int agree(const Communicator &comm, const int local_err) {
  return comm.max(local_err ? 1 : 0) ? SMESH_FAILURE : SMESH_SUCCESS;
}

} // namespace

class ParallelFile::Impl {
public:
  std::shared_ptr<Communicator> comm;
  Path path;
  bool open{false};

#ifdef SMESH_ENABLE_MPI
  MPI_File f{MPI_FILE_NULL};

  /// This rank's slices cut into collective rounds of at most kMaxCall bytes, each round's pieces
  /// (of at most kMaxPiece bytes) in one hindexed datatype (addresses from MPI_BOTTOM; NULL for a
  /// round without bytes), the round's bytes and its file offset. Every rank runs as many rounds
  /// (the most over the ranks), padded with empty ones.
  struct Round {
    MPI_Datatype type{MPI_DATATYPE_NULL};
    i64 bytes{0};
  };

  static std::vector<Round> rounds(const Communicator &comm, const FileSlice *slices, const int n) {
    std::vector<Round> ret;
    std::vector<int> lengths;
    std::vector<MPI_Aint> displs;
    i64 round_bytes = 0;
    auto close_round = [&]() {
      Round r;
      r.bytes = round_bytes;
      if (!lengths.empty()) {
        MPI_Type_create_hindexed(int(lengths.size()), lengths.data(), displs.data(), MPI_BYTE, &r.type);
        MPI_Type_commit(&r.type);
      }
      ret.push_back(r);
      lengths.clear();
      displs.clear();
      round_bytes = 0;
    };
    for (int s = 0; s < n; ++s) {
      for (i64 b = 0; b < slices[s].bytes;) {
        const i64 len = std::min({kMaxPiece, slices[s].bytes - b, kMaxCall - round_bytes});
        MPI_Aint a;
        MPI_Get_address(static_cast<char *>(slices[s].data) + b, &a);
        lengths.push_back(int(len));
        displs.push_back(a);
        round_bytes += len;
        b += len;
        if (round_bytes == kMaxCall) close_round();
      }
    }
    if (round_bytes > 0) close_round();
    const int n_rounds = int(comm.size() > 1 ? comm.max(i64(ret.size())) : i64(ret.size()));
    ret.resize(size_t(n_rounds));
    return ret;
  }

  static void free_rounds(std::vector<Round> &rs) {
    for (auto &r : rs) {
      if (r.type != MPI_DATATYPE_NULL) MPI_Type_free(&r.type);
    }
  }
#else
  int fd{-1};

  static int read_all(const int fd, i64 offset, const FileSlice *slices, const int n) {
    for (int s = 0; s < n; ++s) {
      char *p = static_cast<char *>(slices[s].data);
      i64 left = slices[s].bytes;
      while (left > 0) {
        const ssize_t r = ::pread(fd, p, size_t(std::min(left, kMaxPiece)), off_t(offset));
        if (r < 0 && errno == EINTR) continue;
        if (r <= 0) return 1; // an error, or the file ends before the slice
        p += r;
        offset += r;
        left -= r;
      }
    }
    return 0;
  }
#endif

  /// iwrite_at: a thread with its own POSIX descriptor, no MPI calls.
  std::thread writer;
  int writer_err{0};
#ifdef SMESH_ENABLE_MPI
  /// iwrite_at_all: a nonblocking collective write per round.
  std::vector<Round> pending_rounds;
  std::vector<MPI_Request> requests;
#endif
  int pending_err{0};
};

ParallelFile::ParallelFile() : impl_(std::make_unique<Impl>()) {}

ParallelFile::~ParallelFile() {
  if (impl_->open) close();
}

std::shared_ptr<ParallelFile> ParallelFile::open(const std::shared_ptr<Communicator> &comm, const Path &path,
                                                 const Mode mode) {
  auto ret = std::shared_ptr<ParallelFile>(new ParallelFile());
  auto &impl = *ret->impl_;
  impl.comm = comm;
  impl.path = path;

  int err = 0;
#ifdef SMESH_ENABLE_MPI
  const int amode = mode == WRITE ? (MPI_MODE_CREATE | MPI_MODE_WRONLY) : MPI_MODE_RDONLY;
  err = MPI_File_open(comm->get(), path.c_str(), amode, MPI_INFO_NULL, &impl.f) != MPI_SUCCESS;
  if (agree(*comm, err) != SMESH_SUCCESS) {
    if (!err) MPI_File_close(&impl.f);
    return nullptr;
  }
  // MPI_MODE_CREATE keeps an existing file's bytes: truncate (collective)
  if (mode == WRITE) err = MPI_File_set_size(impl.f, 0) != MPI_SUCCESS;
  impl.open = true;
#else
  impl.fd = mode == WRITE ? ::open(path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644) : ::open(path.c_str(), O_RDONLY);
  err = impl.fd < 0;
  impl.open = !err;
#endif
  if (agree(*comm, err) != SMESH_SUCCESS) return nullptr; // the destructor closes
  return ret;
}

int ParallelFile::write_at_all(const i64 offset, const FileSlice *slices, const int n_slices) {
  auto &impl = *impl_;
  int err = 0;
#ifdef SMESH_ENABLE_MPI
  auto rs = Impl::rounds(*impl.comm, slices, n_slices);
  i64 at = offset;
  for (auto &r : rs) {
    MPI_Status st;
    if (r.type == MPI_DATATYPE_NULL) {
      err = MPI_File_write_at_all(impl.f, MPI_Offset(at), nullptr, 0, MPI_BYTE, &st) != MPI_SUCCESS || err;
    } else {
      err = MPI_File_write_at_all(impl.f, MPI_Offset(at), MPI_BOTTOM, 1, r.type, &st) != MPI_SUCCESS || err;
    }
    at += r.bytes;
  }
  Impl::free_rounds(rs);
#else
  err = pwrite_all(impl.fd, offset, slices, n_slices);
#endif
  return agree(*impl.comm, err);
}

int ParallelFile::read_at_all(const i64 offset, const FileSlice *slices, const int n_slices) {
  auto &impl = *impl_;
  // A range past the end fails here: a collective read's status does not reliably tell (Open MPI
  // reports the full count on some rank counts)
  i64 bytes = 0;
  for (int s = 0; s < n_slices; ++s) bytes += slices[s].bytes;
  int err = bytes > 0 && offset + bytes > size();
#ifdef SMESH_ENABLE_MPI
  auto rs = Impl::rounds(*impl.comm, slices, n_slices);
  i64 at = offset;
  for (auto &r : rs) {
    MPI_Status st;
    if (r.type == MPI_DATATYPE_NULL || err) { // still a participant of the collective call
      err = MPI_File_read_at_all(impl.f, MPI_Offset(at), nullptr, 0, MPI_BYTE, &st) != MPI_SUCCESS || err;
    } else {
      err = MPI_File_read_at_all(impl.f, MPI_Offset(at), MPI_BOTTOM, 1, r.type, &st) != MPI_SUCCESS;
    }
    at += r.bytes;
  }
  Impl::free_rounds(rs);
#else
  if (!err) err = Impl::read_all(impl.fd, offset, slices, n_slices);
#endif
  return agree(*impl.comm, err);
}

int ParallelFile::write_at(const i64 offset, const FileSlice *slices, const int n_slices) {
  auto &impl = *impl_;
#ifdef SMESH_ENABLE_MPI
  return posix_write(impl.path, offset, slices, n_slices, false) ? SMESH_FAILURE : SMESH_SUCCESS;
#else
  return pwrite_all(impl.fd, offset, slices, n_slices) ? SMESH_FAILURE : SMESH_SUCCESS;
#endif
}

int ParallelFile::iwrite_at(const i64 offset, const FileSlice *slices, const int n_slices) {
  auto &impl = *impl_;
  if (wait() != SMESH_SUCCESS) return SMESH_FAILURE; // one write in flight at a time
  // A thread writes this rank's range through its own descriptor and syncs it. It makes no MPI
  // call, so it progresses whatever the MPI library and needs no MPI_THREAD_MULTIPLE.
  std::vector<FileSlice> mine(slices, slices + n_slices);
  impl.writer_err = 0;
  impl.writer = std::thread([&impl, offset, mine = std::move(mine)]() {
    impl.writer_err = posix_write(impl.path, offset, mine.data(), int(mine.size()), true);
  });
  return SMESH_SUCCESS; // errors are agreed at wait()
}

int ParallelFile::iwrite_at_all(const i64 offset, const FileSlice *slices, const int n_slices) {
  auto &impl = *impl_;
  if (wait() != SMESH_SUCCESS) return SMESH_FAILURE; // one write in flight at a time
#ifdef SMESH_ENABLE_MPI
  impl.pending_rounds = Impl::rounds(*impl.comm, slices, n_slices);
  impl.requests.assign(impl.pending_rounds.size(), MPI_REQUEST_NULL);
  i64 at = offset;
  for (size_t k = 0; k < impl.pending_rounds.size(); ++k) {
    auto &r = impl.pending_rounds[k];
    if (r.type == MPI_DATATYPE_NULL) {
      impl.pending_err =
          MPI_File_iwrite_at_all(impl.f, MPI_Offset(at), nullptr, 0, MPI_BYTE, &impl.requests[k]) != MPI_SUCCESS ||
          impl.pending_err;
    } else {
      impl.pending_err = MPI_File_iwrite_at_all(impl.f, MPI_Offset(at), MPI_BOTTOM, 1, r.type, &impl.requests[k]) !=
                             MPI_SUCCESS ||
                         impl.pending_err;
    }
    at += r.bytes;
  }
#else
  impl.pending_err = pwrite_all(impl.fd, offset, slices, n_slices);
#endif
  return SMESH_SUCCESS; // errors are agreed at wait()
}

int ParallelFile::wait() {
  auto &impl = *impl_;
  if (impl.writer.joinable()) impl.writer.join();
  int err = impl.writer_err || impl.pending_err;
#ifdef SMESH_ENABLE_MPI
  if (!impl.requests.empty()) {
    err = MPI_Waitall(int(impl.requests.size()), impl.requests.data(), MPI_STATUSES_IGNORE) != MPI_SUCCESS || err;
    impl.requests.clear();
  }
  Impl::free_rounds(impl.pending_rounds);
  impl.pending_rounds.clear();
#endif
  impl.writer_err = 0;
  impl.pending_err = 0;
  return agree(*impl.comm, err);
}

int ParallelFile::read_at(i64 offset, void *data, const i64 bytes) {
  auto &impl = *impl_;
  if (offset + bytes > size()) return SMESH_FAILURE;
#ifdef SMESH_ENABLE_MPI
  char *p = static_cast<char *>(data);
  for (i64 b = 0; b < bytes; b += kMaxPiece) {
    const int len = int(std::min(kMaxPiece, bytes - b));
    MPI_Status st;
    if (MPI_File_read_at(impl.f, MPI_Offset(offset + b), p + b, len, MPI_BYTE, &st) != MPI_SUCCESS) {
      return SMESH_FAILURE;
    }
    int got = 0;
    MPI_Get_count(&st, MPI_BYTE, &got);
    if (got != len) return SMESH_FAILURE;
  }
  return SMESH_SUCCESS;
#else
  const FileSlice s{data, bytes};
  return Impl::read_all(impl.fd, offset, &s, 1) ? SMESH_FAILURE : SMESH_SUCCESS;
#endif
}

i64 ParallelFile::size() const {
  auto &impl = *impl_;
#ifdef SMESH_ENABLE_MPI
  MPI_Offset s = 0;
  MPI_File_get_size(impl.f, &s);
  return i64(s);
#else
  struct stat st = {};
  return fstat(impl.fd, &st) == 0 ? i64(st.st_size) : i64(-1);
#endif
}

int ParallelFile::sync() {
  auto &impl = *impl_;
  int err = 0;
#ifdef SMESH_ENABLE_MPI
  err = MPI_File_sync(impl.f) != MPI_SUCCESS;
#else
  err = ::fsync(impl.fd) != 0;
#endif
  return agree(*impl.comm, err);
}

int ParallelFile::close() {
  auto &impl = *impl_;
  if (!impl.open) return SMESH_SUCCESS;
  int err = wait() != SMESH_SUCCESS;
#ifdef SMESH_ENABLE_MPI
  err = MPI_File_close(&impl.f) != MPI_SUCCESS || err;
#else
  err = ::close(impl.fd) != 0 || err;
  impl.fd = -1;
#endif
  impl.open = false;
  return agree(*impl.comm, err);
}

} // namespace smesh
