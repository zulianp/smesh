#include "smesh_parallel_file.hpp"

#include "smesh_base.hpp"

#include <algorithm>
#include <cerrno>
#include <climits>
#include <vector>

#ifdef SMESH_ENABLE_MPI
#include <mpi.h>
#else
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace smesh {

namespace {

/// Largest piece one block of a datatype (an int count of bytes) carries.
constexpr i64 kMaxPiece = i64(1) << 30;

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
  MPI_Request request{MPI_REQUEST_NULL};
  MPI_Datatype pending{MPI_DATATYPE_NULL};
  int pending_err{0};

  /// One hindexed datatype over this rank's slices (addresses from MPI_BOTTOM), each slice split
  /// into pieces of at most kMaxPiece bytes. MPI_DATATYPE_NULL for no bytes.
  static MPI_Datatype slices_type(const FileSlice *slices, const int n) {
    std::vector<int> lengths;
    std::vector<MPI_Aint> displs;
    for (int s = 0; s < n; ++s) {
      for (i64 b = 0; b < slices[s].bytes; b += kMaxPiece) {
        MPI_Aint a;
        MPI_Get_address(static_cast<char *>(slices[s].data) + b, &a);
        lengths.push_back(int(std::min(kMaxPiece, slices[s].bytes - b)));
        displs.push_back(a);
      }
    }
    if (lengths.empty()) return MPI_DATATYPE_NULL;
    MPI_Datatype t;
    MPI_Type_create_hindexed(int(lengths.size()), lengths.data(), displs.data(), MPI_BYTE, &t);
    MPI_Type_commit(&t);
    return t;
  }
#else
  int fd{-1};
  int pending_err{0};

  static int write_all(const int fd, i64 offset, const FileSlice *slices, const int n) {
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
  MPI_Datatype t = Impl::slices_type(slices, n_slices);
  MPI_Status st;
  if (t == MPI_DATATYPE_NULL) {
    err = MPI_File_write_at_all(impl.f, MPI_Offset(offset), nullptr, 0, MPI_BYTE, &st) != MPI_SUCCESS;
  } else {
    err = MPI_File_write_at_all(impl.f, MPI_Offset(offset), MPI_BOTTOM, 1, t, &st) != MPI_SUCCESS;
    MPI_Type_free(&t);
  }
#else
  err = Impl::write_all(impl.fd, offset, slices, n_slices);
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
  MPI_Datatype t = Impl::slices_type(slices, n_slices);
  MPI_Status st;
  if (t == MPI_DATATYPE_NULL || err) { // still a participant of the collective call
    err = MPI_File_read_at_all(impl.f, MPI_Offset(offset), nullptr, 0, MPI_BYTE, &st) != MPI_SUCCESS || err;
  } else {
    err = MPI_File_read_at_all(impl.f, MPI_Offset(offset), MPI_BOTTOM, 1, t, &st) != MPI_SUCCESS;
  }
  if (t != MPI_DATATYPE_NULL) MPI_Type_free(&t);
#else
  if (!err) err = Impl::read_all(impl.fd, offset, slices, n_slices);
#endif
  return agree(*impl.comm, err);
}

int ParallelFile::iwrite_at_all(const i64 offset, const FileSlice *slices, const int n_slices) {
  auto &impl = *impl_;
  if (wait() != SMESH_SUCCESS) return SMESH_FAILURE; // one request in flight at a time
#ifdef SMESH_ENABLE_MPI
  impl.pending = Impl::slices_type(slices, n_slices);
  if (impl.pending == MPI_DATATYPE_NULL) {
    impl.pending_err =
        MPI_File_iwrite_at_all(impl.f, MPI_Offset(offset), nullptr, 0, MPI_BYTE, &impl.request) != MPI_SUCCESS;
  } else {
    impl.pending_err = MPI_File_iwrite_at_all(impl.f, MPI_Offset(offset), MPI_BOTTOM, 1, impl.pending,
                                              &impl.request) != MPI_SUCCESS;
  }
#else
  impl.pending_err = Impl::write_all(impl.fd, offset, slices, n_slices);
#endif
  return SMESH_SUCCESS; // errors are agreed at wait()
}

int ParallelFile::wait() {
  auto &impl = *impl_;
  int err = impl.pending_err;
#ifdef SMESH_ENABLE_MPI
  if (impl.request != MPI_REQUEST_NULL) {
    MPI_Status st;
    err = MPI_Wait(&impl.request, &st) != MPI_SUCCESS || err;
  }
  if (impl.pending != MPI_DATATYPE_NULL) MPI_Type_free(&impl.pending);
#endif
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
