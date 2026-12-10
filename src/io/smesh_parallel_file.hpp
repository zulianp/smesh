#ifndef SMESH_PARALLEL_FILE_HPP
#define SMESH_PARALLEL_FILE_HPP

#include "smesh_communicator.hpp"
#include "smesh_path.hpp"
#include "smesh_types.hpp"

#include <memory>

namespace smesh {

/// A range of this rank's memory in a parallel write or read.
struct FileSlice {
  void *data;
  i64 bytes;
};

/// One file shared by the ranks of a communicator, each rank writing or reading its own byte
/// ranges, two ways:
///   *_at_all  collective MPI-IO (POSIX without MPI): this rank's slices without a packing copy, an
///             hindexed datatype over them in rounds of at most 1 GiB per rank (no 2 GiB limit);
///             a rank may pass no slices
///   *_at      this rank alone, POSIX I/O through a descriptor of its own (not collective)
/// open, close, sync, wait and the *_all calls are collective, and their result is agreed over the
/// ranks: every rank sees the same success or failure.
class ParallelFile {
public:
  enum Mode { READ = 0, WRITE = 1 }; ///< WRITE creates the file or truncates it

  /// Null on every rank when the file cannot be opened on some rank.
  static std::shared_ptr<ParallelFile> open(const std::shared_ptr<Communicator> &comm, const Path &path,
                                            Mode mode);
  ~ParallelFile(); ///< Closes the file if still open (collective)

  /// This rank's slices, back to back in the file from offset.
  int write_at_all(i64 offset, const FileSlice *slices, int n_slices);
  int read_at_all(i64 offset, const FileSlice *slices, int n_slices);
  int write_at(i64 offset, const FileSlice *slices, int n_slices);

  /// Started now, complete at wait() (collective): the slices must stay unchanged until then. One
  /// write in flight at a time.
  ///   iwrite_at_all  nonblocking collective MPI-IO: overlaps where the MPI library moves it in the
  ///                  background (Open MPI's OMPIO); ROMIO (MPICH, Cray MPICH) moves it only in
  ///                  wait(). Without MPI it completes here.
  ///   iwrite_at      a thread of this rank writes and syncs with POSIX I/O, no MPI calls: overlaps
  ///                  with any MPI library and without MPI.
  int iwrite_at_all(i64 offset, const FileSlice *slices, int n_slices);
  int iwrite_at(i64 offset, const FileSlice *slices, int n_slices);
  int wait();

  /// This rank alone reads bytes at offset (not collective).
  int read_at(i64 offset, void *data, i64 bytes);

  i64 size() const; ///< The file's size in bytes
  int sync();       ///< Written data reaches the storage
  int close();

private:
  ParallelFile();
  class Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace smesh

#endif // SMESH_PARALLEL_FILE_HPP
