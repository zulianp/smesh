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
/// ranges: MPI-IO in a build with MPI, POSIX pwrite/pread without. open, close, sync and the
/// *_all calls are collective, and their result is agreed over the ranks: every rank sees the
/// same success or failure. Each *_all call moves this rank's slices without a packing copy: an
/// hindexed datatype over them, in collective rounds of at most 1 GiB per rank (no 2 GiB limit),
/// and a rank may pass no slices.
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

  /// This rank's slices written in the background from offset, complete (and synced) at wait():
  /// the slices must stay unchanged until then. Not collective in itself (a thread of this rank
  /// writes with POSIX I/O, so it overlaps with or without MPI); wait() is collective.
  int iwrite_at_all(i64 offset, const FileSlice *slices, int n_slices);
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
