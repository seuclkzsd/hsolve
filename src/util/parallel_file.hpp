// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// A new file of known size that several threads fill at once, piece by piece, in any order
// (module-internal; the factor files of --export-certificate).
//
// Two ways to write, chosen from the file system (16 threads, 456 MB, Linux 3.10, seconds):
//                         tmpfs   xfs (page cache)   GPFS (100 MB)
//   pwrite from a buffer  0.17    0.24               0.14 .. 0.45
//   fallocate + mmap      0.11    0.80               3.2 .. 4.2
// A tmpfs serializes the writes to one file, a mapping does not; elsewhere faults on a mapping of a
// file are the slow part. Both reserve before they write, so that a full disk is an error code and
// never the SIGBUS of a mapping without space behind it.
#pragma once

#include <atomic>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <new>
#include <string>

namespace hs::util {

/// Whether `path` is on a tmpfs: what is written there occupies memory.
bool on_tmpfs(const std::string& path);

class ParallelFile {
 public:
  /// Creates `path`, which must not exist (O_EXCL), for `size` bytes. Throws Io.
  ParallelFile(const std::string& path, std::uint64_t size);
  /// Without a successful close() the file is removed.
  ~ParallelFile();
  ParallelFile(const ParallelFile&) = delete;
  ParallelFile& operator=(const ParallelFile&) = delete;

  /// Writes bytes [offset, offset + bytes): fill(char* out) stores all of them to out. Safe from
  /// several threads for disjoint pieces, also inside a parallel region: it never throws, an error
  /// is kept for close() and ends all later writing. Pieces of about 1 MB are best.
  template <class Fill>
  void write(std::uint64_t offset, std::size_t bytes, Fill&& fill) {
    if (bytes == 0 || error_.load(std::memory_order_relaxed) != 0) return;
    if (map_ != nullptr) {
      if (reserve(offset, bytes)) fill(map_ + offset);
      return;
    }
    const std::unique_ptr<char[]> buffer(new (std::nothrow) char[bytes]);
    if (!buffer) return fail(ENOMEM);
    fill(buffer.get());
    put(offset, bytes, buffer.get());
  }
  /// Every byte written so far; throws Io with the first error (the file is then removed).
  void close();
  std::uint64_t size() const { return size_; }

 private:
  bool reserve(std::uint64_t offset, std::size_t bytes);
  void put(std::uint64_t offset, std::size_t bytes, const char* data);
  void fail(int error);
  void release();

  std::string path_;
  std::uint64_t size_;
  int fd_ = -1;
  char* map_ = nullptr;  ///< the mapping of a tmpfs file; nullptr: pwrite
  std::atomic<int> error_{0};
  bool complete_ = false;
};

}  // namespace hs::util
