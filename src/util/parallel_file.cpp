// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
#include "util/parallel_file.hpp"

#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cstring>

#if defined(__linux__)
#include <sys/vfs.h>
#endif

#include "hsolve/error.hpp"

namespace hs::util {

namespace {

constexpr std::uint64_t kPage = 4096;

}  // namespace

bool on_tmpfs(const std::string& path) {
#if defined(__linux__)
  struct statfs s;
  return ::statfs(path.c_str(), &s) == 0 && s.f_type == 0x01021994;  // TMPFS_MAGIC of linux/magic.h
#else
  static_cast<void>(path);
  return false;
#endif
}

ParallelFile::ParallelFile(const std::string& path, std::uint64_t size) : path_(path), size_(size) {
  fd_ = ::open(path.c_str(), O_RDWR | O_CREAT | O_EXCL | O_CLOEXEC, 0666);
  if (fd_ < 0) HS_THROW(Io, "cannot create " << path << ": " << std::strerror(errno));
#if defined(__linux__)
  if (size > 0 && on_tmpfs(path) && ::ftruncate(fd_, static_cast<off_t>(size)) == 0) {
    void* m = ::mmap(nullptr, size, PROT_READ | PROT_WRITE, MAP_SHARED, fd_, 0);
    if (m != MAP_FAILED) map_ = static_cast<char*>(m);
  }
#endif
}

ParallelFile::~ParallelFile() {
  release();
  if (!complete_) ::unlink(path_.c_str());
}

void ParallelFile::release() {
  if (map_ != nullptr) ::munmap(map_, size_);
  map_ = nullptr;
  if (fd_ >= 0 && ::close(fd_) != 0) fail(errno);  // a network file system reports late here
  fd_ = -1;
}

void ParallelFile::fail(int error) {
  int none = 0;
  error_.compare_exchange_strong(none, error);
}

// Space for the pages of a piece of the mapping (whole pages: two pieces may share one, a second
// reservation of a page changes nothing).
bool ParallelFile::reserve(std::uint64_t offset, std::size_t bytes) {
#if defined(__linux__)
  const std::uint64_t begin = offset / kPage * kPage;
  int rc = 0;
  do {
    rc = ::fallocate(fd_, 0, static_cast<off_t>(begin), static_cast<off_t>(offset + bytes - begin));
  } while (rc != 0 && errno == EINTR);
  if (rc != 0) fail(errno);
  return rc == 0;
#else
  static_cast<void>(offset);
  static_cast<void>(bytes);
  return false;
#endif
}

void ParallelFile::put(std::uint64_t offset, std::size_t bytes, const char* data) {
  while (bytes > 0) {
    const ssize_t done = ::pwrite(fd_, data, bytes, static_cast<off_t>(offset));
    if (done < 0 && errno == EINTR) continue;
    if (done <= 0) return fail(done < 0 ? errno : EIO);
    offset += static_cast<std::uint64_t>(done);
    data += done;
    bytes -= static_cast<std::size_t>(done);
  }
}

void ParallelFile::close() {
  release();
  const int error = error_.load();
  if (error != 0) HS_THROW(Io, "cannot write " << path_ << ": " << std::strerror(error));
  complete_ = true;
}

}  // namespace hs::util
