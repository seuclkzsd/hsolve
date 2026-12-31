// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Column-major dense matrix with 64-byte aligned storage (ld == rows).
// Used for Krylov bases, eigenvector blocks and small projected problems. Never used to
// hold a densified copy of a sparse input matrix (see docs/DESIGN.md §5).
#pragma once

#include <algorithm>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <new>
#include <utility>
#include <type_traits>
#include <vector>

#include "hsolve/error.hpp"
#include "hsolve/types.hpp"

namespace hs {

template <class T, std::size_t Alignment = 64>
struct AlignedAllocator {
  using value_type = T;
  AlignedAllocator() noexcept = default;
  template <class U>
  AlignedAllocator(const AlignedAllocator<U, Alignment>&) noexcept {}
  template <class U>
  struct rebind {
    using other = AlignedAllocator<U, Alignment>;
  };

  T* allocate(std::size_t n) {
    if (n == 0) return nullptr;
    std::size_t bytes = ((n * sizeof(T) + Alignment - 1) / Alignment) * Alignment;
    void* p = std::aligned_alloc(Alignment, bytes);
    if (!p) throw std::bad_alloc();
    return static_cast<T*>(p);
  }
  void deallocate(T* p, std::size_t) noexcept { std::free(p); }

  template <class U>
  bool operator==(const AlignedAllocator<U, Alignment>&) const noexcept {
    return true;
  }
  template <class U>
  bool operator!=(const AlignedAllocator<U, Alignment>&) const noexcept {
    return false;
  }
};

template <class T>
using aligned_vector = std::vector<T, AlignedAllocator<T>>;

namespace detail {
template <class T>
inline constexpr bool is_complex_scalar = std::is_same_v<T, std::complex<double>> || std::is_same_v<T, std::complex<float>>;

// Only DenseMatrix's large parallel initialization uses no-argument construction.
// Default-initialization starts each object's lifetime without clearing arithmetic
// scalars. A std::complex of a floating-point type begins its life with the memory (it is
// trivially copyable and destructible), so its clearing constructor is not run either: resize()
// writes every element before it returns.
// Construction from values, copies, and the public aligned_vector keep their semantics.
template <class T>
struct DenseAllocator : AlignedAllocator<T> {
  DenseAllocator() noexcept = default;
  template <class U>
  DenseAllocator(const DenseAllocator<U>&) noexcept {}
  template <class U>
  struct rebind { using other = DenseAllocator<U>; };
  template <class U>
  void construct(U* p) {
    if constexpr (!is_complex_scalar<U>) ::new (static_cast<void*>(p)) U;
  }
  template <class U, class... Args>
  void construct(U* p, Args&&... args) {
    ::new (static_cast<void*>(p)) U(std::forward<Args>(args)...);
  }
};
}  // namespace detail

template <class T>
class DenseMatrix {
 public:
  DenseMatrix() = default;
  /// Zero-initialised rows x cols matrix.
  DenseMatrix(index_t rows, index_t cols) { resize(rows, cols); }
  DenseMatrix(const DenseMatrix&) = default;
  DenseMatrix& operator=(const DenseMatrix&) = default;
  /// A matrix that was moved from is empty, 0 x 0, as its storage is.
  DenseMatrix(DenseMatrix&& other) noexcept
      : rows_(std::exchange(other.rows_, 0)),
        cols_(std::exchange(other.cols_, 0)),
        buf_(std::move(other.buf_)) {}
  DenseMatrix& operator=(DenseMatrix&& other) noexcept {
    if (this == &other) return *this;
    rows_ = std::exchange(other.rows_, 0);
    cols_ = std::exchange(other.cols_, 0);
    buf_ = std::move(other.buf_);
    return *this;
  }
  ~DenseMatrix() = default;

  index_t rows() const noexcept { return rows_; }
  index_t cols() const noexcept { return cols_; }
  index_t ld() const noexcept { return rows_; }
  bool empty() const noexcept { return rows_ == 0 || cols_ == 0; }

  T* data() noexcept { return buf_.data(); }
  const T* data() const noexcept { return buf_.data(); }
  T* col(index_t j) noexcept { return buf_.data() + j * rows_; }
  const T* col(index_t j) const noexcept { return buf_.data() + j * rows_; }

  T& operator()(index_t i, index_t j) noexcept { return buf_[static_cast<std::size_t>(i + j * rows_)]; }
  const T& operator()(index_t i, index_t j) const noexcept {
    return buf_[static_cast<std::size_t>(i + j * rows_)];
  }

  /// Reshape to rows x cols, zero-filled (previous contents are discarded).
  void resize(index_t rows, index_t cols) {
    if (rows < 0 || cols < 0) HS_THROW(InvalidInput, "DenseMatrix: negative size " << rows << "x" << cols);
    rows_ = rows;
    cols_ = cols;
    const auto count = static_cast<std::size_t>(rows * cols);
    if constexpr ((std::is_arithmetic_v<T> && !std::is_same_v<T, bool>) || detail::is_complex_scalar<T>) {
      // Assign each 2 MiB address region to one worker, avoiding concurrent first
      // faults on the same transparent huge page. Small matrices keep the serial
      // path. Every element is initialized before resize returns.
      constexpr std::size_t bytes = 2 * 1024 * 1024;
      if (count >= 2 * bytes / sizeof(T)) {
        buf_.clear();
        buf_.resize(count);
        T* data = buf_.data();
        const std::size_t first = (bytes - reinterpret_cast<std::uintptr_t>(data) % bytes) / sizeof(T);
        const std::size_t step = bytes / sizeof(T);
        const std::size_t blocks = 1 + (count > first ? (count - first + step - 1) / step : 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::size_t block = 0; block < blocks; ++block) {
          const std::size_t begin = block == 0 ? 0 : first + (block - 1) * step;
          const std::size_t end = std::min(count, block == 0 ? first : begin + step);
          std::fill(data + begin, data + end, T(0));
        }
        return;
      }
    }
    buf_.assign(count, T(0));
  }

  /// Change the number of columns keeping the leading min(cols, old cols) columns.
  void resize_cols(index_t cols) {
    if (cols < 0) HS_THROW(InvalidInput, "DenseMatrix: negative cols " << cols);
    buf_.resize(static_cast<std::size_t>(rows_ * cols), T(0));
    cols_ = cols;
  }

  void set_zero() { std::fill(buf_.begin(), buf_.end(), T(0)); }

 private:
  index_t rows_ = 0;
  index_t cols_ = 0;
  std::vector<T, detail::DenseAllocator<T>> buf_;
};

}  // namespace hs
