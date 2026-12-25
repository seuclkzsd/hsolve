// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Reads an .ldl file (docs/FORMATS.md section 6) with every structural check of that section and
// multiplies the factors out, for the tests of --export-certificate. Written from the document, not
// from src/factor/ldl_file.cpp. (tools/eval/check_claim.py is the same in Python.)
#pragma once

#include <stdlib.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "hsolve/sparse.hpp"

namespace hs::test {

struct LdlFile {
  using cplx = std::complex<double>;

  std::int64_t n = 0, blocks = 0, kind = 0, variables = 0, flags = 0, negatives = 0;
  double shift = 0.0;
  std::vector<std::int32_t> perm, first, rows;
  std::vector<double> scale, d;
  std::vector<cplx> e, l;
  std::vector<std::uint8_t> two;
  std::vector<std::int64_t> rowptr, valptr;
  std::string bytes;  ///< the file

  explicit LdlFile(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    require(static_cast<bool>(in), "cannot open " + path);
    bytes.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    require(bytes.size() >= 128 && bytes.compare(0, 8, "HSLDLT01") == 0, "no header");
    std::int64_t h[16];
    std::memcpy(h, bytes.data(), 128);
    n = h[1], blocks = h[2], kind = h[5], variables = h[6], flags = h[7], negatives = h[9];
    std::memcpy(&shift, &h[8], 8);
    require(n > 0 && blocks > 0 && blocks <= n && h[3] >= 0 && h[4] > 0, "impossible sizes");
    require((kind == 0 || kind == 2) && (variables == 0 || variables == 1) && (flags & ~1) == 0,
            "unknown kind");
    require(h[10] == static_cast<std::int64_t>(bytes.size()), "length");
    for (int i = 11; i < 16; ++i) require(h[i] == 0, "header words 11 to 15");
    std::size_t at = 128;
    segment(at, perm, n);
    segment(at, scale, n);
    segment(at, d, n);
    std::vector<double> pairs;
    segment(at, pairs, 2 * n);
    segment(at, two, n);
    segment(at, first, blocks + 1);
    segment(at, rowptr, blocks + 1);
    segment(at, valptr, blocks + 1);
    segment(at, rows, h[3]);
    for (std::int64_t k = 0; k < n; ++k) e.emplace_back(pairs[2 * k], pairs[2 * k + 1]);
    if (kind == 0) {
      std::vector<double> v;
      segment(at, v, h[4]);
      l.assign(v.begin(), v.end());
    } else {
      segment(at, l, h[4]);
    }
    require(at == bytes.size(), "bytes behind the last segment");

    std::vector<char> seen(static_cast<std::size_t>(n), 0);
    for (const std::int32_t v : perm)
      require(v >= 0 && v < n && !std::exchange(seen[v], 1), "perm");
    for (const double s : scale) require(std::isfinite(s) && s > 0, "scale");
    require(first[0] == 0 && first[blocks] == n && rowptr[0] == 0 && rowptr[blocks] == h[3] &&
                valptr[0] == 0 && valptr[blocks] == h[4],
            "block pointers");
    for (std::int64_t b = 0; b < blocks; ++b) {
      const std::int64_t w = first[b + 1] - first[b], below = rowptr[b + 1] - rowptr[b];
      require(w > 0 && below >= 0 && valptr[b + 1] - valptr[b] == (w + below) * w, "block sizes");
      for (std::int64_t r = rowptr[b]; r < rowptr[b + 1]; ++r)
        require(rows[r] < n && rows[r] >= (r == rowptr[b] ? first[b + 1] : rows[r - 1] + 1),
                "rows");
      for (std::int64_t i = 0; i < w; ++i) {
        const std::int64_t k = first[b] + i;
        require(two[k] <= 1 && (two[k] == 0 || (i + 1 < w && two[k + 1] == 0)), "2x2 pivots");
        require(two[k] == 1 || e[k] == 0.0, "e without a 2x2 pivot");
        for (std::int64_t j = i; j < w; ++j)
          require(at_l(b, i, j) == (i == j ? 1.0 : 0.0), "upper triangle");
        require(i == 0 || two[k - 1] == 0 || at_l(b, i, i - 1) == 0.0, "L inside a 2x2 pivot");
      }
    }
  }

  std::int64_t delayed_or_2x2() const { return std::count(two.begin(), two.end(), 1); }

  /// y = L D L^H x for x by pivot.
  std::vector<cplx> multiply(std::vector<cplx> x) const {
    const auto value = [&](cplx v) { return (flags & 1) != 0 ? std::conj(v) : v; };
    std::vector<cplx> y(static_cast<std::size_t>(n));
    for (std::int64_t b = 0; b < blocks; ++b)  // y = L^H x
      each(b, [&](std::int64_t row, std::int64_t col, cplx v) {
        y[col] += std::conj(value(v)) * x[row];
      });
    std::vector<cplx> z(static_cast<std::size_t>(n));
    for (std::int64_t k = 0; k < n; ++k) {
      z[k] += d[k] * y[k];
      if (two[k] == 0) continue;
      z[k + 1] += e[k] * y[k];
      z[k] += std::conj(e[k]) * y[k + 1];
    }
    std::fill(x.begin(), x.end(), 0.0);
    for (std::int64_t b = 0; b < blocks; ++b)
      each(b, [&](std::int64_t row, std::int64_t col, cplx v) { x[row] += value(v) * z[col]; });
    return x;
  }

  /// Negative eigenvalues of D (long double: the tests' pivots are not near the rounding level).
  std::int64_t negatives_of_d() const {
    std::int64_t count = 0;
    for (std::int64_t k = 0; k < n; ++k) {
      if (two[k] == 0) {
        count += d[k] < 0;
        continue;
      }
      const long double det =
          static_cast<long double>(d[k]) * d[k + 1] - std::norm(std::complex<long double>(e[k]));
      count += det < 0 ? 1 : (d[k] < 0 ? 2 : 0);
      ++k;
    }
    return count;
  }

 private:
  static void require(bool ok, const std::string& what) {
    if (!ok) throw std::runtime_error(".ldl file: " + what);
  }
  template <class V>
  void segment(std::size_t& at, std::vector<V>& v, std::int64_t count) {
    const std::size_t length = static_cast<std::size_t>(count) * sizeof(V);
    require(at + length <= bytes.size(), "a segment ends behind the file");
    v.resize(static_cast<std::size_t>(count));
    if (length > 0) std::memcpy(static_cast<void*>(v.data()), bytes.data() + at, length);
    at += length;
    for (; at % 64 != 0; ++at) require(at < bytes.size() && bytes[at] == '\0', "padding");
  }
  cplx at_l(std::int64_t b, std::int64_t i, std::int64_t j) const {
    return l[valptr[b] + i * (first[b + 1] - first[b]) + j];
  }
  template <class F>
  void each(std::int64_t b, F&& f) const {
    const std::int64_t w = first[b + 1] - first[b], below = rowptr[b + 1] - rowptr[b];
    for (std::int64_t i = 0; i < w + below; ++i)
      for (std::int64_t j = 0; j < w; ++j)
        f(i < w ? first[b] + i : rows[rowptr[b] + i - w], first[b] + j, at_l(b, i, j));
  }
};

/// A new directory, removed at the end. /dev/shm: the mapped way of writing (ParallelFile).
class TempDir {
 public:
  explicit TempDir(const char* root = nullptr) {
    namespace fs = std::filesystem;
    std::string pattern =
        (root != nullptr ? fs::path(root) : fs::temp_directory_path()) / "hsolve-export-XXXXXX";
    if (::mkdtemp(pattern.data()) == nullptr) throw std::runtime_error("mkdtemp " + pattern);
    path_ = pattern;
  }
  ~TempDir() {
    std::error_code ec;
    std::filesystem::remove_all(path_, ec);
  }
  TempDir(const TempDir&) = delete;
  TempDir& operator=(const TempDir&) = delete;
  std::string file(const std::string& name) const { return path_ / name; }
  const std::filesystem::path& path() const { return path_; }

 private:
  std::filesystem::path path_;
};

template <class T>
std::vector<std::complex<double>> times(const CsrMatrix<T>& m,
                                        const std::vector<std::complex<double>>& x) {
  std::vector<std::complex<double>> y(x.size());
  for (index_t i = 0; i < m.nrows; ++i)
    for (index_t p = m.rowptr[i]; p < m.rowptr[i + 1]; ++p) y[i] += m.values[p] * x[m.colind[p]];
  return y;
}

inline double norm(const std::vector<std::complex<double>>& x) {
  double s = 0;
  for (const auto& v : x) s += std::norm(v);
  return std::sqrt(s);
}

/// ||(P S K S P^T - L D L^T) x|| / ||L D L^T x|| for random x, K the caller's matrix; variables of
/// the real form are read as docs/FORMATS.md says: i < m the real part of unknown i, m + i its
/// imaginary part.
template <class T>
double defect(const LdlFile& f, const CsrMatrix<T>& k) {
  using cplx = std::complex<double>;
  std::mt19937_64 rng(7);
  std::normal_distribution<double> gauss;
  double worst = 0;
  const std::size_t n = static_cast<std::size_t>(f.n), m = static_cast<std::size_t>(k.nrows);
  if (n != (f.variables == 1 ? 2 * m : m))
    throw std::runtime_error("ldl file: another order than the matrix");
  for (int trial = 0; trial < 3; ++trial) {
    std::vector<cplx> x(n), scaled(n), image(n);
    for (cplx& v : x) v = gauss(rng);
    for (std::size_t j = 0; j < n; ++j) scaled[f.perm[j]] = f.scale[f.perm[j]] * x[j];
    if (f.variables == 1) {
      std::vector<cplx> u(m);
      for (std::size_t i = 0; i < m; ++i) u[i] = cplx(scaled[i].real(), scaled[m + i].real());
      u = times(k, u);
      for (std::size_t i = 0; i < m; ++i) image[i] = u[i].real(), image[m + i] = u[i].imag();
    } else {
      image = times(k, scaled);
    }
    std::vector<cplx> y = f.multiply(x);
    const double size = norm(y);
    for (std::size_t j = 0; j < n; ++j) y[j] -= f.scale[f.perm[j]] * image[f.perm[j]];
    worst = std::max(worst, norm(y) / size);
  }
  return worst;
}

}  // namespace hs::test
