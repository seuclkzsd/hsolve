// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Small pencils whose eigenvalues and eigenvectors are known without a rounding error.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <random>
#include <utility>
#include <vector>

#include "hsolve/dense.hpp"
#include "hsolve/sparse.hpp"
#include "hsolve/types.hpp"
#include "linalg/blas_lapack.hpp"
#include "support/fixtures.hpp"

namespace hs::test {

class Random {
 public:
  explicit Random(unsigned seed) : gen_(seed) {}
  int below(int m) { return static_cast<int>(gen_() % static_cast<unsigned>(m)); }
  double real() { return static_cast<double>(gen_() >> 11) * 0x1p-53; }

 private:
  std::mt19937_64 gen_;
};

/// A = W^H diag(lam) W, B = W^H W, no entry rounded: W = I + integers in chains of `chain` rows,
/// its rows and columns then scaled by powers of two up to 2^spread. x = W^-1 in the order of lam.
template <class T>
struct Exact {
  CsrMatrix<T> a, b;
  std::vector<double> lam;
  DenseMatrix<T> x;

  static std::size_t at(index_t i) { return static_cast<std::size_t>(i); }

  Exact(std::vector<double> values, int chain, int spread, Random& r) : lam(std::move(values)) {
    const auto n = static_cast<index_t>(lam.size());
    std::vector<T> w(lam.size() + 1, T(0));
    std::vector<double> d(lam.size(), 1.0);
    for (index_t i = 1; i < n; ++i) {
      if (i % chain == 0) continue;
      const double re = r.below(2) == 0 ? 1.0 : -1.0;
      if constexpr (is_complex_v<T>)
        w[at(i)] = T(re, r.below(3) - 1);
      else
        w[at(i)] = re;
    }
    for (double& v : d) v = std::ldexp(1.0, r.below(spread + 1));
    std::vector<index_t> row, col;
    std::vector<T> va, vb;
    const auto put = [&](index_t i, index_t j, T u, T v) {
      const T f(d[at(i)] * d[at(j)]);
      row.push_back(i), col.push_back(j), va.push_back(u * f), vb.push_back(v * f);
    };
    for (index_t i = 0; i < n; ++i) {
      const double next = i + 1 < n ? std::norm(w[at(i + 1)]) : 0.0;
      put(i, i, T(lam[at(i)] + (next > 0.0 ? next * lam[at(i + 1)] : 0.0)), T(1.0 + next));
      if (w[at(i)] == T(0)) continue;
      put(i, i - 1, w[at(i)] * lam[at(i)], w[at(i)]);
      put(i - 1, i, conj_if(w[at(i)]) * lam[at(i)], conj_if(w[at(i)]));
    }
    x.resize(n, n);
    for (index_t j = 0; j < n; ++j) {
      T value(1);
      x(j, j) = T(1.0 / d[at(j)]);
      for (index_t i = j + 1; i < n && w[at(i)] != T(0); ++i) {
        value *= -w[at(i)];
        x(i, j) = value * T(1.0 / d[at(i)]);
      }
    }
    a = csr_from_coo<T>(n, n, row, col, va);
    b = csr_from_coo<T>(n, n, row, col, vb);
  }
  index_t below(double s) const {
    return std::count_if(lam.begin(), lam.end(), [&](double l) { return l < s; });
  }
  /// The least eigenvalue of diag(B)^-1/2 B diag(B)^-1/2.
  double least() const {
    using lapack::fint;
    DenseMatrix<T> s = to_dense(b);
    std::vector<double> root(lam.size());
    for (index_t i = 0; i < s.rows(); ++i) root[at(i)] = std::sqrt(std::real(s(i, i)));
    for (index_t j = 0; j < s.cols(); ++j)
      for (index_t i = 0; i < s.rows(); ++i) s(i, j) *= T(1.0 / (root[at(i)] * root[at(j)]));
    std::vector<double> value(lam.size());
    lapack::heev('N', 'L', static_cast<fint>(s.rows()), s.data(), static_cast<fint>(s.rows()),
                 value.data());
    return value.front();
  }
};

}  // namespace hs::test
