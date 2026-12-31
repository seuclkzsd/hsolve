// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Smoke tests for the P0 foundation: DenseMatrix, error helpers and the LAPACK wrappers.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <vector>

#include "hsolve/dense.hpp"
#include "hsolve/error.hpp"
#include "linalg/blas_lapack.hpp"
#include "linalg/dense_ops.hpp"

namespace {

TEST(LinalgDenseMatrix, ShapeAndAlignment) {
  hs::DenseMatrix<double> m(5, 3);
  EXPECT_EQ(m.rows(), 5);
  EXPECT_EQ(m.cols(), 3);
  EXPECT_EQ(reinterpret_cast<std::uintptr_t>(m.data()) % 64, 0u);
  m(4, 2) = 7.0;
  EXPECT_EQ(m.col(2)[4], 7.0);
  m.resize_cols(5);
  EXPECT_EQ(m(4, 2), 7.0);
  EXPECT_EQ(m(0, 4), 0.0);
}

TEST(LinalgDenseMatrix, LargeResetPreservesCopyAndColumnGrowth) {
  // Cross several 2 MiB regions; neither dimension aligns with a region boundary.
  constexpr hs::index_t rows = 1025, cols = 769;
  hs::DenseMatrix<double> m(rows, cols);
  const auto count = rows * cols;
  EXPECT_TRUE(std::all_of(m.data(), m.data() + count, [](double x) { return x == 0.0; }));
  for (hs::index_t i = 0; i < count; ++i) m.data()[i] = 1.0 + double(i % 97);
  auto copy = m;
  EXPECT_TRUE(std::equal(m.data(), m.data() + count, copy.data()));
  auto moved = std::move(copy);
  moved.resize_cols(cols + 17);
  EXPECT_TRUE(std::equal(m.data(), m.data() + count, moved.data()));
  EXPECT_TRUE(std::all_of(moved.data() + count, moved.data() + rows * (cols + 17),
                          [](double x) { return x == 0.0; }));
  // Reuse a larger capacity while reshaping: every previous value must be cleared.
  moved.resize(cols, rows);
  EXPECT_TRUE(std::all_of(moved.data(), moved.data() + count, [](double x) { return x == 0.0; }));
  EXPECT_EQ(m(rows - 1, cols - 1), 1.0 + double((count - 1) % 97));
  hs::DenseMatrix<hs::cplx> complex(rows, cols);
  EXPECT_TRUE(std::all_of(complex.data(), complex.data() + count,
                          [](hs::cplx z) { return z == hs::cplx(0); }));
  hs::aligned_vector<double> normal(1000);
  EXPECT_TRUE(std::all_of(normal.begin(), normal.end(), [](double x) { return x == 0.0; }));
}

// Its storage is gone: whoever asks for its columns must hear that there are none.
TEST(LinalgDenseMatrix, WhatWasMovedFromIsEmpty) {
  hs::DenseMatrix<double> m(5, 3);
  m(4, 2) = 7.0;
  hs::DenseMatrix<double> taken = std::move(m);
  EXPECT_EQ(m.rows(), 0);  // NOLINT(bugprone-use-after-move)
  EXPECT_EQ(m.cols(), 0);
  EXPECT_EQ(taken.cols(), 3);
  EXPECT_EQ(taken(4, 2), 7.0);
  hs::DenseMatrix<double> assigned(2, 2);
  assigned = std::move(taken);
  EXPECT_TRUE(taken.empty() && taken.rows() == 0 && taken.cols() == 0);
  EXPECT_EQ(assigned.rows(), 5);
  EXPECT_EQ(assigned(4, 2), 7.0);
  hs::DenseMatrix<double>& same = assigned;
  assigned = std::move(same);
  EXPECT_EQ(assigned.cols(), 3);
  EXPECT_EQ(assigned(4, 2), 7.0);
  taken.resize(4, 2);  // and may be used again
  EXPECT_EQ(taken(3, 1), 0.0);
}

TEST(UtilError, ThrowMacroCarriesCode) {
  try {
    HS_THROW(InvalidInput, "n=" << 3);
    FAIL();
  } catch (const hs::Error& e) {
    EXPECT_EQ(e.code(), hs::Error::Code::InvalidInput);
    EXPECT_STREQ(e.what(), "n=3");
  }
}

TEST(LinalgLapack, HeevTridiagonalLaplacian) {
  // 1-D Laplacian tridiag(-1, 2, -1): eigenvalues 2 - 2 cos(k pi / (n + 1)).
  const int n = 8;
  hs::DenseMatrix<double> a(n, n);
  for (int i = 0; i < n; ++i) {
    a(i, i) = 2.0;
    if (i + 1 < n) a(i, i + 1) = a(i + 1, i) = -1.0;
  }
  std::vector<double> w(n);
  hs::lapack::heev('V', 'U', n, a.data(), n, w.data());
  for (int k = 1; k <= n; ++k) {
    EXPECT_NEAR(w[k - 1], 2.0 - 2.0 * std::cos(k * M_PI / (n + 1)), 1e-13);
  }
}

/// Largest entry of |A S - S diag(w)| and of |S^H S - I|, and whether w ascends.
template <class T>
void expect_eigenpairs(const hs::DenseMatrix<T>& a, const hs::DenseMatrix<T>& s,
                       const std::vector<double>& w, double scale) {
  const hs::index_t n = a.rows();
  hs::DenseMatrix<T> as(n, n), g(n, n);
  const int nn = static_cast<int>(n);
  hs::lapack::gemm('N', 'N', nn, nn, nn, T(1), a.data(), nn, s.data(), nn, T(0), as.data(), nn);
  hs::lapack::gemm('C', 'N', nn, nn, nn, T(1), s.data(), nn, s.data(), nn, T(0), g.data(), nn);
  double residual = 0.0, orth = 0.0;
  for (hs::index_t j = 0; j < n; ++j)
    for (hs::index_t i = 0; i < n; ++i) {
      residual = std::max(residual, std::abs(as(i, j) - s(i, j) * w[static_cast<std::size_t>(j)]));
      orth = std::max(orth, std::abs(g(i, j) - T(i == j ? 1.0 : 0.0)));
    }
  EXPECT_LE(residual, 1e-13 * scale) << "n = " << n;
  EXPECT_LE(orth, 1e-13) << "n = " << n;
  EXPECT_TRUE(std::is_sorted(w.begin(), w.end())) << "n = " << n;
}

template <class T>
void divide_and_conquer_matches_ql() {
  // Orders on both sides of the crossover, both triangles, clustered and exactly multiple
  // eigenvalues (deflation inside divide and conquer), a zero matrix, and the empty one.
  EXPECT_NO_THROW(hs::lapack::heevd('L', 0, static_cast<T*>(nullptr), 1, nullptr));
  using hs::lapack::kHeevdMinOrder;
  for (const int n : {1, 2, 3, kHeevdMinOrder, kHeevdMinOrder + 1, 60, 130}) {
    for (const int kind : {0, 1, 2}) {  // random, rank n / 3 plus identity, zero
      hs::DenseMatrix<T> x(n, n), a(n, n);
      a.set_zero();
      for (int j = 0; j < n; ++j)
        hs::linalg::fill_random(x.col(j), n, 5, static_cast<std::uint64_t>(j));
      if (kind == 0) {
        for (int j = 0; j < n; ++j)
          for (int i = 0; i <= j; ++i) {
            a(i, j) = i == j ? T(std::real(x(i, j))) : x(i, j);
            a(j, i) = hs::conj_if(a(i, j));
          }
      } else if (kind == 1) {
        hs::lapack::gemm('N', 'C', n, n, n / 3, T(1), x.data(), n, x.data(), n, T(0), a.data(), n);
        for (int j = 0; j < n; ++j) {
          a(j, j) = T(std::real(a(j, j)) + 1.0);
          for (int i = 0; i < j; ++i) a(j, i) = hs::conj_if(a(i, j));
        }
      }
      for (const char uplo : {'L', 'U'}) {
        hs::DenseMatrix<T> s = a, q = a;
        std::vector<double> w(static_cast<std::size_t>(n)), v(static_cast<std::size_t>(n));
        hs::lapack::heevd(uplo, n, s.data(), n, w.data());
        hs::lapack::heev('V', uplo, n, q.data(), n, v.data());
        const double scale = std::max({1.0, std::abs(v.front()), std::abs(v.back())});
        expect_eigenpairs<T>(a, s, w, scale);
        for (int i = 0; i < n; ++i) {
          EXPECT_NEAR(w[i], v[i], 1e-13 * scale) << "n = " << n << " kind " << kind;
          if (n <= kHeevdMinOrder) {
            EXPECT_EQ(w[i], v[i]);
            EXPECT_EQ(s(i, n - 1), q(i, n - 1));
          }
        }
      }
    }
  }
}

template <class T>
void divide_and_conquer_ends_on_non_finite_input() {
  // A NaN or an infinity never passes for a result: the call ends with an error or non-finite
  // eigenvalues.
  for (const double bad :
       {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
    for (const int n : {40, 130}) {
      hs::DenseMatrix<T> a(n, n);
      a.set_zero();
      for (int j = 0; j < n; ++j) a(j, j) = T(j + 1.0);
      a(n / 2, n / 3) = a(n / 3, n / 2) = T(bad);
      std::vector<double> w(static_cast<std::size_t>(n), 0.0);
      try {
        hs::lapack::heevd('L', n, a.data(), n, w.data());
        EXPECT_FALSE(std::all_of(w.begin(), w.end(), [](double x) { return std::isfinite(x); }))
            << n << " " << bad;
      } catch (const hs::Error& e) {
        EXPECT_EQ(e.code(), hs::Error::Code::Internal);
      }
    }
  }
}

// The projected problem of a rerun beside eigenvalues of 2^37, on which dsyevd of LAPACK 3.12
// (OpenBLAS 0.3.34) ends with info = 110: QL takes over, with what was in the matrix before.
template <class T>
void ql_takes_over_where_divide_and_conquer_fails() {
  const std::vector<double> d = {
      0x1.06251a6aee893p-2,  0x1.0624e5e4dddadp-2,  0x1.e69ab3ff35ca0p-6, 0x1.4ac206e6a9468p-5,
      0x1.7420a2b81890cp-4,  0x1.1026704a165a0p-4,  0x1.70c0f1aebba14p-4, 0x1.439c7e04ef6bep-3,
      0x1.82fcf06bb2590p-3,  0x1.b8d1ef22956d4p-5,  0x1.a5e79f7872354p-5, 0x1.148220c98daf2p-3,
      0x1.952825918d8b0p-5,  -0x1.584815de0c084p-4, 0x1.0b98c750f36f9p-3, 0x1.39b12b6fb9fe4p-3,
      0x1.41b28672927f1p-3,  0x1.a4407c5dde084p-4,  0x1.b9a20cd775ea6p-4, 0x1.8bb715ddbd2bdp-3,
      0x1.905924f72d922p-3,  0x1.bc7cfba3bb24cp-5,  0x1.074edfc0b5a14p-3, 0x1.507989d8e5d68p-4,
      0x1.05d71cb1b6cf3p-2,  0x1.0fcb256511840p-3,  0x1.bb36c724b73d9p-5, -0x1.c7b0884a1763ep-4,
      0x1.da01d4682a262p-3,  0x1.96fed89fea6d0p-4,  0x1.1572b2333aba3p-3, 0x1.0f3e5a38cf036p-3,
      -0x1.c6a3d238588e8p-4, 0x1.0624849ef46f1p-2,  0x1.0fcb90006703fp-3, -0x1.c84ca791a2f17p-4};
  const std::vector<double> e = {0.0,
                                 -0x1.6cbd003f7f6afp-41,
                                 0x1.7c6eb5c5bba8bp-9,
                                 -0x1.80005bb3dddb0p-6,
                                 -0x1.938808b80b875p-6,
                                 -0x1.06363778c0f45p-5,
                                 -0x1.5448c169b1cabp-5,
                                 -0x1.393c54afc465ap-4,
                                 0x1.0cd38cdc5cb17p-15,
                                 -0x1.41005acaac1ecp-10,
                                 0x1.e40f3d2eac020p-8,
                                 -0x1.83782a87760e3p-9,
                                 0x1.0878fde351c41p-4,
                                 -0x1.30495a23fb74ep-6,
                                 0x1.13c290c2dd5c8p-14,
                                 0x1.9d1bd1f323b5ap-4,
                                 0x1.ac2cdab04bc12p-18,
                                 0x1.f377d0f93579bp-6,
                                 -0x1.2e277266a9eb0p-13,
                                 -0x1.f8ea59d3d5dfbp-5,
                                 -0x1.183bd48460cf6p-10,
                                 0x1.d9e514a550f1cp-17,
                                 0x1.44344e6788c30p-6,
                                 0x1.cf6efdc546a9ap-8,
                                 0x1.6386b7d9d49d4p-11,
                                 0x1.0b8bc07f50c8dp-11,
                                 -0x1.45415fd9f57f3p-8,
                                 -0x1.30cdd8a855022p-13,
                                 0x1.fbcda36f425f1p-5,
                                 -0x1.ff76441ba157ap-9,
                                 -0x1.4eea476b95997p-11,
                                 -0x1.45b2c304594fap-7,
                                 -0x1.3366c04190e9fp-19,
                                 0x1.9c518510a9aa5p-12,
                                 0x1.919c5808aeee5p-16};
  const auto n = static_cast<int>(d.size());
  hs::DenseMatrix<T> a(n + 3, n);  // a leading dimension larger than the order
  a.set_zero();
  for (int i = 0; i < n; ++i) a(i, i) = T(d[static_cast<std::size_t>(i)]);
  for (int i = 1; i < n; ++i) a(i, i - 1) = a(i - 1, i) = T(e[static_cast<std::size_t>(i - 1)]);
  hs::DenseMatrix<T> s = a, square(n, n), vectors(n, n);
  std::vector<double> w(d.size());
  ASSERT_NO_THROW(hs::lapack::heevd('L', n, s.data(), n + 3, w.data()));
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i) square(i, j) = a(i, j), vectors(i, j) = s(i, j);
  expect_eigenpairs<T>(square, vectors, w, 1.0);
}

TEST(LinalgLapack, QlTakesOverWhereDivideAndConquerFails) {
  ql_takes_over_where_divide_and_conquer_fails<double>();
  ql_takes_over_where_divide_and_conquer_fails<hs::cplx>();
}

TEST(LinalgLapack, DivideAndConquerEndsOnNonFiniteInput) {
  divide_and_conquer_ends_on_non_finite_input<double>();
  divide_and_conquer_ends_on_non_finite_input<std::complex<double>>();
}

TEST(LinalgLapack, DivideAndConquerMatchesQlReal) {
  divide_and_conquer_matches_ql<double>();
}
TEST(LinalgLapack, DivideAndConquerMatchesQlComplex) {
  divide_and_conquer_matches_ql<std::complex<double>>();
}

TEST(LinalgLapack, ComplexHermitianAndGeneralized) {
  const int n = 3;
  using z = std::complex<double>;
  hs::DenseMatrix<z> a(n, n), b(n, n);
  // A = [[2, i, 0], [-i, 2, 0], [0, 0, 5]] has eigenvalues 1, 3, 5.
  a(0, 0) = 2.0; a(1, 1) = 2.0; a(2, 2) = 5.0;
  a(0, 1) = z(0, 1); a(1, 0) = z(0, -1);
  for (int i = 0; i < n; ++i) b(i, i) = 2.0;  // B = 2I halves the eigenvalues
  std::vector<double> w(n);
  EXPECT_EQ(hs::lapack::hegv('V', 'U', n, a.data(), n, b.data(), n, w.data()), 0);
  EXPECT_NEAR(w[0], 0.5, 1e-14);
  EXPECT_NEAR(w[1], 1.5, 1e-14);
  EXPECT_NEAR(w[2], 2.5, 1e-14);
}

TEST(LinalgLapack, RealSchurAndReorder) {
  // Block diag(rotation(1 +- 2i), 3, -4): reorder 3 to the front.
  const int n = 4;
  hs::DenseMatrix<double> t(n, n), q(n, n);
  t(0, 0) = 1; t(0, 1) = 2; t(1, 0) = -2; t(1, 1) = 1;
  t(2, 2) = 3; t(3, 3) = -4;
  std::vector<std::complex<double>> w(n);
  hs::lapack::gees(n, t.data(), n, w.data(), q.data(), n);
  std::vector<int> select(n, 0);
  for (int i = 0; i < n; ++i) select[i] = std::abs(w[i].real() - 3.0) < 1e-12 ? 1 : 0;
  const int m = hs::lapack::trsen(n, t.data(), n, q.data(), n, select, w.data());
  EXPECT_EQ(m, 1);
  EXPECT_NEAR(w[0].real(), 3.0, 1e-12);
  EXPECT_NEAR(w[0].imag(), 0.0, 1e-12);
}

TEST(LinalgDenseOps, FillRandomDeterministicAndStreamsDiffer) {
  std::vector<double> a(1000), b(1000), c(1000);
  hs::linalg::fill_random(a.data(), 1000, 42, 0);
  hs::linalg::fill_random(b.data(), 1000, 42, 0);
  hs::linalg::fill_random(c.data(), 1000, 42, 1);
  EXPECT_EQ(a, b);
  EXPECT_NE(a, c);
  for (double x : a) {
    EXPECT_GE(x, -1.0);
    EXPECT_LT(x, 1.0);
  }
}

TEST(LinalgDenseOps, Cgs2EuclideanAndMInnerProduct) {
  using z = std::complex<double>;
  const hs::index_t n = 50, k = 6;
  // Orthonormal V via Gram-Schmidt of random vectors (Euclidean).
  hs::DenseMatrix<z> v(n, k);
  for (hs::index_t j = 0; j < k; ++j) {
    hs::linalg::fill_random(v.col(j), n, 7, j);
    double nrm = hs::linalg::orthogonalize_cgs2<z>(n, j, v.data(), n, nullptr, 0, v.col(j), nullptr, nullptr);
    hs::linalg::scal(n, z(1.0 / nrm), v.col(j));
  }
  std::vector<z> w(n), h(k);
  hs::linalg::fill_random(w.data(), n, 7, 99);
  hs::linalg::orthogonalize_cgs2<z>(n, k, v.data(), n, nullptr, 0, w.data(), nullptr, h.data());
  for (hs::index_t j = 0; j < k; ++j) EXPECT_LT(std::abs(hs::linalg::dot(n, v.col(j), w.data())), 1e-14);

  // M-inner product with M = diag(1..n): build M-orthonormal basis, check M-orthogonality.
  std::vector<double> m(n);
  for (hs::index_t i = 0; i < n; ++i) m[i] = 1.0 + i;
  hs::DenseMatrix<z> u(n, k), mu(n, k);
  for (hs::index_t j = 0; j < k; ++j) {
    hs::linalg::fill_random(u.col(j), n, 8, j);
    for (hs::index_t i = 0; i < n; ++i) mu(i, j) = m[i] * u(i, j);
    double nrm = hs::linalg::orthogonalize_cgs2<z>(n, j, u.data(), n, mu.data(), n, u.col(j), mu.col(j), nullptr);
    hs::linalg::scal(n, z(1.0 / nrm), u.col(j));
    hs::linalg::scal(n, z(1.0 / nrm), mu.col(j));
  }
  for (hs::index_t a = 0; a < k; ++a)
    for (hs::index_t b = 0; b < k; ++b) {
      z ip = 0;
      for (hs::index_t i = 0; i < n; ++i) ip += std::conj(u(i, b)) * m[i] * u(i, a);
      EXPECT_NEAR(std::abs(ip - (a == b ? z(1) : z(0))), 0.0, 1e-13);
    }

  // Recompute mode (no stored M*V) must give the same M-orthogonality and bw == M*w on exit.
  hs::linalg::ApplyFn<z> apply_m = [&](const z* x, z* y) {
    for (hs::index_t i = 0; i < n; ++i) y[i] = m[i] * x[i];
  };
  std::vector<z> w2(n), bw2(n), h2(k);
  hs::linalg::fill_random(w2.data(), n, 9, 0);
  const double nrm2 = hs::linalg::orthogonalize_cgs2<z>(n, k, u.data(), n, nullptr, 0, w2.data(), bw2.data(),
                                                        h2.data(), &apply_m);
  for (hs::index_t a = 0; a < k; ++a) {
    z ip = 0;
    for (hs::index_t i = 0; i < n; ++i) ip += std::conj(u(i, a)) * m[i] * w2[i];
    EXPECT_LT(std::abs(ip), 1e-12 * nrm2);
  }
  for (hs::index_t i = 0; i < n; ++i) EXPECT_NEAR(std::abs(bw2[i] - m[i] * w2[i]), 0.0, 1e-14);
}

}  // namespace
