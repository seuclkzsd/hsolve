// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Making computed eigenvectors B-orthonormal (driver/projection.hpp: orthonormalize_b,
// ritz_vectors_b).
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

#include "driver/projection.hpp"
#include "hsolve/solver.hpp"
#include "support/fixtures.hpp"

namespace {

using hs::cplx;
using hs::DenseMatrix;
using hs::index_t;
using hs::driver::kDependentPart;
using hs::driver::kOrthonormal;

template <class T>
class DriverPairs : public ::testing::Test {};
using Scalars = ::testing::Types<double, cplx>;
TYPED_TEST_SUITE(DriverPairs, Scalars);

double random_scalar(std::mt19937_64& g, double*) {
  return std::normal_distribution<double>()(g);
}
cplx random_scalar(std::mt19937_64& g, cplx*) {
  std::normal_distribution<double> d;
  return {d(g), d(g)};
}

/// Diagonal B, and m columns that are B-orthonormal to rounding.
template <class T>
struct Columns {
  static constexpr index_t kRows = 5000;  // more than one of the blocks of rows
  hs::CsrMatrix<T> b;
  DenseMatrix<T> x;

  explicit Columns(index_t m) : x(kRows, m) {
    std::vector<index_t> at;
    std::vector<T> v;
    for (index_t i = 0; i < kRows; ++i) at.push_back(i), v.push_back(T(1.0 + (i % 7)));
    b = hs::csr_from_coo<T>(kRows, kRows, at, at, v);
    std::mt19937_64 g(5);
    for (index_t j = 0; j < m; ++j) {
      for (index_t i = 0; i < kRows; ++i) x(i, j) = random_scalar(g, static_cast<T*>(nullptr));
      for (int pass = 0; pass < 2; ++pass) {
        for (index_t q = 0; q < j; ++q) add(j, -dot(q, j), q);
        const T f(1.0 / std::sqrt(std::real(dot(j, j))));
        for (index_t i = 0; i < kRows; ++i) x(i, j) *= f;
      }
    }
  }
  T dot(index_t p, index_t q) const { return dot(x, p, x, q); }
  T dot(const DenseMatrix<T>& u, index_t p, const DenseMatrix<T>& w, index_t q) const {
    T s(0);
    for (index_t i = 0; i < kRows; ++i) s += hs::conj_if(u(i, p)) * b.values[i] * w(i, q);
    return s;
  }
  void add(index_t to, T f, index_t from) {
    for (index_t i = 0; i < kRows; ++i) x(i, to) += f * x(i, from);
  }
  /// The largest difference between column p of x and column q of u.
  double distance(const DenseMatrix<T>& u, index_t p, index_t q) const {
    double d = 0.0;
    for (index_t i = 0; i < kRows; ++i) d = std::max(d, std::abs(x(i, p) - u(i, q)));
    return d;
  }
};

TYPED_TEST(DriverPairs, OrthonormalColumnsStayAsTheyAre) {
  using T = TypeParam;
  Columns<T> c(40);  // more than one of the blocks of columns
  c.add(3, T(1e-11), 38);
  const DenseMatrix<T> before = c.x;
  std::vector<index_t> order(40);
  for (index_t j = 0; j < 40; ++j) order[static_cast<std::size_t>(j)] = 39 - j;
  const auto r = hs::driver::orthonormalize_b(&c.b, c.x, order, kOrthonormal, kDependentPart);
  EXPECT_FALSE(r.changed);
  EXPECT_TRUE(r.dropped.empty());
  EXPECT_NEAR(r.loss, 1e-11, 1e-13);
  EXPECT_EQ(r.left, r.loss);
  for (index_t j = 0; j < 40; ++j) EXPECT_EQ(c.distance(before, j, j), 0.0) << j;
}

// The error of the less accurate column goes; the more accurate one keeps every digit.
TYPED_TEST(DriverPairs, TheMoreAccurateColumnIsKept) {
  using T = TypeParam;
  Columns<T> c(36);
  const DenseMatrix<T> right = c.x;
  c.add(0, T(3e-2), 35);
  c.add(20, T(-1e-3), 35);
  std::vector<index_t> order = {35};
  for (index_t j = 0; j < 35; ++j) order.push_back(j);
  const auto r = hs::driver::orthonormalize_b(&c.b, c.x, order, kOrthonormal, kDependentPart);
  EXPECT_TRUE(r.changed);
  EXPECT_TRUE(r.dropped.empty());
  EXPECT_NEAR(r.loss, 3e-2, 1e-6);
  EXPECT_LT(r.left, 1e-13);
  for (index_t j = 0; j < 36; ++j) EXPECT_LT(c.distance(right, j, j), 1e-14) << j;
}

// A vector found twice, and one that is a combination of two others, are no further eigenvectors.
TYPED_TEST(DriverPairs, DependentColumnsAreDropped) {
  using T = TypeParam;
  Columns<T> c(6);
  const DenseMatrix<T> right = c.x;
  for (index_t i = 0; i < c.kRows; ++i) {
    c.x(i, 1) = -right(i, 4) + T(1e-3) * right(i, 1);
    c.x(i, 3) = T(std::sqrt(0.5)) * (right(i, 0) + right(i, 2));
  }
  const auto r =
      hs::driver::orthonormalize_b(&c.b, c.x, {0, 2, 4, 5, 3, 1}, kOrthonormal, kDependentPart);
  EXPECT_EQ(r.dropped, (std::vector<index_t>{3, 1}));
  EXPECT_LT(r.left, 1e-13);
  for (const index_t j : {0, 2, 4, 5}) EXPECT_LT(c.distance(right, j, j), 1e-14) << j;
}

TYPED_TEST(DriverPairs, RitzVectorsSeparateMixedColumns) {
  using T = TypeParam;
  Columns<T> c(35);
  // A diagonal pencil: its eigenvectors are unit vectors, scaled to B-norm 1.
  std::vector<index_t> at;
  std::vector<T> v;
  std::fill(c.x.data(), c.x.data() + c.kRows * 35, T(0));
  for (index_t i = 0; i < c.kRows; ++i)
    at.push_back(i), v.push_back(T((i / 100 + 1.0) * std::real(c.b.values[i])));
  const auto a = hs::csr_from_coo<T>(c.kRows, c.kRows, at, at, v);  // eigenvalue i / 100 + 1
  for (index_t j = 0; j < 35; ++j)
    c.x(100 * j, j) = T(1.0 / std::sqrt(std::real(c.b.values[100 * j])));
  const DenseMatrix<T> unit = c.x;
  const double s = std::sin(0.1), t = std::cos(0.1);
  for (index_t i = 0; i < c.kRows; ++i) {  // columns 2 and 33 mixed
    c.x(i, 2) = T(t) * unit(i, 2) + T(s) * unit(i, 33);
    c.x(i, 33) = T(t) * unit(i, 33) - T(s) * unit(i, 2);
  }
  hs::driver::ritz_vectors_b(a, c.x, {33, 2, 7});  // the others are not touched
  EXPECT_NEAR(std::abs(c.dot(c.x, 2, unit, 2)), 1.0, 1e-13);
  EXPECT_NEAR(std::abs(c.dot(c.x, 7, unit, 7)), 1.0, 1e-13);
  EXPECT_NEAR(std::abs(c.dot(c.x, 33, unit, 33)), 1.0, 1e-13);
  for (const index_t j : {0, 6, 34}) EXPECT_EQ(c.distance(unit, j, j), 0.0) << j;
}

}  // namespace
