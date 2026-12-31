// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// What a certificate says about the pairs themselves (DESIGN §3.6-8): as many as the count says,
// all within the residual tolerance, none a combination of others, and B-orthonormal
// (driver/projection.hpp: orthonormalize_b, ritz_vectors_b); and what a zero band may leave out.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <nlohmann/json.hpp>
#include <random>
#include <string>
#include <vector>

#include "driver/internal.hpp"
#include "driver/projection.hpp"
#include "hsolve/solver.hpp"
#include "hsolve/util.hpp"
#include "support/fixtures.hpp"
#include "support/temp_path.hpp"

namespace {

using hs::cplx;
using hs::DenseMatrix;
using hs::index_t;
using hs::TargetMode;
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

// The only eigenvalue of (3 B, B) is 3. For a B within a factor of 16 of its diagonal no pair, with
// whatever value and vector, may say that every eigenvalue is nearer to l than that.
TYPED_TEST(DriverPairs, AResidualReachesTheNextEigenvalue) {
  using T = TypeParam;
  constexpr index_t n = 200;
  const double off = 0.468;  // the scaled B has the eigenvalues 1 - 2 off cos(..) >= 1 / 16
  std::vector<double> d(n);
  for (index_t i = 0; i < n; ++i) d[static_cast<std::size_t>(i)] = std::pow(10.0, (i * 7) % 5 - 2);
  std::mt19937_64 g(3);
  for (int kind = 0; kind < 12; ++kind) {
    std::vector<T> x(n), ax(n), bx(n);
    for (index_t i = 0; i < n; ++i) {
      const auto at = static_cast<std::size_t>(i);
      // Eigenvectors of the scaled B, from the smallest eigenvalue on, and random vectors.
      const T v = kind < 6 ? T(std::sin(M_PI * (1 + 39 * kind) * (i + 1) / (n + 1)))
                           : random_scalar(g, static_cast<T*>(nullptr));
      x[at] = v / T(std::sqrt(d[at]));
    }
    const auto scaled = [&](index_t i) {
      return i < 0 || i >= n
                 ? T(0)
                 : x[static_cast<std::size_t>(i)] * T(std::sqrt(d[static_cast<std::size_t>(i)]));
    };
    for (index_t i = 0; i < n; ++i) {
      const auto at = static_cast<std::size_t>(i);
      bx[at] = T(std::sqrt(d[at])) * (scaled(i) - T(off) * (scaled(i - 1) + scaled(i + 1)));
      ax[at] = T(3.0) * bx[at];
    }
    for (const double l : {-7.0, 2.999, 3.0 + 1e-6, 1e5})
      EXPECT_GE(hs::driver::residual_reach(n, x.data(), ax.data(), bx.data(), l, d),
                (1.0 - 1e-6) * std::abs(l - 3.0))
          << kind;
  }
}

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

// ------------------------------------------------------------------------------ the driver

hs::SolverConfig config(TargetMode mode, index_t k) {
  hs::SolverConfig cfg;
  cfg.threads = 2;
  cfg.memory_budget_gb = 4.0;
  cfg.target.mode = mode;
  cfg.target.k = k;
  cfg.target.sigma = 1.0;
  cfg.target.lower = 0.9;
  cfg.target.upper = 1.4;
  return cfg;
}

template <class T>
bool warned(const hs::Solution<T>& s, const std::string& text) {
  return std::any_of(s.report.warnings.begin(), s.report.warnings.end(),
                     [&](const std::string& w) { return w.find(text) != std::string::npos; });
}

std::vector<nlohmann::json> events(const std::string& path, const std::string& name) {
  std::vector<nlohmann::json> out;
  std::ifstream in(path);
  for (std::string line; std::getline(in, line);) {
    const auto j = nlohmann::json::parse(line);
    if (j.value("event", "") == name) out.push_back(j);
  }
  return out;
}

// The slices lost one pair: the counts say so. The verdict then has it searched for once more; with
// no further factorization possible the solve ends without success.
TYPED_TEST(DriverPairs, OnePairShortFailsTheCertificateOfWindows) {
  const auto a = hs::test::laplacian_2d<TypeParam>(20, 21);
  int refused = 0;
  for (const auto mode : {TargetMode::Interval, TargetMode::Smallest, TargetMode::Largest}) {
    SCOPED_TRACE(static_cast<int>(mode));
    auto cfg = config(mode, 12);
    const auto whole = hs::solve(a, nullptr, cfg);
    EXPECT_TRUE(whole.report.success);
    EXPECT_TRUE(whole.report.certificate.passed);
    cfg.certificate_fault_drop = 1;
    const auto again = hs::solve(a, nullptr, cfg);
    EXPECT_TRUE(again.report.success);
    ASSERT_EQ(again.eigenvalues.size(), whole.eigenvalues.size());
    for (std::size_t i = 0; i < whole.eigenvalues.size(); ++i)
      EXPECT_NEAR(again.eigenvalues[i], whole.eigenvalues[i], 1e-9);
    cfg.certificate_fault_count = hs::driver::kFaultRefactorization;
    const auto s = hs::solve(a, nullptr, cfg);
    const auto& c = s.report.certificate;
    if (s.report.success) {  // the lost one was found beyond k, and a count shows that
      ASSERT_EQ(s.eigenvalues.size(), whole.eigenvalues.size());
      for (std::size_t i = 0; i < whole.eigenvalues.size(); ++i)
        EXPECT_NEAR(s.eigenvalues[i], whole.eigenvalues[i], 1e-9);
      continue;
    }
    ++refused;
    EXPECT_TRUE(warned(s, "certificate failed")) << c.statement;
    EXPECT_EQ(s.report.verdict.status == "refused", !c.passed);
    if (c.passed) {  // of the part without the lost pair
      EXPECT_EQ(c.count_found, c.count_inertia);
      EXPECT_LT(c.count_inertia, whole.report.certificate.count_inertia);
    } else {
      EXPECT_EQ(c.count_found, c.count_inertia - 1);
      EXPECT_FALSE(c.rigorous);
      EXPECT_EQ(c.failure_probability, 1.0);
    }
  }
  EXPECT_GE(refused, 1);
}

// Pairs above the tolerance (here: one that nothing meets) prove nothing, however many they are.
TYPED_TEST(DriverPairs, PairsAboveTheToleranceDoNotCount) {
  const auto a = hs::test::laplacian_2d<TypeParam>(20, 21);
  for (const auto mode :
       {TargetMode::Interval, TargetMode::Smallest, TargetMode::Largest, TargetMode::Nearest}) {
    for (const auto method : {hs::CertificateMode::Exact, hs::CertificateMode::Randomized}) {
      SCOPED_TRACE(static_cast<int>(mode));
      auto cfg = config(mode, 12);
      cfg.tol = 1e-18;
      cfg.certificate = method;
      const auto s = hs::solve(a, nullptr, cfg);
      const auto& c = s.report.certificate;
      EXPECT_FALSE(s.report.success);
      EXPECT_FALSE(c.passed) << c.statement;
      EXPECT_FALSE(c.rigorous);
      EXPECT_EQ(c.failure_probability, 1.0);
      if (c.count_inertia >= 0) {
        EXPECT_LT(c.count_found, c.count_inertia);
      }
      EXPECT_FALSE(s.eigenvalues.empty());  // returned, not accepted
    }
  }
}

// Five or nine copies of each eigenvalue and slices of about nine: next to a cut both slices find
// the copies on it. Each counts once - decided among the pairs at the cut, not by orthonormalizing
// the whole result - and is no substitute for a pair that its slice lacks (hsolve 1.1.0 took those
// just outside a slice for its own, and the certificate failed on such spectra).
TEST(DriverPairsSlices, CopiesFoundByTwoSlicesCountOnce) {
  for (const index_t copies : {5, 9}) {
    for (std::uint64_t seed = 0; seed < 3; ++seed) {
      SCOPED_TRACE(std::to_string(copies) + " copies, seed " + std::to_string(seed));
      std::vector<double> lam;
      for (int v = 1; v <= 16; ++v) lam.insert(lam.end(), static_cast<std::size_t>(copies), v);
      for (int i = 0; i < 60; ++i) lam.push_back(21.0 + 0.37 * i);
      const auto a = hs::test::prescribed_spectrum<double>(lam, 4, seed);
      auto cfg = config(TargetMode::Smallest, 5 * copies);
      cfg.slice_size = 9;
      const std::string path = hs::test::temp_dir() + "/driver_pairs_copies.jsonl";
      hs::Solution<double> s;
      {
        hs::Logger log(0, path);
        s = hs::solve(a, nullptr, cfg, &log);
      }
      EXPECT_TRUE(s.report.success);
      EXPECT_TRUE(s.report.certificate.passed);
      EXPECT_EQ(s.report.certificate.count_found, s.report.certificate.count_inertia);
      std::vector<double> got = s.eigenvalues;
      std::sort(got.begin(), got.end());
      ASSERT_EQ(got.size(), static_cast<std::size_t>(5 * copies));
      for (std::size_t i = 0; i < got.size(); ++i)
        EXPECT_NEAR(got[i], 1.0 + static_cast<double>(i / static_cast<std::size_t>(copies)), 1e-10);
      const auto removed = events(path, "deduplicate");
      ASSERT_EQ(removed.size(), 1u);
      EXPECT_GT(removed[0].at("removed").get<int>(), 0);
      EXPECT_TRUE(events(path, "orthonormalize").empty());
    }
  }
}

// zero_filter_tol = 0 with a singular A: the band is widened to what null-pivot detection resolves,
// 1e-11 of the scale. Beside huge eigenvalues that is wide enough for others, which are not zero.
TYPED_TEST(DriverPairs, AWidenedZeroBandHoldsOnlyZeros) {
  using T = TypeParam;
  std::vector<double> lam(5, 0.0);
  for (int i = 0; i < 100; ++i) lam.push_back(0.1 * (i + 1));
  for (const double huge : {0.0, 1e12}) {
    auto all = lam;
    if (huge > 0.0) all.insert(all.end(), {huge, 1.7 * huge, 3.0 * huge});
    const auto a = hs::test::prescribed_spectrum<T>(all, 4, 3);
    for (const auto mode : {TargetMode::Smallest, TargetMode::Interval}) {
      auto cfg = config(mode, 5);
      cfg.target.lower = -1.0;
      cfg.target.upper = 0.55;
      cfg.zero_filter_tol = 0.0;
      const auto s = hs::solve(a, nullptr, cfg);
      const auto& r = s.report;
      EXPECT_TRUE(warned(s, "the band is widened"));
      if (huge == 0.0) {
        EXPECT_TRUE(r.success);
        EXPECT_TRUE(r.certificate.passed);
        EXPECT_EQ(r.zero_modes_filtered, 5);
        EXPECT_TRUE(warned(s, "do not tell them from zero"));
        ASSERT_EQ(s.eigenvalues.size(), 5u);
        for (int i = 0; i < 5; ++i) EXPECT_NEAR(s.eigenvalues[i], 0.1 * (i + 1), 1e-10);
      } else {
        EXPECT_GT(r.zero_modes_filtered, 5);
        EXPECT_FALSE(r.success);
        EXPECT_FALSE(r.certificate.passed);
        EXPECT_TRUE(warned(s, "of which only 5 lie in"));
      }
    }
  }
}

// Five zeros, one of them an eigenvalue of a 2 x 2 block whose second pivot cancels next to zero:
// the counts that tell the zeros from the others find all five.
TYPED_TEST(DriverPairs, ZerosAreCountedOnBothSidesOfASingularPoint) {
  using T = TypeParam;
  const std::vector<index_t> r = {0, 0, 1, 1, 2, 3, 4, 5, 6, 7, 8};
  const std::vector<index_t> c = {0, 1, 0, 1, 2, 3, 4, 5, 6, 7, 8};
  const double l = 9478.125;
  std::vector<T> va, vb;
  for (const double x :
       {l, 2 * l, 2 * l, 4 * l, 0.0, -668733694560.0, 0.010700225830078125, 0.0, 0.0, 2805.0, 0.0})
    va.push_back(T(x));
  for (const double x :
       {256.0, 512.0, 512.0, 2048.0, 0.0009765625, 16.0, 0.0009765625, 0.25, 256.0, 256.0, 4.0})
    vb.push_back(T(x));
  const auto a = hs::csr_from_coo<T>(9, 9, r, c, va), b = hs::csr_from_coo<T>(9, 9, r, c, vb);
  auto cfg = config(TargetMode::Largest, 3);
  cfg.zero_filter_tol = 0.0;
  const auto s = hs::solve(a, &b, cfg);
  EXPECT_TRUE(warned(s, "the band is widened"));
  EXPECT_FALSE(warned(s, "the others are not zero"));
  EXPECT_TRUE(s.report.success);
  EXPECT_TRUE(s.report.certificate.passed);
  EXPECT_EQ(s.report.zero_modes_filtered, 5);
  ASSERT_EQ(s.eigenvalues.size(), 3u);
  EXPECT_NEAR(s.eigenvalues[0], 37.02392578125, 1e-9);
  EXPECT_NEAR(s.eigenvalues[1], 10.95703125, 1e-9);
  EXPECT_NEAR(s.eigenvalues[2], 10.95703125, 1e-9);
}

// K exactly singular at an edge of the band and wherever that edge moves to inside: beyond zero no
// point is an edge of a band that holds the zeros, so the edge moves outward.
TYPED_TEST(DriverPairs, ABandWithASingularEdgeHoldsTheZeros) {
  using T = TypeParam;
  const double tol = std::ldexp(1.0, -40);
  // The band that the diagonal A is made for; side: that of the edge that stays regular.
  const auto solve = [&](double band, double side) {
    // As count_below() moves from -side * band: a tenth of the step, then the step.
    double p = -side * band;
    std::vector<double> lam = {0.0, 0.0, 0.0, p};
    lam.push_back(p += side * 0.1 * band);
    lam.push_back(p += side * band);
    for (const double l : {2.0, -2.0, 3.0, -3.0}) lam.push_back(l * band);
    for (int i = 0; i < 40; ++i) lam.push_back(1.0 + i);
    lam.push_back(1024.0);
    std::vector<index_t> at;
    std::vector<T> v;
    for (const double l : lam) at.push_back(static_cast<index_t>(at.size())), v.push_back(T(l));
    const auto n = static_cast<index_t>(lam.size());
    auto cfg = config(TargetMode::Interval, 1);
    cfg.target.lower = -5.0 * band;
    cfg.target.upper = 5.0 * band;
    cfg.zero_filter_tol = tol;
    cfg.threads = 1;  // the scale does not change from run to run
    return hs::solve(hs::csr_from_coo<T>(n, n, at, at, v), nullptr, cfg);
  };
  for (const double side : {1.0, -1.0}) {
    const double scale = solve(tol * 1024.0, side).report.scale, band = tol * scale;
    const auto s = solve(band, side);
    ASSERT_EQ(s.report.scale, scale);  // else the entries are not where the edges are
    EXPECT_TRUE(s.report.success);
    EXPECT_TRUE(s.report.certificate.passed);
    EXPECT_TRUE(warned(s, "the band is widened"));
    EXPECT_EQ(s.report.zero_modes_filtered, 6);
    ASSERT_EQ(s.eigenvalues.size(), 4u);
    auto got = s.eigenvalues;
    std::sort(got.begin(), got.end());
    for (int i = 0; i < 4; ++i)
      EXPECT_NEAR(got[i], (std::vector<double>{-3, -2, 2, 3})[i] * band, 0.1 * band);
  }
}

}  // namespace
