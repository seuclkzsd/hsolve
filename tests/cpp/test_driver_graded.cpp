// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Smallest / largest / interval targets on graded spectra: a few huge eigenvalues (penalty terms,
// a coefficient of 1e9) raise the scale ||A|| / ||B|| until eigenvalues that differ by a factor of
// ten are "equal to 1e-8 of the scale". The driver then has to tell them apart by what the
// factorization resolves (driver/cluster_split.hpp, DESIGN §3.6-8b), and call only those equal that
// it cannot.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "hsolve/factor.hpp"
#include "hsolve/solver.hpp"
#include "support/fixtures.hpp"

namespace {

using hs::cplx;
using hs::index_t;
using hs::TargetMode;

hs::SolverConfig cfg_for(TargetMode mode, index_t k) {
  hs::SolverConfig cfg;
  cfg.tol = 1e-10;
  cfg.threads = 2;
  cfg.memory_budget_gb = 4.0;
  cfg.target.mode = mode;
  cfg.target.k = k;
  return cfg;
}

hs::SolverConfig cfg_for(double lower, double upper) {
  hs::SolverConfig cfg = cfg_for(TargetMode::Interval, 1);
  cfg.target.lower = lower;
  cfg.target.upper = upper;
  return cfg;
}

// n eigenvalues a, a + step, ...
std::vector<double> ladder(double a, double step, int n) {
  std::vector<double> v;
  for (int i = 0; i < n; ++i) v.push_back(a + step * i);
  return v;
}

std::vector<double> joined(std::vector<double> v, const std::vector<double>& w) {
  v.insert(v.end(), w.begin(), w.end());
  return v;
}

template <class T>
std::string warnings(const hs::Solution<T>& s) {
  std::string out;
  for (const auto& w : s.report.warnings) out += w + "\n";
  return out;
}

// max |X^H B X - I| (b == nullptr: B = I).
template <class T>
double orthonormality_loss(const hs::Solution<T>& s, const hs::CsrMatrix<T>* b) {
  const auto& x = s.eigenvectors;
  std::vector<T> bx(static_cast<std::size_t>(x.rows()));
  double loss = 0.0;
  for (index_t j = 0; j < x.cols(); ++j) {
    if (b)
      hs::spmv(*b, x.col(j), bx.data());
    else
      std::copy_n(x.col(j), x.rows(), bx.begin());
    for (index_t i = 0; i <= j; ++i) {
      T sum(i == j ? -1.0 : 0.0);
      for (index_t r = 0; r < x.rows(); ++r)
        sum += hs::conj_if(x(r, i)) * bx[static_cast<std::size_t>(r)];
      loss = std::max(loss, std::abs(sum));
    }
  }
  return loss;
}

// Certified, the eigenvalues are `want` to the absolute error tol, and the eigenvectors are
// B-orthonormal as docs/FORMATS.md promises.
template <class T>
void expect_result(const hs::Solution<T>& s, std::vector<double> want, double tol,
                   const hs::CsrMatrix<T>* b = nullptr) {
  EXPECT_LE(orthonormality_loss(s, b), 1e-8) << warnings(s);
  const auto& r = s.report;
  EXPECT_TRUE(r.success) << warnings(s);
  EXPECT_TRUE(r.certificate.passed) << warnings(s);
  EXPECT_TRUE(r.certificate.rigorous);
  EXPECT_EQ(r.certificate.count_found, r.certificate.count_inertia);
  for (const auto& p : r.pairs) EXPECT_TRUE(p.accepted);
  for (const auto& p : r.slices) EXPECT_TRUE(p.passed);
  std::vector<double> got = s.eigenvalues;
  std::sort(got.begin(), got.end());
  std::sort(want.begin(), want.end());
  ASSERT_EQ(got.size(), want.size()) << warnings(s);
  for (std::size_t i = 0; i < got.size(); ++i)
    EXPECT_NEAR(got[i], want[i], tol) << i << "\n" << warnings(s);
}

// (D A D, D^2): the eigenvalues of A with a B whose diagonal spans three decades.
template <class T>
std::pair<hs::CsrMatrix<T>, hs::CsrMatrix<T>> scaled_pencil(hs::CsrMatrix<T> a) {
  auto d = [&](index_t i) {
    return std::pow(10.0, 1.5 * static_cast<double>((7 * i) % 11) / 10.0);
  };
  std::vector<index_t> r, c;
  std::vector<T> v;
  for (index_t i = 0; i < a.nrows; ++i) {
    for (index_t p = a.rowptr[i]; p < a.rowptr[i + 1]; ++p) a.values[p] *= d(i) * d(a.colind[p]);
    r.push_back(i), c.push_back(i), v.push_back(T(d(i) * d(i)));
  }
  return {a, hs::csr_from_coo<T>(a.nrows, a.nrows, r, c, v)};
}

// Blocks of neighbouring eigenvalues lam: A = S^H L S and B = S^H S.
template <class T>
std::pair<hs::CsrMatrix<T>, hs::CsrMatrix<T>> block_pencil(const std::vector<double>& lam,
                                                           index_t block, unsigned seed) {
  const auto n = static_cast<index_t>(lam.size());
  std::mt19937_64 gen(seed);
  std::normal_distribution<double> normal;
  std::vector<index_t> r, c;
  std::vector<T> va, vb;
  for (index_t at = 0; at < n; at += block) {
    const index_t m = std::min(block, n - at);
    std::vector<T> sq(static_cast<std::size_t>(m * m));
    for (index_t i = 0; i < m; ++i)
      for (index_t j = 0; j < m; ++j)
        sq[static_cast<std::size_t>(i * m + j)] = T(0.3 * normal(gen) + (i == j ? 1.0 : 0.0));
    for (index_t i = 0; i < m; ++i)
      for (index_t j = 0; j < m; ++j) {
        T a{}, b{};
        for (index_t q = 0; q < m; ++q) {
          const T w =
              sq[static_cast<std::size_t>(q * m + i)] * sq[static_cast<std::size_t>(q * m + j)];
          a += T(lam[static_cast<std::size_t>(at + q)]) * w;
          b += w;
        }
        r.push_back(at + i), c.push_back(at + j), va.push_back(a), vb.push_back(b);
      }
  }
  return {hs::csr_from_coo<T>(n, n, r, c, va), hs::csr_from_coo<T>(n, n, r, c, vb)};
}

template <class T>
class GradedTyped : public ::testing::Test {};
using Scalars = ::testing::Types<double, cplx>;
TYPED_TEST_SUITE(GradedTyped, Scalars);

// 80 zeros, 300 eigenvalues from 0.31 to 3.3 and four huge ones. hsolve 1.1.0 returned 3.26 .. 3.30
// for the five smallest outside the zero band, with a passed and rigorous certificate: the 300 lie
// within 1e-9 of the scale of each other, and that counted as equal.
TYPED_TEST(GradedTyped, SmallestBesideHugeEigenvalues) {
  using T = TypeParam;
  const auto small = joined(std::vector<double>(80, 0.0), ladder(0.31, 0.01, 300));
  for (double huge : {1e6, 1e9, 1e12}) {
    const auto lam = joined(small, {1.0 * huge, 1.7 * huge, 2.2 * huge, 3.0 * huge});
    const auto a = hs::test::prescribed_spectrum<T>(lam, 4, 57);
    auto cfg = cfg_for(TargetMode::Smallest, 5);
    cfg.zero_filter_tol = 1e-4 / (3.0 * huge);
    const auto want = ladder(0.31, 0.01, 5);
    const auto s = hs::solve(a, nullptr, cfg);
    expect_result(s, want, 1e-9);
    EXPECT_EQ(s.report.zero_modes_filtered, 80);
    EXPECT_LE(s.report.certificate.count_inertia, 21) << "not cut near the 5th eigenvalue";
    const auto [da, db] = scaled_pencil(a);
    expect_result(hs::solve(da, &db, cfg), want, 1e-9, &db);
  }
}

TYPED_TEST(GradedTyped, LargestBesideHugeNegativeEigenvalues) {
  using T = TypeParam;
  auto lam = joined(std::vector<double>(80, 0.0), ladder(0.31, 0.01, 300));
  lam = joined(lam, {1e9, 1.7e9, 2.2e9, 3e9});
  for (double& x : lam) x = -x;
  const auto a = hs::test::prescribed_spectrum<T>(lam, 4, 58);
  auto cfg = cfg_for(TargetMode::Largest, 5);
  cfg.zero_filter_tol = 1e-13;
  auto want = ladder(-0.31, -0.01, 5);
  expect_result(hs::solve(a, nullptr, cfg), want, 1e-9);
  // The 9 largest of the mirrored spectrum: the four huge ones and the top of the ladder.
  for (double& x : lam) x = -x;
  const auto m = hs::test::prescribed_spectrum<T>(lam, 4, 58);
  cfg.target.k = 9;
  const auto s = hs::solve(m, nullptr, cfg);
  ASSERT_EQ(s.eigenvalues.size(), 9u) << warnings(s);
  std::vector<double> top = s.eigenvalues;
  std::sort(top.begin(), top.end());
  EXPECT_TRUE(s.report.success);
  for (std::size_t i = 0; i < 5; ++i)
    EXPECT_NEAR(top[i], 3.26 + 0.01 * static_cast<double>(i), 1e-5);
}

// Eigenvalues of both signs and no zero band: smallest k reaches past the huge ones into the
// ladder.
TEST(Graded, SmallestPastHugeNegativeEigenvalues) {
  auto lam = joined(ladder(0.31, 0.01, 300), ladder(-0.31, -0.01, 300));
  lam = joined(lam, {1e9, 1.7e9, 3e9, -1e9, -2e9});
  const auto a = hs::test::prescribed_spectrum<double>(lam, 4, 59);
  const auto s = hs::solve(a, nullptr, cfg_for(TargetMode::Smallest, 6));
  expect_result(s, {-2e9, -1e9, -3.30, -3.29, -3.28, -3.27}, 1e-5);
}

// A Dirichlet condition imposed by a penalty: connected, 6 huge eigenvalues, no null space. 1.1.0
// got the 5 smallest right here, but computed all 594 eigenvalues of ordinary size for them.
TEST(Graded, PenaltyMatrixIsCutNearTheKthEigenvalue) {
  auto a = hs::test::laplacian_2d<double>(24, 25);
  const index_t n = a.nrows;
  for (index_t i : {37, 111, 200, 303, 411, 555})
    for (index_t p = a.rowptr[i]; p < a.rowptr[i + 1]; ++p)
      if (a.colind[p] == i) a.values[p] += 1e10;
  const auto s = hs::solve(a, nullptr, cfg_for(TargetMode::Smallest, 5));
  ASSERT_EQ(s.eigenvalues.size(), 5u);
  EXPECT_TRUE(s.report.success) << warnings(s);
  EXPECT_LE(s.report.certificate.count_inertia, 21);
  EXPECT_LT(s.report.op_applies, 600) << "of " << n;
  // Five eigenvalues below the largest one returned, none below the smallest: counted here.
  const hs::ShiftedPencil<double> pencil(a, nullptr);
  const auto [lo, hi] = std::minmax_element(s.eigenvalues.begin(), s.eigenvalues.end());
  EXPECT_EQ(hs::compute_inertia(pencil, 1.0, -*lo * (1.0 - 1e-6)).neg, 0);
  EXPECT_EQ(hs::compute_inertia(pencil, 1.0, -*hi * (1.0 + 1e-6)).neg, 5);
}

// 100 copies of 1 below 200 other eigenvalues: 5 of the copies are a valid answer, and the report
// says how close they are proven to lie (all 100, or those that the rounding of the entries left
// together). 1.1.0 took all 300 for copies ("3.97 +- 3") and returned 3.95 .. 3.99, certified.
TEST(Graded, CopiesBesideHugeEigenvaluesStayOneCluster) {
  auto lam = joined(std::vector<double>(100, 1.0), ladder(2.0, 0.01, 200));
  lam = joined(lam, {1e9, 1.7e9, 2.2e9, 3e9});
  const auto a = hs::test::prescribed_spectrum<double>(lam, 4, 60);
  const auto s = hs::solve(a, nullptr, cfg_for(TargetMode::Smallest, 5));
  expect_result(s, std::vector<double>(5, 1.0), 1e-9);
  EXPECT_EQ(s.report.certificate.count_inertia, 5);
  double width = 0.0;
  for (const auto& w : s.report.warnings) {
    const auto at = w.find("numerically equal eigenvalues");
    if (at != std::string::npos) width = std::stod(w.substr(w.find("+- ") + 3));
  }
  EXPECT_GT(width, 0.0) << warnings(s);
  EXPECT_LT(width, 1e-3) << warnings(s);
}

// 100 copies of 1 in matrices whose entries were computed: rounding spreads them over up to 100
// roundoffs, much more than the factorization of 4 x 4 blocks adds. Whatever the few outermost do,
// the copies are not all computed for two of them.
TEST(Graded, CopiesSpreadByTheRoundingOfTheEntriesAreStillEqual) {
  const auto lam =
      joined(joined({0.1, 0.2, 0.3}, std::vector<double>(100, 1.0)), ladder(2.01, 0.01, 300));
  int in_full = 0;
  for (int seed = 1; seed <= 20; ++seed) {
    const auto a = hs::test::prescribed_spectrum<double>(lam, 4, seed);
    const auto s = hs::solve(a, nullptr, cfg_for(TargetMode::Smallest, 5));
    expect_result(s, {0.1, 0.2, 0.3, 1.0, 1.0}, 1e-10);
    in_full += s.report.op_applies > 200 ? 1 : 0;
  }
  EXPECT_LE(in_full, 1);
}

// The search for the cut ends where the factorization resolves no more, seen from the eigenvalues
// found first. Seen from those in the bracket it may resolve far more: 2e-4 at 24, 4e-17 at 0.002.
// Ten of the 51 eigenvalues from 0.0006 to 0.0023 were returned as copies of one, 0.004 +- 0.003.
TYPED_TEST(GradedTyped, TheBracketIsJudgedByItsOwnEigenvectors) {
  using T = TypeParam;
  std::vector<double> low;  // evenly spaced in log
  for (int i = 0; i < 51; ++i) low.push_back(6.3e-4 * std::pow(2.25 / 0.63, i / 50.0));
  auto lam = joined(joined(ladder(1e-4, 4e-5, 8), low), std::vector<double>(70, 0.0104857));
  lam = joined(joined(lam, ladder(4.8, 0.9, 26)), {1e12});
  auto cfg = cfg_for(TargetMode::Smallest, 10);
  cfg.zero_filter_tol = 6.1e-4 / 1e12;
  for (int seed = 1; seed <= 6; ++seed)
    expect_result(hs::solve(hs::test::prescribed_spectrum<T>(lam, 4, seed), nullptr, cfg),
                  {low.begin(), low.begin() + 10}, 1e-9);
}

// Eigenvalues 1e-9 apart that share their blocks with eigenvalues of 1e9: the entries round at
// 1e-7, nothing can tell them apart. They are one cluster then, but not with the ladder 0.01 above.
// Exact counts can: the matrix as it is stored has 60 eigenvalues up to 2e-7 apart, no vector in
// double precision is good enough to say which five are the smallest, and the verdict takes only
// what lies within 1e-8 for equal. The values are right, and the reason is stated.
TEST(Graded, EigenvaluesBelowTheResolutionAreOneCluster) {
  std::vector<double> lam;
  for (int i = 0; i < 60; ++i)
    lam = joined(lam, {1.0 + 1e-9 * i, 1.01 + 0.01 * i, 1e9 * (1.0 + 0.01 * i)});
  const auto a = hs::test::prescribed_spectrum<double>(lam, 3, 61);
  const auto s = hs::solve(a, nullptr, cfg_for(TargetMode::Smallest, 5));
  ASSERT_EQ(s.eigenvalues.size(), 5u) << warnings(s);
  for (const double l : s.eigenvalues) EXPECT_NEAR(l, 1.0, 1e-5);
  for (const auto& p : s.report.pairs) EXPECT_LE(p.value_error, 1e-6);
  EXPECT_LE(orthonormality_loss<double>(s, nullptr), 1e-8);
  if (!s.report.success) {
    EXPECT_LE(s.report.verdict.doubt, 1e-6);
    EXPECT_FALSE(s.report.verdict.reasons.empty());
  }
  EXPECT_LE(s.report.certificate.count_inertia, 60);
}

// The same rule at an ordinary scale: 400 eigenvalues 1e-7 apart are 400 eigenvalues, cut near the
// 5th (1.1.0: right, with 60 of them computed).
TEST(Graded, TightClusterOfDistinctEigenvaluesIsCut) {
  const auto lam = joined(ladder(1.0, 1e-7, 400), ladder(2.0, 0.01, 300));
  const auto a = hs::test::prescribed_spectrum<double>(lam, 4, 62);
  const auto s = hs::solve(a, nullptr, cfg_for(TargetMode::Smallest, 5));
  expect_result(s, ladder(1.0, 1e-7, 5), 1e-12);
  EXPECT_LE(s.report.certificate.count_inertia, 21);
}

// 54 eigenvalues 8e-10 apart, 26 between 0.2 and 12.2, two of 3e7 and 4e7; the 31 largest end among
// the 54. A pair accepted with a residual of tol * 4e7 = 4e-3 there can be that of an eigenvalue
// below the cut with its Ritz value above it: as many pairs as the count asks for were found, and
// eigenvalues of the 26 were missing. The residuals have to be smaller than the distance to the
// cut.
TYPED_TEST(GradedTyped, PairsFromBeyondACutDoNotCount) {
  using T = TypeParam;
  std::vector<double> top;
  for (int i = 0; i < 26; ++i) top.push_back(0.2 * std::pow(61.0, i / 25.0));
  const auto lam = joined(joined(ladder(-56.0, 8e-10, 54), top), {3.07e7, 4.19e7});
  for (std::uint64_t seed = 0; seed < 40; ++seed) {  // the order of the unknowns decides
    const auto [a, b] = scaled_pencil(hs::test::prescribed_spectrum<T>(lam, 1, seed));
    const auto s = hs::solve(a, &b, cfg_for(TargetMode::Largest, 31));
    ASSERT_EQ(s.eigenvalues.size(), 31u) << warnings(s);
    EXPECT_TRUE(s.report.success) << warnings(s);
    EXPECT_LE(orthonormality_loss(s, &b), 1e-8) << warnings(s);
    std::vector<double> got = s.eigenvalues;
    std::sort(got.begin(), got.end());
    for (std::size_t i = 0; i < top.size(); ++i) EXPECT_NEAR(got[i + 3], top[i], 1e-5) << i;
  }
}

// A long group with a spacing hardly above what null-pivot detection flags: the end of the window
// and the points beside it are counted without detection, and a shift there has to be factorized in
// the same way. Moved off as a near-singular shift, it left the window with none of its pairs.
TEST(Graded, ShiftsInsideATightLadderStayWhereTheyWereCounted) {
  const auto low = ladder(-1.25, 7.8e-12, 169);
  const auto a = hs::test::prescribed_spectrum<double>(
      joined(joined(low, ladder(0.014, 1.4e-4, 56)), {12.9}), 2, 65);
  const auto s = hs::solve(a, nullptr, cfg_for(TargetMode::Smallest, 20));
  expect_result(s, {low.begin(), low.begin() + 20}, 1e-13);
}

// Slices cut out of eigenvalues hardly farther apart than the factorization resolves can fail; the
// whole cluster is solved then, as before, and the result is right.
TEST(Graded, AClusterThatCannotBeCutIsSolvedAsAWhole) {
  auto lam = joined(ladder(68.0, 0.05, 140), {-113.0, -110.0, -85.0});
  for (int i = 0; i < 56; ++i) lam.push_back(0.0366 * (1.0 + 1e-13 * i));
  const auto a = hs::test::prescribed_spectrum<double>(lam, 4, 63);
  const auto s = hs::solve(a, nullptr, cfg_for(TargetMode::Smallest, 20));
  expect_result(s, joined({-113.0, -110.0, -85.0}, std::vector<double>(17, 0.0366)), 1e-11);
}

// The ends of an interval: where K is singular they move by a part of the interval, not of the
// scale (1.1.0 perturbed the first one's shift from 0.33 to 30.33 and found none of the five).
TEST(Graded, IntervalsBesideHugeEigenvalues) {
  auto lam = joined(std::vector<double>(80, 0.0), ladder(0.31, 0.01, 300));
  lam = joined(lam, {1e9, 1.7e9, 2.2e9, 3e9});
  const auto a = hs::test::prescribed_spectrum<double>(lam, 4, 64);
  expect_result(hs::solve(a, nullptr, cfg_for(0.305, 0.355)), ladder(0.31, 0.01, 5), 1e-5);
  const auto wide = hs::solve(a, nullptr, cfg_for(1.005, 4.0));
  expect_result(wide, ladder(1.01, 0.01, 230), 1e-3);
  EXPECT_NEAR(wide.report.certificate.lower, 1.005, 0.004);
  EXPECT_NEAR(wide.report.certificate.upper, 4.0, 0.004);
}

// Nearest: the run's pairs carry components along the eigenvectors of the huge eigenvalues, small
// enough for the residual tolerance, large enough to turn a pair into the eigenvector of none.
// hsolve 1.1.0 counted such pairs as eigenvalues found: with a B that is not diagonal the
// certificate passed on most of these pencils with some of the five nearest missing. sigma is an
// eigenvalue: these are solved by windows, with shifts beside it.
TYPED_TEST(GradedTyped, NearestBesideHugeEigenvalues) {
  using T = TypeParam;
  constexpr index_t kBlock = 6;
  const std::vector<double> huge = {3e10, 5.1e10, 6.6e10, 9e10};
  std::vector<double> lam;  // 0.01 .. 100, 200 on a logarithmic scale
  for (int i = 0; i < 200; ++i) lam.push_back(std::pow(10.0, -2.0 + 4.0 * i / 199.0));
  const std::vector<double> small = lam;
  lam = joined(lam, huge);
  int passed = 0;
  for (unsigned seed = 0; seed < 8; ++seed) {
    const auto [a, b] = block_pencil<T>(lam, kBlock, seed);
    const std::size_t at = 40 + 20 * seed;
    auto cfg = cfg_for(TargetMode::Nearest, 5);
    cfg.target.sigma = small[at];
    SCOPED_TRACE("seed " + std::to_string(seed));
    const auto s = hs::solve(a, &b, cfg);
    if (!s.report.certificate.passed) {
      EXPECT_FALSE(s.report.success);
      EXPECT_FALSE(s.report.warnings.empty());
      continue;
    }
    ++passed;
    // Five consecutive ones; the spacing is 4.7 % of the value.
    expect_result(s, {small.begin() + at - 2, small.begin() + at + 3}, 0.01 * small[at], &b);
  }
  EXPECT_EQ(passed, 8);
}

// A = W^H diag(lam) W and B = W^H W with W(i, i - 1) = 1 (complex: i) inside blocks: tridiagonal,
// every entry exact. The order of lam is 0, stride, 2 stride, ... modulo n.
template <class T>
std::pair<hs::CsrMatrix<T>, hs::CsrMatrix<T>> chain_pencil(const std::vector<double>& lam,
                                                           index_t block, std::size_t stride) {
  T link(1.0);
  if constexpr (!std::is_same_v<T, double>) link = T(0.0, 1.0);
  const auto n = static_cast<index_t>(lam.size());
  std::vector<index_t> r, c;
  std::vector<T> va, vb;
  const auto put = [&](index_t i, index_t j, T a, T b) {
    r.push_back(i), c.push_back(j), va.push_back(a), vb.push_back(b);
  };
  const auto at = [&](index_t i) { return lam[static_cast<std::size_t>(i) * stride % lam.size()]; };
  for (index_t i = 0; i < n; ++i) {
    put(i, i, T(at(i)), T(1.0));
    if (i % block == 0) continue;
    put(i, i - 1, link * at(i), link);
    put(i - 1, i, hs::conj_if(link) * at(i), hs::conj_if(link));
    put(i - 1, i - 1, T(at(i)), T(1.0));  // csr_from_coo adds
  }
  return {hs::csr_from_coo<T>(n, n, r, c, va), hs::csr_from_coo<T>(n, n, r, c, vb)};
}

// Pairs at the end of a window are corrected there one by one. The run had mixed the neighbours of
// an eigenvector into each other through the components along the huge eigenvectors: the corrected
// ones are then no longer orthogonal to those left as they were, although every residual is within
// the tolerance. The whole set is made B-orthonormal again; without that the loss is up to 1e-4
// here, with success.
TYPED_TEST(GradedTyped, CorrectedVectorsAreOrthogonalToTheOthers) {
  using T = TypeParam;
  const double huge = std::ldexp(1.0, 36);
  std::vector<double> wide, close;
  for (int i = 0; i < 200; ++i) {
    wide.push_back(1.0 + 0.5 * i);
    close.push_back(1.0 + 0.5 * (i / 5) + std::ldexp(1.0, -9) * (i % 5));
  }
  for (const auto& small : {wide, close}) {
    const auto lam =
        joined(small, {huge, 1.75 * huge, 2.25 * huge, 3.0 * huge, small.back() + 1.0});
    for (const index_t block : {12, 30}) {
      for (const std::size_t stride : {7, 57, 101}) {
        SCOPED_TRACE("blocks of " + std::to_string(block) + ", stride " + std::to_string(stride));
        const auto [a, b] = chain_pencil<T>(lam, block, stride);
        auto cfg = cfg_for(TargetMode::Smallest, 20);
        cfg.value_tol = 1e-3;  // beside eigenvalues of 2e11 the values are not proven to 1e-6
        const auto s = hs::solve(a, &b, cfg);
        expect_result(s, {small.begin(), small.begin() + 20}, 1e-3, &b);
      }
    }
  }
}

/// A symmetric tridiagonal pencil: diagonals and the entries beside them.
struct Tridiagonal {
  std::vector<double> a, a1, b, b1;

  /// Eigenvalues below s, from the pivots of A - s B in extended precision.
  int below(long double s) const {
    int count = 0;
    long double pivot = 1.0L;
    for (std::size_t i = 0; i < a.size(); ++i) {
      const long double off = i == 0 ? 0.0L : a1[i - 1] - s * b1[i - 1];
      pivot = a[i] - s * b[i] - off * off / pivot;
      if (pivot == 0.0L) pivot = 1e-300L;
      if (pivot < 0.0L) ++count;
    }
    return count;
  }
  double eigenvalue(int i) const {  // by bisection
    long double lo = -1.0L, hi = 1.0L;
    while (below(lo) > i) lo *= 4.0L;
    while (below(hi) <= i) hi *= 4.0L;
    for (int step = 0; step < 100; ++step) {
      const long double mid = 0.5L * (lo + hi);
      (below(mid) > i ? hi : lo) = mid;
    }
    return static_cast<double>(0.5L * (lo + hi));
  }
};

// Nodes held by penalty terms of 1e12 times the other entries and more. With such an eigenvalue in
// the same projected problem, divide and conquer gets the small ones only to eps times the huge
// one, and the k nearest were chosen by these values: 556 of 4500 of these problems succeeded with
// a nearer eigenvalue missing. With QL 68 do (1.1.0: 84), where the rounding of the penalty itself
// is about as large as the distances from sigma (README, limitations).
TEST(Graded, NearestBesidePenaltyTerms) {
  constexpr unsigned kSeeds = 300;
  const auto at = [](int i) { return static_cast<std::size_t>(i); };
  int succeeded = 0, wrong = 0;
  for (unsigned seed = 1; seed <= kSeeds; ++seed) {
    std::mt19937_64 gen(seed);
    const auto real = [&] { return static_cast<double>(gen() >> 11) * 0x1p-53; };
    const auto pick = [&](int m) { return static_cast<int>(gen() % static_cast<unsigned>(m)); };
    const int n = 35 + pick(55), ratio = pick(5), contrast = pick(6);
    const std::vector<double> zeros(at(n), 0.0);
    Tridiagonal t{zeros, zeros, zeros, zeros};
    for (int e = 0; e <= n; ++e) {  // linear elements between fixed ends
      const double h = std::ldexp(1.0, -pick(ratio + 1));
      const double m = h * (1 + pick(4));
      const double stiff = std::ldexp(1.0, pick(contrast + 1)) / h;
      if (e > 0) t.a[at(e - 1)] += stiff, t.b[at(e - 1)] += 2.0 * m;
      if (e < n) t.a[at(e)] += stiff, t.b[at(e)] += 2.0 * m;
      if (e > 0 && e < n) t.a1[at(e - 1)] = -stiff, t.b1[at(e - 1)] = m;
    }
    const double mean = std::accumulate(t.a.begin(), t.a.end(), 0.0) / n;
    const double penalty = mean * std::pow(10.0, 11.5 + 2.5 * real());
    for (int i = std::vector<int>{1, 2, 6}[at(pick(3))]; i > 0; --i) t.a[at(pick(n))] += penalty;
    auto cfg = cfg_for(TargetMode::Nearest, std::vector<index_t>{1, 2, 3, 5, 8}[at(pick(5))]);
    cfg.threads = 1;
    const int k = static_cast<int>(cfg.target.k), near = pick(n * 2 / 3);
    const double l0 = t.eigenvalue(near), l1 = t.eigenvalue(near + 1);
    const double sigma = l0 + (pick(3) == 0 ? 1e-3 : real()) * (l1 - l0);
    cfg.target.sigma = sigma;
    std::vector<double> exact;  // those around sigma, the nearest first
    const int here = t.below(sigma);
    for (int i = std::max(0, here - k - 5); i < std::min(n, here + k + 5); ++i)
      exact.push_back(t.eigenvalue(i));
    std::sort(exact.begin(), exact.end(),
              [&](double x, double y) { return std::abs(x - sigma) < std::abs(y - sigma); });

    std::vector<index_t> r, c;
    std::vector<double> va, vb;
    const auto put = [&](int i, int j, double x, double y) {
      r.push_back(i), c.push_back(j), va.push_back(x), vb.push_back(y);
    };
    for (int i = 0; i < n; ++i) {
      put(i, i, t.a[at(i)], t.b[at(i)]);
      if (i + 1 == n) continue;
      put(i, i + 1, t.a1[at(i)], t.b1[at(i)]);
      put(i + 1, i, t.a1[at(i)], t.b1[at(i)]);
    }
    const auto a = hs::csr_from_coo<double>(n, n, r, c, va);
    const auto b = hs::csr_from_coo<double>(n, n, r, c, vb);
    try {
      const auto s = hs::solve(a, &b, cfg);
      if (!s.report.success) continue;
      ++succeeded;
      ASSERT_EQ(s.eigenvectors.cols(), cfg.target.k);
      // The Rayleigh quotient of a vector, off by the square of its error, says whose it is.
      bool another = false;
      for (index_t j = 0; j < s.eigenvectors.cols(); ++j) {
        const double* x = s.eigenvectors.col(j);
        long double xax = 0.0L, xbx = 0.0L;
        for (int i = 0; i < n; ++i) {
          const long double xi = x[i], next = i + 1 < n ? 2.0L * x[i + 1] : 0.0L;
          xax += xi * (t.a[at(i)] * xi + t.a1[at(i)] * next);
          xbx += xi * (t.b[at(i)] * xi + t.b1[at(i)] * next);
        }
        const auto l = static_cast<double>(xax / xbx);
        const auto its = std::min_element(exact.begin(), exact.end(), [&](double p, double q) {
          return std::abs(p - l) < std::abs(q - l);
        });
        another = another || its - exact.begin() >= k;
      }
      if (another) ++wrong;
    } catch (const hs::Error&) {
    }
  }
  EXPECT_GT(succeeded, static_cast<int>(kSeeds) * 9 / 10);
  EXPECT_LE(wrong, static_cast<int>(kSeeds) / 25);
}

}  // namespace
