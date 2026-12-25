// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// The two rules of driver/cluster_split.hpp by themselves: the cut inside a group of eigenvalues,
// on made-up spectra without a factorization, and the measured resolution of a factorization.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include "driver/cluster_split.hpp"
#include "driver/internal.hpp"
#include "hsolve/error.hpp"
#include "hsolve/factor.hpp"
#include "support/fixtures.hpp"

namespace {

using hs::cplx;
using hs::index_t;
using hs::driver::SplitPoint;
using hs::driver::SplitProblem;
using hs::driver::SplitResult;

index_t below(const std::vector<double>& lam, double s) {
  return static_cast<index_t>(std::lower_bound(lam.begin(), lam.end(), s) - lam.begin());
}

// Runs the search on the sorted eigenvalues lam between lo and hi and checks what holds for each.
SplitResult search(const std::vector<double>& lam, double lo, double hi, index_t g_lo, index_t g_hi,
                   double centre, double width) {
  SplitProblem p;
  p.lo = {lo, below(lam, lo)};
  p.hi = {hi, below(lam, hi)};
  p.g_lo = g_lo;
  p.g_hi = g_hi;
  p.centre = centre;
  p.width = width;
  int counts = 0;
  const SplitResult r = hs::driver::split_search(p, [&](double s, double room) {
    EXPECT_GT(s, lo);
    EXPECT_LT(s, hi);
    EXPECT_GT(room, 0.0);
    ++counts;
    return SplitPoint{s, below(lam, s)};
  });
  EXPECT_EQ(r.counts, counts);
  if (r.split) {
    EXPECT_EQ(r.cut.nu, below(lam, r.cut.s));
    EXPECT_GE(r.cut.nu, g_lo);
    EXPECT_LE(r.cut.nu, g_hi);
  } else {
    EXPECT_LE(r.hi.s - r.lo.s, width);
    EXPECT_LT(r.lo.nu, g_lo);
    EXPECT_GT(r.hi.nu, g_hi);
  }
  return r;
}

TEST(SplitSearch, CutsAGradedSpectrumInAFewCounts) {
  std::vector<double> lam;
  for (int i = 0; i < 300; ++i) lam.push_back(0.31 + 0.01 * i);
  // The bracket of the reported case: the group's far members were found, the 5 smallest are
  // wanted.
  for (double reach : {1e2, 1e5, 1e8, 1e11}) {
    const auto r = search(lam, -reach, 3.2, 5, 10, 3.25, 1e-6);
    EXPECT_TRUE(r.split);
    EXPECT_LE(r.counts, 12) << reach;
  }
}

TEST(SplitSearch, StopsAtTheWidthAroundAMultipleEigenvalue) {
  std::vector<double> lam(100, 1.0);
  for (int i = 1; i <= 50; ++i) lam.push_back(1.0 + 0.1 * i);
  const auto r = search(lam, 0.5, 1.05, 5, 21, 1.0 + 1e-12, 1e-10);
  EXPECT_FALSE(r.split);
  EXPECT_EQ(r.hi.nu - r.lo.nu, 100);
  EXPECT_LE(r.counts, 14);
  EXPECT_EQ(search(lam, 1.0 - 4e-11, 1.0 + 4e-11, 5, 21, 1.0, 1e-10).counts, 0);  // narrow enough
}

TEST(SplitSearch, StopsAfterTheCountsItMayMake) {
  std::vector<double> lam(100, 1.0);
  lam.push_back(2.0);
  SplitProblem p;
  p.lo = {0.5, 0};
  p.hi = {1.5, 100};
  p.g_lo = 5, p.g_hi = 21;
  p.centre = 1.0;
  p.width = 1e-12;
  p.max_counts = 3;
  const auto r =
      hs::driver::split_search(p, [&](double s, double) { return SplitPoint{s, below(lam, s)}; });
  EXPECT_FALSE(r.split);
  EXPECT_EQ(r.counts, 3);
  EXPECT_GT(r.hi.s - r.lo.s, p.width);  // which tells the caller that nothing is proven
}

// K(s) can be exactly singular wherever the search asks for a count; the count then comes from a
// point outside the bracket. That tells nothing new, and asking again would not either.
TEST(SplitSearch, StopsWhereACountLeavesTheBracket) {
  const std::vector<double> lam(100, 1.0);
  SplitProblem p;
  p.lo = {0.5, 0};
  p.hi = {1.5, 100};
  p.g_lo = 5, p.g_hi = 21;
  p.centre = 1.0;
  p.width = 1e-9;
  const auto r = hs::driver::split_search(p, [&](double s, double) {
    const double at = std::abs(s - 1.0) < 1e-6 ? 2.0 : s;
    return SplitPoint{at, below(lam, at)};
  });
  EXPECT_FALSE(r.split);
  EXPECT_LE(r.counts, 30);
  EXPECT_GT(r.hi.s - r.lo.s, p.width);
  EXPECT_LE(r.hi.s, 1.5);
}

TEST(SplitSearch, RejectsABracketWithoutTheCounts) {
  const std::vector<double> lam{1.0, 2.0, 3.0, 4.0};
  EXPECT_THROW(search(lam, 1.5, 3.5, 4, 4, 2.0, 1e-9), hs::Error);  // three eigenvalues below 3.5
  EXPECT_THROW(search(lam, 1.5, 3.5, 2, 2, 2.0, 0.0), hs::Error);
}

TEST(SplitSearch, RandomGradedSpectra) {
  std::mt19937_64 g(7);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  std::vector<int> counts;
  for (int t = 0; t < 20000; ++t) {
    std::vector<double> lam;
    const int groups = 1 + static_cast<int>(3 * u(g));
    for (int j = 0; j < groups; ++j) {
      const double c = std::pow(10.0, -4 + 8 * u(g)) * (u(g) < 0.3 ? -1.0 : 1.0);
      const double w = std::pow(10.0, -14 + 14 * u(g));
      const int m = 2 + static_cast<int>(100 * u(g));
      for (int i = 0; i < m; ++i) lam.push_back(c * (1.0 + w * u(g)));
    }
    std::sort(lam.begin(), lam.end());
    const auto n = static_cast<index_t>(lam.size());
    const index_t g_lo = 1 + static_cast<index_t>(u(g) * static_cast<double>(n - 2));
    const index_t g_hi = std::min(n - 1, g_lo + static_cast<index_t>(16 * u(g)));
    const double reach = std::pow(10.0, 5 + 8 * u(g));
    const double centre = lam[static_cast<std::size_t>(u(g) * static_cast<double>(n))];
    const double width = std::max(1e-14 * std::pow(10.0, 6 * u(g)),
                                  1e-15 * std::max(std::abs(lam.front()), std::abs(lam.back())));
    counts.push_back(
        search(lam, lam.front() - reach, lam.back() + reach, g_lo, g_hi, centre, width).counts);
    if (HasFatalFailure() || HasNonfatalFailure()) FAIL() << "spectrum " << t;
  }
  std::sort(counts.begin(), counts.end());
  EXPECT_LE(counts[counts.size() / 2], 20);
  EXPECT_LE(counts.back(), 60);
  std::printf("counts for a cut: median %d, 99 %%: %d, at most %d\n", counts[counts.size() / 2],
              counts[counts.size() * 99 / 100], counts.back());
}

template <class T>
class FactorResolutionTyped : public ::testing::Test {};
using Scalars = ::testing::Types<double, cplx>;
TYPED_TEST_SUITE(FactorResolutionTyped, Scalars);

// lam in blocks of 3; column j of the result: unit vectors of block j, no eigenvectors but vectors
// that the factorization at an eigenvalue of the block turns into them.
template <class T>
double resolution(const std::vector<double>& lam, double s, index_t row) {
  hs::CsrMatrix<T> a = hs::test::prescribed_spectrum<T>(lam, 3, 11);
  const hs::ShiftedPencil<T> pencil(a, nullptr);
  hs::FactorOptions o;
  o.threads = 2;
  auto fac = hs::make_mumps_factorization<T>(o);
  fac->analyze(pencil, 1.0, -s);
  fac->set_null_pivot_detection(false);  // it would refuse any shift this close, seen from 1e9
  EXPECT_TRUE(fac->factorize(1.0, -s));
  hs::DenseMatrix<T> x(a.nrows, 1);
  if (row < 0) {
    for (index_t i = 0; i < a.nrows; ++i) x(i, 0) = T(1);
  } else {  // the block of the row with the largest (row = 0) or smallest (1) diagonal
    index_t best = 0;
    std::vector<double> d(static_cast<std::size_t>(a.nrows), 0.0);
    for (index_t i = 0; i < a.nrows; ++i)
      for (index_t p = a.rowptr[i]; p < a.rowptr[i + 1]; ++p)
        d[static_cast<std::size_t>(i)] =
            std::max(d[static_cast<std::size_t>(i)], std::abs(a.values[p]));
    for (index_t i = 0; i < a.nrows; ++i) {
      const double di = d[static_cast<std::size_t>(i)], db = d[static_cast<std::size_t>(best)];
      if (row == 0 ? di > db : di < db) best = i;
    }
    x(best, 0) = T(1);
  }
  return hs::driver::factor_resolution<T>(pencil, fac.get(), s, x, {0});
}

TYPED_TEST(FactorResolutionTyped, FollowsTheEntriesThatTheVectorsMeet) {
  using T = TypeParam;
  std::vector<double> plain;  // 1 + 0.01 i
  for (int i = 0; i < 90; ++i) plain.push_back(1.0 + 0.01 * i);
  std::vector<double> mixed = plain;  // one huge eigenvalue per block in the first 30
  for (int i = 0; i < 30; i += 3) mixed[static_cast<std::size_t>(i)] = 1e9 * (1.0 + i);
  const double u = 1.11e-16;
  const double p = resolution<T>(plain, 0.995, -1);
  EXPECT_GT(p, 0.5 * u);
  EXPECT_LT(p, 100 * u);
  // Vectors in a block with a huge eigenvalue: its entries' rounding; in a block without, none.
  const double coupled = resolution<T>(mixed, 1.995, 0), free = resolution<T>(mixed, 1.995, 1);
  EXPECT_GT(coupled, 1e8 * u);
  EXPECT_LT(coupled, 1e13 * u);
  EXPECT_LT(free, 100 * u);
}

TEST(FactorResolution, WithoutFactorsTheRoundingOfTheProductIsLeft) {
  const auto a = hs::test::laplacian_1d<double>(50);
  const hs::ShiftedPencil<double> pencil(a, nullptr);
  hs::DenseMatrix<double> x(50, 1);
  for (index_t i = 0; i < 50; ++i) x(i, 0) = std::sin(M_PI * static_cast<double>(i + 1) / 51.0);
  const double rho = hs::driver::factor_resolution<double>(pencil, nullptr, 0.0, x, {0});
  EXPECT_GT(rho, 3.0 * 1.11e-16);  // || |A| |x| || / ||x|| is just below 4
  EXPECT_LT(rho, 5.0 * 1.11e-16);
  EXPECT_EQ(hs::driver::factor_resolution<double>(pencil, nullptr, 0.0, x, {}), 0.0);
}

TEST(FactorResolution, EndsOfNarrowWindows) {
  using hs::driver::end_resolution;
  EXPECT_DOUBLE_EQ(end_resolution(3e9, 0.3, 10.0), 0.01);  // 1e-9 of the scale would be 3
  EXPECT_DOUBLE_EQ(end_resolution(3e9, 0.3, 1e-9), 3e-4);  // not below 1e-13 of the scale
  EXPECT_DOUBLE_EQ(end_resolution(2.0, 0.5, 1.0), 2e-9);   // an ordinary window
}

}  // namespace
