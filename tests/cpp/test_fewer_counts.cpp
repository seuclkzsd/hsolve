// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// The counts that the exact certificate of the nearest target leaves out (solve_nearest,
// src/driver/definite.cpp): at a window end with nothing beyond it, after a rerun that completes
// the counted window, and those repeated in a dense cluster. What it proves is compared with the
// eigenvalues of the pencil.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <random>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "hsolve/solver.hpp"
#include "hsolve/sparse.hpp"
#include "hsolve/util.hpp"
#include "support/fixtures.hpp"
#include "support/temp_path.hpp"

namespace {

using hs::cplx;
using hs::index_t;

hs::SolverConfig nearest(double sigma, index_t k, index_t drop = 0) {
  hs::SolverConfig cfg;
  cfg.target.sigma = sigma;
  cfg.target.k = k;
  cfg.tol = 1e-10;
  cfg.threads = 2;
  cfg.memory_budget_gb = 4.0;
  cfg.certificate_fault_drop = drop;
  return cfg;
}

std::vector<double> nearest_of(std::vector<double> w, double sigma, index_t k) {
  std::sort(w.begin(), w.end(), [&](double a, double b) { return std::abs(a - sigma) < std::abs(b - sigma); });
  w.resize(static_cast<std::size_t>(k));
  std::sort(w.begin(), w.end());
  return w;
}

struct Run {
  hs::SolveReport report;
  std::vector<double> values;           ///< ascending
  std::vector<nlohmann::json> rounds;   ///< the log's events "certificate"
  index_t checks = 0;                   ///< events "count_check"
};

template <class T>
Run solve(const hs::CsrMatrix<T>& a, const hs::CsrMatrix<T>* b, const hs::SolverConfig& cfg) {
  const auto* test = ::testing::UnitTest::GetInstance()->current_test_info();
  std::string name = std::string(test->test_suite_name()) + "_" + test->name();
  std::replace(name.begin(), name.end(), '/', '_');
  const std::string path = hs::test::temp_dir() + "/fewer_counts_" + name + ".jsonl";
  hs::Solution<T> sol;
  {
    hs::Logger log(0, path);
    sol = hs::solve(a, b, cfg, &log);
  }
  Run r;
  r.report = sol.report;
  r.values = sol.eigenvalues;
  std::sort(r.values.begin(), r.values.end());
  std::ifstream in(path);
  for (std::string line; std::getline(in, line);)
  {
    auto j = nlohmann::json::parse(line);
    const std::string event = j.value("event", "");
    r.checks += event == "count_check" ? 1 : 0;
    if (event == "certificate") r.rounds.push_back(std::move(j));
  }
  return r;
}

/// Passed: the pairs are the nearest ones, and the window holds as many eigenvalues as counted.
void expect_true_claim(const Run& r, const std::vector<double>& all, double sigma, index_t k, double tol) {
  const auto& c = r.report.certificate;
  if (!c.passed) {
    EXPECT_FALSE(r.report.success);
    return;
  }
  EXPECT_EQ(std::count_if(all.begin(), all.end(), [&](double l) { return l > c.lower && l < c.upper; }),
            c.count_inertia);
  EXPECT_EQ(c.count_inertia, c.count_found);
  const auto want = nearest_of(all, sigma, k);
  ASSERT_EQ(r.values.size(), want.size());
  for (std::size_t i = 0; i < want.size(); ++i) EXPECT_NEAR(r.values[i], want[i], tol) << i;
}

template <class T>
class FewerCounts : public testing::Test {};
using Scalars = testing::Types<double, cplx>;
TYPED_TEST_SUITE(FewerCounts, Scalars);

// 1, 1.1, ..., the last ten 100, 101, ...: sigma below, among the lowest, inside, at the top.
template <class T>
std::pair<hs::CsrMatrix<T>, std::vector<double>> stairs() {
  std::vector<double> w;
  for (int i = 0; i < 390; ++i) w.push_back(1.0 + 0.1 * i);
  for (int i = 0; i < 10; ++i) w.push_back(100.0 + i);
  return {hs::test::prescribed_spectrum<T>(w, 4, 11), w};
}

TYPED_TEST(FewerCounts, NothingBelowTheWindow) {
  const auto [a, w] = stairs<TypeParam>();
  for (const double sigma : {-3.0, 0.98, 1.23}) {
    const Run r = solve<TypeParam>(a, nullptr, nearest(sigma, 6));
    ASSERT_TRUE(r.report.success) << sigma;
    expect_true_claim(r, w, sigma, 6, 1e-8);
    ASSERT_EQ(r.rounds.size(), 1u);
    EXPECT_EQ(r.rounds[0]["not_counted"], "lower");
    EXPECT_EQ(r.report.factor_stats.factorizations, 2) << sigma;  // sigma, b
    EXPECT_TRUE(std::isfinite(r.report.certificate.lower));
    EXPECT_NE(r.report.certificate.statement.find("nu(a) = 0 because"), std::string::npos);
  }
}

TYPED_TEST(FewerCounts, NothingAboveTheWindow) {
  const auto [a, w] = stairs<TypeParam>();
  for (const double sigma : {130.0, 107.3}) {
    const Run r = solve<TypeParam>(a, nullptr, nearest(sigma, 4));
    ASSERT_TRUE(r.report.success) << sigma;
    expect_true_claim(r, w, sigma, 4, 1e-7);
    EXPECT_EQ(r.rounds.at(0)["not_counted"], "upper");
    EXPECT_EQ(r.report.factor_stats.factorizations, 2) << sigma;  // sigma, a
  }
}

TYPED_TEST(FewerCounts, BothEndsInside) {
  const auto [a, w] = stairs<TypeParam>();
  const Run r = solve<TypeParam>(a, nullptr, nearest(20.03, 6));
  ASSERT_TRUE(r.report.success);
  expect_true_claim(r, w, 20.03, 6, 1e-8);
  EXPECT_EQ(r.rounds.at(0)["not_counted"], "");
  EXPECT_EQ(r.report.factor_stats.factorizations, 3);
}

// All eigenvalues are asked for: nothing lies beyond either end, and one of them is counted all the same.
TYPED_TEST(FewerCounts, OneEndIsAlwaysCounted) {
  std::vector<double> w;
  for (int i = 0; i < 40; ++i) w.push_back(1.0 + i);
  const auto a = hs::test::prescribed_spectrum<TypeParam>(w, 4, 23);
  const Run r = solve<TypeParam>(a, nullptr, nearest(20.3, 40));
  ASSERT_TRUE(r.report.success);
  expect_true_claim(r, w, 20.3, 40, 1e-8);
  EXPECT_EQ(r.report.factor_stats.factorizations, 2);  // sigma and one end
}

// Pairs are missing: below sigma fewer are found than its factorization counts, and both ends are
// counted; above sigma the count at b shows it. After the rerun a window is counted again only if
// it differs. (A count that needs a check may be factorized twice.)
TYPED_TEST(FewerCounts, MissingPairsAreFound) {
  const auto [a, w] = stairs<TypeParam>();
  index_t before = 0;
  for (const double sigma : {-3.0, 1.23, 20.03})
    for (const index_t drop : {1, 3, 5}) {
      SCOPED_TRACE(std::to_string(sigma) + " " + std::to_string(drop));
      const Run r = solve<TypeParam>(a, nullptr, nearest(sigma, 6, drop));
      ASSERT_TRUE(r.report.success);
      expect_true_claim(r, w, sigma, 6, 1e-8);
      EXPECT_GE(r.rounds.size(), 2u);
      index_t counts = 0;
      for (const auto& e : r.rounds) {
        const bool reused = e["counted_before"].template get<bool>();
        before += reused ? 1 : 0;
        if (!reused) counts += e["not_counted"] == "" ? 2 : 1;
        if (sigma > 20) {
          EXPECT_EQ(e["not_counted"], "");
        }
      }
      const auto least = static_cast<index_t>(r.rounds.size()) + counts;
      EXPECT_GE(r.report.factor_stats.factorizations, least);
      EXPECT_LE(r.report.factor_stats.factorizations, least + r.checks);
    }
  EXPECT_GE(before, 1);
}

// The rerun for the missing pairs is not possible: the certificate does not pass, and nothing is
// claimed about the end that was not counted.
TYPED_TEST(FewerCounts, NoClaimAboutTheUncountedEndWithoutAPass) {
  const auto [a, w] = stairs<TypeParam>();
  for (const double sigma : {-3.0, 130.0}) {
    hs::SolverConfig cfg = nearest(sigma, 6, 3);
    cfg.certificate_fault_count = 8;  // the refactorization at sigma fails
    const Run r = solve<TypeParam>(a, nullptr, cfg);
    EXPECT_FALSE(r.report.success);
    EXPECT_FALSE(r.report.certificate.passed);
    ASSERT_EQ(r.rounds.size(), 1u);
    EXPECT_EQ(r.rounds[0]["not_counted"], sigma < 0 ? "lower" : "upper");
    EXPECT_EQ(r.report.certificate.statement.find("because"), std::string::npos) << r.report.certificate.statement;
    EXPECT_NE(r.report.certificate.statement.find("not counted"), std::string::npos);
  }
}

// Random pencils, sigma anywhere, pairs removed: a passed certificate is always true, and all pass.
TYPED_TEST(FewerCounts, RandomPencils) {
  using T = TypeParam;
  int passed = 0, open = 0, before = 0, runs = 0;
  for (unsigned seed = 0; seed < 60; ++seed) {
    std::mt19937 gen(seed);
    const index_t n = 40 + static_cast<index_t>(gen() % 160);
    const auto a = hs::test::random_hermitian<T>(n, 0.05, seed);
    const auto b = hs::test::random_hpd<T>(n, 0.03, seed + 1000);
    const hs::CsrMatrix<T>* pb = seed % 2 ? &b : nullptr;
    const std::vector<double> all = hs::test::dense_eigenvalues<T>(a, pb);
    const double lo = *std::min_element(all.begin(), all.end()), hi = *std::max_element(all.begin(), all.end());
    const double u = std::uniform_real_distribution<double>(-0.2, 1.2)(gen);
    const double sigma = lo + (seed % 3 == 0 ? 0.03 * u : seed % 3 == 1 ? 1.0 - 0.03 * u : u) * (hi - lo);
    const index_t k = 1 + static_cast<index_t>(gen() % 12), drop = static_cast<index_t>(gen() % 3);
    SCOPED_TRACE("seed " + std::to_string(seed) + " n " + std::to_string(n) + " k " + std::to_string(k));
    const Run r = solve<T>(a, pb, nearest(sigma, k, std::min(drop, k - 1)));
    expect_true_claim(r, all, sigma, k, 1e-7 * std::max(std::abs(lo), std::abs(hi)));
    ++runs;
    passed += r.report.success ? 1 : 0;
    for (const auto& e : r.rounds) {
      open += e["not_counted"] != "" ? 1 : 0;
      before += e["counted_before"].get<bool>() ? 1 : 0;
    }
  }
  EXPECT_EQ(passed, runs);
  EXPECT_GE(open, 20);
  EXPECT_GE(before, 2);
}

// 2 is the sixth nearest eigenvalue to 1, three-fold; -1e-7, also three-fold, is farther by less
// than the residuals reach. The window that the rerun completes holds both, and its counts do not
// tell which is nearer: they are not reused.
TYPED_TEST(FewerCounts, CountedAgainWhereTheOrderIsOpen) {
  std::vector<double> w{0.9, 1.1, 1.3, 2.0, 2.0, 2.0, -1e-7, -1e-7, -1e-7};
  for (int i = 0; i < 191; ++i) w.push_back((i % 2 ? 1.0 : -1.0) * (4.0 + 0.05 * i));
  for (const unsigned seed : {1u, 2u, 3u, 4u}) {
    SCOPED_TRACE(seed);
    const auto a = hs::test::prescribed_spectrum<TypeParam>(w, 4, seed);
    hs::SolverConfig cfg = nearest(1.0, 6, 2);
    cfg.tol = 1e-6;
    const Run r = solve<TypeParam>(a, nullptr, cfg);
    ASSERT_TRUE(r.report.success);
    ASSERT_GE(r.rounds.size(), 2u);
    for (const auto& e : r.rounds) EXPECT_FALSE(e.value("counted_before", false));
    const auto want = nearest_of(w, 1.0, 6);
    for (std::size_t i = 0; i < want.size(); ++i) EXPECT_NEAR(r.values[i], want[i], 1e-5);
  }
}

// Each eigenvalue of `cluster` shares a block of 4 with three of `far`: small pivots in rows of the
// full scale. (Blocks of cluster eigenvalues alone are scaled up, and nothing is flagged.)
std::vector<double> beside(const std::vector<double>& cluster, const std::vector<double>& far) {
  std::vector<double> w;
  for (std::size_t i = 0; i < cluster.size(); ++i) {
    w.push_back(cluster[i]);
    for (std::size_t j = 0; j < 3; ++j) w.push_back(far[3 * i + j]);
  }
  return w;
}

// Eigenvalues 2e-9 apart around sigma beside a scale of 1: K(sigma) and K at both ends are flagged
// by the null-pivot detection. Each end is counted once, and checked with the factors of the count.
// Rounding decides whether an end is flagged at all (10 of 12 matrices in a trial), and whether the
// residuals reach over an end, so that windows follow (always in the complex debug build): most of
// the runs that need one round show it.
TYPED_TEST(FewerCounts, DenseCluster) {
  std::vector<double> cluster, far;
  for (int i = 0; i < 101; ++i) cluster.push_back(1e-10 + 2e-9 * (i - 50));
  for (int i = 0; i < 303; ++i) far.push_back((i % 2 ? 1.0 : -1.0) * (0.3 + 0.002 * i));
  hs::SolverConfig cfg = nearest(0.0, 9);
  cfg.tol = 1e-12;
  cfg.ordering = 0;
  int shown = 0, one_round = 0;
  for (unsigned seed = 17; seed < 25; ++seed) {
    SCOPED_TRACE(seed);
    const auto a = hs::test::prescribed_spectrum<TypeParam>(beside(cluster, far), 4, seed);
    const Run r = solve<TypeParam>(a, nullptr, cfg);
    ASSERT_TRUE(r.report.success);
    EXPECT_EQ(r.report.certificate.count_inertia, r.report.certificate.count_found);
    EXPECT_NEAR(static_cast<double>(r.report.certificate.count_inertia), 9.0, 2.0);
    if (r.rounds.size() != 1) continue;
    ++one_round;
    // sigma with and without detection, a, b
    shown += r.report.factor_stats.factorizations == 4 && r.checks == 2 ? 1 : 0;
  }
  EXPECT_GE(2 * shown, one_round);
}

// K(sigma) in single precision is flagged by eigenvalues much farther from sigma than those that a
// double-precision count is flagged by: the ends are counted as usual, with nothing to check.
TYPED_TEST(FewerCounts, SinglePrecisionShiftBesideEigenvalues) {
  std::vector<double> cluster, far;
  for (int i = 0; i < 40; ++i) cluster.push_back(1.0 + 1e-3 * i);
  for (int i = 0; i < 120; ++i) far.push_back((i % 2 ? 1.0 : -1.0) * (3.0 + 0.1 * i));
  const std::vector<double> w = beside(cluster, far);
  const auto a = hs::test::prescribed_spectrum<TypeParam>(w, 4, 19);
  hs::SolverConfig cfg = nearest(1.0203, 5);
  cfg.factor_precision = hs::FactorPrecision::Single;
  const Run r = solve<TypeParam>(a, nullptr, cfg);
  ASSERT_TRUE(r.report.success);
  expect_true_claim(r, w, 1.0203, 5, 1e-8);
  EXPECT_EQ(r.checks, 0);
}

}  // namespace
