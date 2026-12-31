// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Parameter sweeps (hs::Sweep, include/hsolve/sweep.hpp): every point is compared with the exact
// spectrum and with a single solve, whatever was reused for it - also where the start block says
// nothing about a new eigenvalue, and after a point that failed.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "hsolve/error.hpp"
#include "hsolve/solver.hpp"
#include "hsolve/sweep.hpp"
#include "hsolve/util.hpp"
#include "support/fixtures.hpp"

namespace {

using hs::cplx;
using hs::index_t;

hs::SolverConfig config(hs::TargetMode mode = hs::TargetMode::Nearest) {
  hs::SolverConfig cfg;
  cfg.target.mode = mode;
  cfg.tol = 1e-10;
  cfg.threads = 2;
  cfg.memory_budget_gb = 4.0;
  return cfg;
}

hs::SolverConfig nearest(double sigma, index_t k) {
  hs::SolverConfig cfg = config();
  cfg.target.sigma = sigma;
  cfg.target.k = k;
  return cfg;
}

/// Anisotropic Laplacian L_x + c L_y of an nx x ny box: the pattern does not depend on c, the
/// eigenvalues are lambda_i(nx) + c lambda_j(ny), and they cross as c moves.
template <class T>
hs::CsrMatrix<T> box(index_t nx, index_t ny, double c) {
  hs::CsrMatrix<T> a = hs::test::laplacian_2d<T>(nx, ny);  // x is the inner index
  for (index_t i = 0; i < a.nrows; ++i)
    for (index_t p = a.rowptr[i]; p < a.rowptr[i + 1]; ++p) {
      const index_t d = std::abs(static_cast<index_t>(a.colind[p]) - i);
      if (d != 1) a.values[p] = d == 0 ? 2.0 + 2.0 * c : -c;
    }
  return a;
}

std::vector<double> box_values(index_t nx, index_t ny, double c) {
  std::vector<double> w;
  for (const double x : hs::test::laplacian_1d_eigenvalues(nx))
    for (const double y : hs::test::laplacian_1d_eigenvalues(ny)) w.push_back(x + c * y);
  std::sort(w.begin(), w.end());
  return w;
}

std::vector<double> nearest_of(std::vector<double> w, double sigma, index_t k) {
  std::sort(w.begin(), w.end(), [&](double a, double b) { return std::abs(a - sigma) < std::abs(b - sigma); });
  w.resize(static_cast<std::size_t>(k));
  std::sort(w.begin(), w.end());
  return w;
}

std::vector<double> sorted(std::vector<double> w) {
  std::sort(w.begin(), w.end());
  return w;
}

void expect_values(const std::vector<double>& got, const std::vector<double>& want, double tol) {
  ASSERT_EQ(got.size(), want.size());
  const std::vector<double> x = sorted(got);
  for (std::size_t i = 0; i < want.size(); ++i) EXPECT_NEAR(x[i], want[i], tol) << i;
}

/// The point's report claims what the spectrum holds.
void expect_proven(const hs::SolveReport& r, const std::vector<double>& all) {
  ASSERT_TRUE(r.success) << r.to_json();
  ASSERT_TRUE(r.certificate.performed && r.certificate.passed);
  EXPECT_EQ(r.certificate.method, "exact");
  EXPECT_EQ(std::count_if(all.begin(), all.end(),
                          [&](double l) { return l > r.certificate.lower && l < r.certificate.upper; }),
            r.certificate.count_inertia);
  for (const auto& p : r.pairs) EXPECT_TRUE(p.accepted);
}

template <class T>
class DriverSweep : public testing::Test {};
using Scalars = testing::Types<double, cplx>;
TYPED_TEST_SUITE(DriverSweep, Scalars);

template <class T>
void every_point_as_a_single_solve(index_t kK) {
  constexpr index_t kX = 23, kY = 17;
  hs::Sweep<T> sweep;
  std::int64_t solves = 0, single_solves = 0, factorizations = 0, single_factorizations = 0;
  for (int i = 0; i < 9; ++i) {
    const double c = 1.0 + 0.05 * i;
    SCOPED_TRACE(c);
    const auto a = box<T>(kX, kY, c);
    const std::vector<double> all = box_values(kX, kY, c);
    const auto cfg = nearest(1.3, kK);
    const auto one = hs::solve<T>(a, nullptr, cfg);
    const auto got = sweep.solve(a, nullptr, cfg);
    expect_proven(got.report, all);
    expect_values(got.eigenvalues, nearest_of(all, 1.3, kK), 1e-9);
    expect_values(got.eigenvalues, sorted(one.eigenvalues), 1e-9);
    const hs::SweepReport& s = got.report.sweep;
    EXPECT_TRUE(s.active);
    EXPECT_EQ(s.point, i);
    EXPECT_EQ(s.analysis_reused, i > 0);
    EXPECT_EQ(s.new_analysis, i > 0 ? "" : "first point");
    EXPECT_EQ(s.start_vectors >= kK, i > 0);
    EXPECT_FALSE(s.fallback);
    EXPECT_FALSE(one.report.sweep.active);
    // The statistics are those of the point, not of the sweep.
    EXPECT_LE(got.report.factor_stats.factorizations, one.report.factor_stats.factorizations + 1);
    EXPECT_EQ(got.report.factor_stats.estimate.factor_entries, one.report.factor_stats.estimate.factor_entries);
    EXPECT_EQ(got.report.factor_options.threads, one.report.factor_options.threads);
    EXPECT_FALSE(one.report.sweep.predicted_window);
    if (i > 0) {
      EXPECT_EQ(s.predicted_window, kK <= 12);
      solves += got.report.factor_stats.solves;
      single_solves += one.report.factor_stats.solves;
      factorizations += got.report.factor_stats.factorizations;
      single_factorizations += one.report.factor_stats.factorizations;
    }
  }
  if (kK <= 12) {  // two factorizations instead of three, and the run starts at the window's end
    EXPECT_LE(factorizations, single_factorizations - 8);
  } else {
    EXPECT_LT(solves, single_solves);
  }
}

TYPED_TEST(DriverSweep, EveryPointAsASingleSolve) {
  every_point_as_a_single_solve<TypeParam>(6);
  every_point_as_a_single_solve<TypeParam>(20);
}

// The window predicted from the last point holds too few or far too many eigenvalues, or not the
// nearest ones: the point is solved from its shift, and nothing is wrong or missing.
TYPED_TEST(DriverSweep, WindowsPredictedWrongly) {
  using T = TypeParam;
  std::vector<double> evenly;
  for (int j = 0; j < 400; ++j) evenly.push_back(1.0 + 0.1 * j);
  const auto with = [&](int first, int count, double from, double step) {
    std::vector<double> w = evenly;
    for (int j = 0; j < count; ++j) w[static_cast<std::size_t>(first + j)] = from + step * j;
    return w;
  };
  struct Step {
    std::vector<double> w;
    bool predicted;
  };
  const std::vector<Step> steps = {
      {evenly, false},                      // the first point
      {evenly, true},                       //
      {with(80, 20, 60.0, 0.1), false},     // those around the shift are gone
      {evenly, false},                      // twenty in the wide window that was left
      {evenly, true},                       //
      {with(200, 40, 9.9, 0.005), false},   // forty more
      {with(88, 5, 60.0, 0.1), false},      // fewer than k, all of them on one side
  };
  hs::Sweep<T> sweep;
  for (std::size_t i = 0; i < steps.size(); ++i) {
    SCOPED_TRACE(i);
    const auto a = hs::test::prescribed_spectrum<T>(steps[i].w, 4, 5);
    const auto got = sweep.solve(a, nullptr, nearest(10.031, 4));
    expect_proven(got.report, steps[i].w);
    expect_values(got.eigenvalues, nearest_of(steps[i].w, 10.031, 4), 1e-8);
    EXPECT_EQ(got.report.sweep.predicted_window, steps[i].predicted);
    EXPECT_FALSE(got.report.sweep.fallback);
  }
}

// With a null space next to the wanted eigenvalues no window reaches zero, filtered or not.
template <class T>
void null_space_beside_the_window(double zero_filter_tol) {
  hs::Sweep<T> sweep;
  for (int i = 0; i < 5; ++i) {
    SCOPED_TRACE(i);
    std::vector<double> w(100, 0.0);
    for (int j = 0; j < 200; ++j) w.push_back(1.0 + 0.02 * i + 0.4 * j);
    const auto a = hs::test::prescribed_spectrum<T>(w, 6, 7);
    for (const double sigma : {1.3, 6.1}) {
      auto cfg = nearest(sigma, 4);
      cfg.zero_filter_tol = zero_filter_tol;
      const auto got = sweep.solve(a, nullptr, cfg);
      std::vector<double> positive(w.begin() + 100, w.end());
      ASSERT_TRUE(got.report.success) << got.report.to_json();
      expect_values(got.eigenvalues, nearest_of(positive, sigma, 4), 1e-8);
      const auto& cert = got.report.certificate;
      EXPECT_TRUE(!got.report.sweep.predicted_window || cert.lower > 0.0) << cert.lower;
    }
  }
}

TYPED_TEST(DriverSweep, NullSpaceBesideTheWindow) {
  null_space_beside_the_window<TypeParam>(-1.0);
  null_space_beside_the_window<TypeParam>(1e-10);
}

// An eigenvalue whose vector is orthogonal to all of the last point's enters the window next to the
// shift: the start block has nothing of it but its random part of 1e-6.
TYPED_TEST(DriverSweep, NewEigenvalueInTheWindow) {
  using T = TypeParam;
  hs::Sweep<T> sweep;
  for (int i = 0; i < 6; ++i) {
    SCOPED_TRACE(i);
    std::vector<double> w;
    for (int j = 0; j < 400; ++j) w.push_back(1.0 + 0.1 * j);
    if (i >= 2) w[300] = 10.02 + 1e-3 * i;            // was 31: suddenly the nearest one
    if (i >= 4) w[200] = w[201] = w[202] = 9.985;     // and three equal ones
    const auto a = hs::test::prescribed_spectrum<T>(w, 4, 5);
    const auto got = sweep.solve(a, nullptr, nearest(10.01, 5));
    expect_proven(got.report, w);
    expect_values(got.eigenvalues, nearest_of(w, 10.01, 5), 1e-8);
    EXPECT_EQ(got.report.sweep.analysis_reused, i > 0);
  }
}

// The same matrices again: the start block spans the wanted space up to 1e-6, and the run must still
// get beyond it. A shift that moves, and another k.
TYPED_TEST(DriverSweep, SameMatricesOtherTargets) {
  using T = TypeParam;
  std::vector<double> w;
  for (int j = 0; j < 300; ++j) w.push_back(1.0 + 0.1 * j + (j % 7 == 0 ? 0.03 : 0.0));
  const auto a = hs::test::prescribed_spectrum<T>(w, 5, 8);
  hs::Sweep<T> sweep;
  const std::vector<std::pair<double, index_t>> targets = {{8.02, 6}, {8.02, 6}, {8.4, 6}, {8.4, 20}, {25.0, 1}, {8.02, 9}};
  for (const auto& [sigma, k] : targets) {
    SCOPED_TRACE(sigma);
    const auto got = sweep.solve(a, nullptr, nearest(sigma, k));
    expect_proven(got.report, w);
    expect_values(got.eigenvalues, nearest_of(w, sigma, k), 1e-8);
  }
}

TYPED_TEST(DriverSweep, GeneralizedAndWindows) {
  using T = TypeParam;
  hs::Sweep<T> sweep;
  const auto b0 = hs::test::random_hpd<T>(300, 0.01, 3);
  for (int i = 0; i < 6; ++i) {
    SCOPED_TRACE(i);
    auto a = hs::test::random_hermitian<T>(300, 0.01, 4);
    for (index_t r = 0; r < a.nrows; ++r)
      for (index_t p = a.rowptr[r]; p < a.rowptr[r + 1]; ++p)
        if (a.colind[p] == r) a.values[p] += 0.02 * i * std::sin(static_cast<double>(r));
    auto b = b0;
    for (auto& v : b.values) v *= 1.0 + 0.01 * i;
    const auto all = hs::test::dense_eigenvalues<T>(a, &b);
    hs::SolverConfig cfg = nearest(0.1, 5);
    std::vector<double> want = nearest_of(all, 0.1, 5);
    if (i == 2 || i == 3) {
      cfg = config(hs::TargetMode::Interval);
      cfg.target.lower = 0.5 * (all[40] + all[41]);
      cfg.target.upper = 0.5 * (all[60] + all[61]);
      want.assign(all.begin() + 41, all.begin() + 61);
    } else if (i == 4) {
      cfg = config(hs::TargetMode::Smallest);
      cfg.target.k = 7;
      want.assign(all.begin(), all.begin() + 7);
    }
    const auto got = sweep.solve(a, &b, cfg);
    expect_proven(got.report, all);
    expect_values(got.eigenvalues, want, 1e-8 * (1.0 + std::abs(all.back())));
    EXPECT_EQ(got.report.sweep.analysis_reused, i > 0) << got.report.sweep.new_analysis;
    if (i >= 2 && i <= 4) {
      EXPECT_EQ(got.report.sweep.start_vectors, 0);
    }
  }
}

// What does not fit the analysis is solved in full, and the report says why; the next point reuses
// the new one.
TYPED_TEST(DriverSweep, ChangesThatNeedAnAnalysis) {
  using T = TypeParam;
  const auto cfg = nearest(1.3, 4);
  const auto a = box<T>(15, 14, 1.1);
  auto wider = hs::test::random_hermitian<T>(a.nrows, 0.02, 9);  // another pattern, same order
  const auto larger = box<T>(16, 14, 1.1);
  auto mass = hs::test::laplacian_1d<T>(a.nrows);  // 4 on the diagonal: dominant
  for (index_t i = 0; i < mass.nrows; ++i)
    for (index_t p = mass.rowptr[i]; p < mass.rowptr[i + 1]; ++p)
      if (mass.colind[p] == i) mass.values[p] = 4.0;
  auto indefinite = mass;
  indefinite.values[0] = -4.0;
  auto other_mass = hs::test::random_hpd<T>(a.nrows, 0.01, 6);
  hs::Sweep<T> sweep;
  const auto run = [&](const hs::CsrMatrix<T>& x, const hs::CsrMatrix<T>* y, const hs::SolverConfig& c,
                       const std::string& why) {
    SCOPED_TRACE(why);
    const auto got = sweep.solve(x, y, c);
    EXPECT_TRUE(got.report.success);
    EXPECT_EQ(got.report.sweep.new_analysis, why);
    EXPECT_EQ(got.report.sweep.analysis_reused, why.empty());
    EXPECT_EQ(got.report.sweep.start_vectors > 0, why.empty() && got.report.problem != hs::ProblemType::GeneralizedIndefinite);
    EXPECT_FALSE(got.report.sweep.fallback);
    expect_values(got.eigenvalues, sorted(hs::solve<T>(x, y, c).eigenvalues), 1e-8);
  };
  run(a, nullptr, cfg, "first point");
  run(a, nullptr, cfg, "");
  run(wider, nullptr, cfg, "the pattern of A changed");
  run(wider, nullptr, cfg, "");
  run(larger, nullptr, cfg, "the order changed");
  run(a, nullptr, cfg, "the order changed");
  run(a, &mass, cfg, "B is new");
  run(a, &mass, cfg, "");
  run(a, &other_mass, cfg, "the pattern of B changed");
  run(a, &mass, cfg, "the pattern of B changed");
  run(a, &indefinite, cfg, "the type of the problem changed");
  run(a, &indefinite, cfg, "");
  run(a, nullptr, cfg, "B is gone");
  auto one_thread = cfg;
  one_thread.threads = 1;
  run(a, nullptr, one_thread, "the thread count changed");
  auto ordering = one_thread;
  ordering.ordering = 0;
  run(a, nullptr, ordering, "the options of the factorization changed");
  run(a, nullptr, ordering, "");
  sweep.reset();
  run(a, nullptr, ordering, "first point");
}

TYPED_TEST(DriverSweep, FactorsThatAreNotKept) {
  using T = TypeParam;
  const auto a = box<T>(15, 14, 1.1);
  const auto want = sorted(hs::solve<T>(a, nullptr, nearest(1.3, 4)).eigenvalues);
  const auto twice = [&](const hs::SolverConfig& cfg, const std::string& why) {
    SCOPED_TRACE(why);
    hs::Sweep<T> sweep;
    for (int i = 0; i < 2; ++i) {
      const auto got = sweep.solve(a, nullptr, cfg);
      EXPECT_TRUE(got.report.success);
      EXPECT_FALSE(got.report.sweep.analysis_reused);
      EXPECT_EQ(got.report.sweep.new_analysis, i == 0 ? "first point" : why);
      EXPECT_EQ(got.report.sweep.start_vectors > 0, i > 0);
      expect_values(got.eigenvalues, want, 1e-9);
    }
  };
  auto cfg = nearest(1.3, 4);
  cfg.factor_precision = hs::FactorPrecision::Single;
  twice(cfg, "single-precision and BLR factors are analysed at every point");
  cfg = nearest(1.3, 4);
  cfg.out_of_core = hs::Toggle::On;
  twice(cfg, "factors out of core are analysed at every point");
}

// Without a completeness check nothing would notice an eigenvalue that the start from the last point's
// vectors hides: such a point starts at random, as a single solve does.
TYPED_TEST(DriverSweep, NoStartVectorsWithoutACheck) {
  using T = TypeParam;
  for (const bool method_off : {true, false}) {
    SCOPED_TRACE(method_off);
    hs::Sweep<T> sweep;
    for (int i = 0; i < 5; ++i) {
      SCOPED_TRACE(i);
      std::vector<double> w;
      for (int j = 0; j < 400; ++j) w.push_back(1.0 + 0.1 * j);
      if (i >= 2) w[300] = 10.02;  // was 31: suddenly in the window, orthogonal to the old vectors
      const auto a = hs::test::prescribed_spectrum<T>(w, 4, 5);
      auto cfg = nearest(10.01, 5);
      cfg.tol = 1e-5;
      if (method_off)
        cfg.certificate = hs::CertificateMode::Off;
      else
        cfg.inertia_check = hs::Toggle::Off;
      const auto got = sweep.solve(a, nullptr, cfg);
      ASSERT_TRUE(got.report.success);
      EXPECT_FALSE(got.report.certificate.performed);
      expect_values(got.eigenvalues, nearest_of(w, 10.01, 5), 1e-3);
      expect_values(got.eigenvalues, sorted(hs::solve<T>(a, nullptr, cfg).eigenvalues), 1e-3);
      EXPECT_EQ(got.report.sweep.start_vectors, 0);
      EXPECT_EQ(got.report.sweep.analysis_reused, i > 0);
    }
  }
}

// Inexact factors are rejected and the point is solved again with double ones: from the start, not
// from the vectors and the window that the rejected attempt has just left.
TYPED_TEST(DriverSweep, PrecisionFallbackStartsAnew) {
  using T = TypeParam;
  hs::Sweep<T> sweep;
  for (int i = 0; i < 3; ++i) {
    SCOPED_TRACE(i);
    const auto a = box<T>(19, 14, 1.2 + 0.05 * i);
    const auto all = hs::test::dense_eigenvalues<T>(a, nullptr);
    auto cfg = nearest(1.3, 6);
    cfg.factor_precision = hs::FactorPrecision::Single;
    cfg.inexact_fault_reject = true;
    const auto got = sweep.solve(a, nullptr, cfg);
    expect_proven(got.report, all);
    expect_values(got.eigenvalues, nearest_of(all, 1.3, 6), 1e-9);
    EXPECT_TRUE(got.report.precision.fallback);
    EXPECT_FALSE(got.report.sweep.predicted_window);
    EXPECT_EQ(got.report.sweep.start_vectors, 0);
    EXPECT_FALSE(got.report.sweep.fallback);
  }
}

// A point that fails: the error is the point's own, and the points after it are solved.
TYPED_TEST(DriverSweep, FailuresInTheMiddle) {
  using T = TypeParam;
  const auto cfg = nearest(1.3, 5);
  const auto a = box<T>(19, 14, 1.2);
  const auto all = hs::test::dense_eigenvalues<T>(a, nullptr);
  const auto good = [&](hs::Sweep<T>& sweep) {
    const auto got = sweep.solve(a, nullptr, cfg);
    expect_proven(got.report, all);
    expect_values(got.eigenvalues, nearest_of(all, 1.3, 5), 1e-9);
    return got.report.sweep;
  };
  hs::Sweep<T> sweep;
  good(sweep);
  // Rejected before anything was touched: the analysis stays.
  auto bad = a;
  bad.values[1] *= 3.0;
  try {
    sweep.solve(bad, nullptr, cfg);
    ADD_FAILURE() << "not Hermitian";
  } catch (const hs::Error& e) {
    EXPECT_EQ(e.code(), hs::Error::Code::NotHermitian);
  }
  hs::SweepReport s = good(sweep);
  EXPECT_TRUE(s.analysis_reused);
  EXPECT_EQ(s.point, 2);
  // No memory for it, also not in full.
  auto tight = cfg;
  tight.memory_budget_gb = 1e-3;
  try {
    sweep.solve(a, nullptr, tight);
    ADD_FAILURE() << "over the budget";
  } catch (const hs::Error& e) {
    EXPECT_EQ(e.code(), hs::Error::Code::OutOfMemoryBudget);
  }
  s = good(sweep);
  EXPECT_FALSE(s.analysis_reused);
  EXPECT_EQ(s.new_analysis, "the point before ended with an error");
  EXPECT_TRUE(good(sweep).analysis_reused);
  // Failed with what it reused: solved again in full, and that is the result.
  auto reject = cfg;
  reject.sweep_fault_reject = true;
  const auto again = sweep.solve(a, nullptr, reject);
  expect_proven(again.report, all);
  EXPECT_TRUE(again.report.sweep.fallback);
  EXPECT_EQ(again.report.sweep.fallback_reason, "fault injection");
  EXPECT_FALSE(again.report.sweep.analysis_reused);
  EXPECT_EQ(again.report.sweep.start_vectors, 0);
  EXPECT_EQ(again.report.sweep.new_analysis, "solved again in full after a failure");
  EXPECT_GT(again.report.sweep.attempt_s, 0.0);
  EXPECT_TRUE(good(sweep).analysis_reused);
}

// Pairs lost by the first run (fault injection) are found by the counts in a sweep too.
TYPED_TEST(DriverSweep, LostPairsAreFound) {
  using T = TypeParam;
  hs::Sweep<T> sweep;
  for (int i = 0; i < 4; ++i) {
    const auto a = box<T>(19, 14, 1.2 + 0.1 * i);
    const auto all = hs::test::dense_eigenvalues<T>(a, nullptr);
    auto cfg = nearest(1.3, 6);
    cfg.certificate_fault_drop = 2;
    const auto got = sweep.solve(a, nullptr, cfg);
    expect_proven(got.report, all);
    expect_values(got.eigenvalues, nearest_of(all, 1.3, 6), 1e-9);
  }
}

TEST(DriverSweepReport, JsonOnlyInASweep) {
  const auto a = box<double>(12, 11, 1.1);
  const auto cfg = nearest(1.3, 3);
  EXPECT_FALSE(nlohmann::json::parse(hs::solve<double>(a, nullptr, cfg).report.to_json()).contains("sweep"));
  hs::Sweep<double> sweep;
  sweep.solve(a, nullptr, cfg);
  const auto j = nlohmann::json::parse(sweep.solve(a, nullptr, cfg).report.to_json()).at("sweep");
  EXPECT_EQ(j.at("point"), 1);
  EXPECT_EQ(j.at("analysis_reused"), true);
  EXPECT_EQ(j.at("new_analysis"), "");
  EXPECT_GE(j.at("start_vectors").get<int>(), 3);
  EXPECT_EQ(j.at("fallback"), false);
  EXPECT_EQ(j.at("fallback_reason"), "");
  EXPECT_EQ(j.at("attempt_s"), 0.0);
  EXPECT_FALSE(hs::SolverConfig{}.sweep_fault_reject);
  EXPECT_TRUE(hs::parse_config(R"({"sweep_fault_reject": true})").sweep_fault_reject);
  EXPECT_THROW(hs::parse_config(R"({"sweep_fault_reject": 1})"), hs::Error);
}

// The memory of a long sweep: what a point leaves behind does not add up. The resident memory goes up
// and down by several MB from point to point (the allocator keeps freed pages), so the lowest value
// of 20 points is compared with that of 20 points 70 points later: the block of vectors of each point
// (n k = 3300 x 6 numbers, 0.15 MB) would already add 11 MB.
TEST(DriverSweepMemory, DoesNotGrow) {
  hs::Sweep<double> sweep;
  std::int64_t early = std::numeric_limits<std::int64_t>::max(), late = early;
#ifdef __SANITIZE_ADDRESS__
  const int most = 100;  // it keeps freed memory, so the resident size says nothing; its own leak check does
#else
  const int most = 400;
#endif
  // The allocator returns memory at irregular times: without a leak 20 solves can lie 17 MB above 20 others.
  // That passes; a leak grows on, and is above the bound however long one goes on.
  for (int i = 0; i < 100 || (late - early >= 8 << 20 && i < most); ++i) {
    const auto got = sweep.solve(box<double>(60, 55, 1.0 + 0.01 * (i % 60)), nullptr, nearest(0.5, 6));
    ASSERT_TRUE(got.report.success);
    if (i >= 10 && i < 30) early = std::min(early, hs::current_rss_bytes());
    if (i >= 80) late = std::min(late, hs::current_rss_bytes());
  }
#ifndef __SANITIZE_ADDRESS__
  EXPECT_LT(late - early, 8 << 20);
#endif
}

}  // namespace
