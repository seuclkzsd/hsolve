// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// What the verdict is given (driver/evidence, DESIGN §3.6-8e): bounds that have to hold against the
// exact eigenvalues, whatever the scales in the problem; and the fields that a solve reports.
// Compiled with -ffp-contract=off (double-double arithmetic).
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <nlohmann/json.hpp>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include "driver/evidence.hpp"
#include "driver/internal.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/solver.hpp"
#include "hsolve/sparse.hpp"
#include "linalg/blas_lapack.hpp"
#include "support/exact_pencil.hpp"
#include "support/fixtures.hpp"
#include "support/ldl_reader.hpp"

namespace {

using hs::cplx;
using hs::index_t;
using hs::TargetMode;
using hs::driver::BSign;
using hs::driver::Reason;
using hs::test::Exact;
using hs::test::Random;

std::size_t at(index_t i) { return static_cast<std::size_t>(i); }

hs::SolverConfig config() {
  hs::SolverConfig cfg;
  cfg.threads = 1;
  cfg.memory_budget_gb = 4.0;
  return cfg;
}

template <class T>
class EvidenceTyped : public ::testing::Test {};
using Scalars = ::testing::Types<double, cplx>;
TYPED_TEST_SUITE(EvidenceTyped, Scalars);

// As many eigenvalues as values lie in every group, also with entries of 1e14 beside those that
// matter: the pairs are exact eigenvectors, changed by a known amount in one other eigenvector.
TYPED_TEST(EvidenceTyped, TheBoundsOfThePairsHold) {
  using T = TypeParam;
  double tightest = 1e300;
  for (unsigned seed = 1; seed <= 60; ++seed) {
    Random r(seed);
    std::vector<double> lam;
    const int n = 30 + r.below(30);
    for (int i = 0; i < n; ++i) lam.push_back(1.0 + r.below(200) * 0.25);
    const bool penalty = seed % 2 == 0;
    if (penalty)
      for (int i = 0; i < 3; ++i) lam[at(r.below(n))] = std::ldexp(1.0 + r.below(8), 44);
    const Exact<T> p(lam, 1 + r.below(4), r.below(12), r);
    const double theta = 0.999 * p.least();
    const index_t m = 1 + r.below(20);  // more than one block of columns
    std::vector<index_t> of;
    for (index_t j = 0; j < n && static_cast<index_t>(of.size()) < m; ++j)
      if (lam[at(j)] < 1e6) of.push_back(j);
    const auto count = static_cast<index_t>(of.size());
    hs::DenseMatrix<T> x(n, count);
    std::vector<double> value;
    const double part = std::ldexp(1.0, -10 - r.below(12));
    for (index_t j = 0; j < count; ++j) {
      const index_t own = of[at(j)], other = of[at((j + 1) % count)];
      const double c = std::sqrt(1.0 - part * part);
      for (index_t i = 0; i < n; ++i)
        x(i, j) = T(c) * p.x(i, own) + (count > 1 ? T(part) * p.x(i, other) : T(0));
      value.push_back(lam[at(own)]);
    }
    const auto b = hs::driver::bound_pairs<T>(p.a, &p.b, theta, value, {&x}, 1.0, 1.0);
    for (index_t j = 0; j < count && count > 1; ++j) {
      // A x - l B x = part (l' - l) B x', whose norm in B^-1 is part |l' - l|.
      const double exact = part * std::abs(lam[at(of[at((j + 1) % count)])] - value[at(j)]);
      EXPECT_GE(b.residual[at(j)], exact * (1.0 - 1e-9)) << "seed " << seed;
      if (exact > 0.0) tightest = std::min(tightest, b.residual[at(j)] / exact);
      // The value that belongs to the vector, whichever was given.
      const double own = value[at(j)], other = lam[at(of[at((j + 1) % count)])];
      EXPECT_NEAR(b.quotient[at(j)], own + part * part * (other - own), 1e-12 * own)
          << "seed " << seed;
    }
    ASSERT_LT(b.gram, 0.5) << "seed " << seed;
    std::vector<index_t> order(value.size());
    std::iota(order.begin(), order.end(), index_t{0});
    std::sort(order.begin(), order.end(),
              [&](index_t i, index_t j) { return value[at(i)] < value[at(j)]; });
    std::vector<double> l, rho;
    for (const index_t j : order) l.push_back(value[at(j)]), rho.push_back(b.residual[at(j)]);
    for (const auto& g : hs::driver::value_groups(l, rho, b.gram)) {
      const auto inside = std::count_if(lam.begin(), lam.end(), [&](double v) {
        return v >= g.lower && v <= g.upper;
      });
      EXPECT_GE(inside, g.size()) << "seed " << seed;
    }
  }
  EXPECT_LT(tightest, 3.0);  // a bound, not a mere large number
}

// Exact eigenvectors have residuals that are nothing but rounding - of the noise bound, not of a
// product with 2^44 in double precision (2^-9).
TYPED_TEST(EvidenceTyped, HugeEntriesDoNotHideSmallResiduals) {
  using T = TypeParam;
  Random r(4);
  std::vector<double> lam;
  for (int i = 0; i < 40; ++i) lam.push_back(1.0 + 0.5 * i);
  lam[7] = std::ldexp(3.0, 44);
  const Exact<T> p(lam, 3, 0, r);
  hs::DenseMatrix<T> x(40, 2);
  std::copy_n(p.x.col(6), 40, x.col(0));  // in the chain of the huge one
  std::copy_n(p.x.col(20), 40, x.col(1));
  const auto b =
      hs::driver::bound_pairs<T>(p.a, &p.b, p.least() * 0.99, {lam[6], lam[20]}, {&x}, 1.0, 1.0);
  EXPECT_LT(b.residual[0], 1e-14);
  EXPECT_LT(b.gram, 1e-12);
  EXPECT_LT(b.defect[0], 1e-14);
}

// What the last places of the entries of A may do to a value: |x|^H |A| |x| units, for a vector of
// any length, and only where the value is small enough for it to matter.
TYPED_TEST(EvidenceTyped, TheRoundingOfTheEntries) {
  using T = TypeParam;
  const index_t n = 50;
  const auto a = hs::test::laplacian_1d<T>(n);  // 2 on the diagonal, -1 beside it
  hs::DenseMatrix<T> x(n, 3);
  for (index_t i = 0; i < n; ++i) {
    x(i, 0) = T(1.0 / std::sqrt(50.0));
    x(i, 1) = T((i % 2 == 0 ? 1.0 : -1.0) / std::sqrt(40.0));
    x(i, 2) = x(i, 0);
  }
  const auto b =
      hs::driver::bound_pairs<T>(a, nullptr, 1.0, {1e-16, -1e-14, 0.5}, {&x}, 4.0, 1.0);
  const double sum = (2.0 * 50 + 2.0 * 49) / 50;
  ASSERT_EQ(b.entries.size(), 3u);
  EXPECT_NEAR(b.entries[0], 0x1p-52 * sum, 1e-12 * 0x1p-52);
  EXPECT_NEAR(b.entries[1], 0x1p-52 * sum, 1e-12 * 0x1p-52);
  EXPECT_EQ(b.entries[2], 0.0);
  EXPECT_EQ(b.of({2, 0}).entries, (std::vector<double>{0.0, b.entries[0]}));
}

TYPED_TEST(EvidenceTyped, NothingToMeasure) {
  using T = TypeParam;
  const auto a = hs::test::laplacian_1d<T>(20);
  const hs::DenseMatrix<T> none(20, 0);
  const auto b = hs::driver::bound_pairs<T>(a, nullptr, 1.0, {}, {&none}, 4.0, 1.0);
  EXPECT_TRUE(b.residual.empty());
  EXPECT_EQ(b.gram, 0.0);
}

// Every bound of B that is called proven is below the least eigenvalue, and one is found wherever
// that is not tiny.
TYPED_TEST(EvidenceTyped, TheBoundOfBIsBelowItsLeastEigenvalue) {
  using T = TypeParam;
  int found = 0, by_count = 0;
  for (unsigned seed = 1; seed <= 40; ++seed) {
    Random r(seed);
    std::vector<double> lam(at(30 + r.below(40)), 1.0);
    const Exact<T> p(lam, 1 + r.below(7), r.below(10), r);
    const double exact = p.least();
    const hs::SolverConfig cfg = config();
    hs::SolveReport rep;
    hs::driver::PhaseClock clock;
    hs::driver::Ctx c{cfg, nullptr, rep, clock};
    const auto w = hs::driver::b_weight(c, &p.b, true);
    if (w.proven) {
      EXPECT_LE(w.value, exact * (1.0 + 1e-10)) << "seed " << seed << ", " << w.source;
    }
    found += w.proven ? 1 : 0;
    by_count += w.source == "inertia_count" ? 1 : 0;
    EXPECT_LE(hs::driver::dominance_bound(p.b), exact * (1.0 + 1e-10)) << "seed " << seed;
  }
  EXPECT_EQ(found, 40);
  EXPECT_GT(by_count, 3);
}

// B = [1 1-e; 1-e 1] in blocks: the least eigenvalue e, positive, zero or negative.
TYPED_TEST(EvidenceTyped, ABThatIsNotDefiniteHasNoBound) {
  using T = TypeParam;
  for (const double e : {1e-3, 1e-9, 0.0, -1e-3}) {
    std::vector<index_t> row, col;
    std::vector<T> v;
    for (index_t i = 0; i < 20; ++i) {
      row.push_back(i), col.push_back(i), v.push_back(T(1));
      row.push_back(i), col.push_back(i ^ 1), v.push_back(T(1.0 - (i < 2 ? e : 0.5)));
    }
    const auto b = hs::csr_from_coo<T>(20, 20, row, col, v);
    const hs::SolverConfig cfg = config();
    hs::SolveReport rep;
    hs::driver::PhaseClock clock;
    hs::driver::Ctx c{cfg, nullptr, rep, clock};
    const double w = hs::driver::prove_b_weight(c, b, {}, hs::FactorOptions{});
    // What is counted at mu proves a little less than mu.
    if (e == 1e-3) {
      EXPECT_TRUE(w > 0.99 * hs::driver::kLeastWeight && w < hs::driver::kLeastWeight) << w;
    } else if (e == 1e-9) {
      EXPECT_TRUE(w > 0.9e-10 && w < 1e-10) << w;
    } else {
      EXPECT_EQ(w, 0.0) << e;
    }
    // The other side: a negative eigenvalue is proven by a count below zero.
    const auto below = hs::driver::count_shifted_b(b, -1e-11, {}, hs::FactorOptions{});
    EXPECT_EQ(below.below > 0, e == -1e-3) << e;
    EXPECT_LT(below.error, 1e-11);
  }
}

// S - mu exactly singular: a pivot is zero, and the count says nothing.
TYPED_TEST(EvidenceTyped, AZeroPivotIsNoCount) {
  using T = TypeParam;
  const double e = 0x1p-10;
  const auto b = hs::csr_from_coo<T>(2, 2, {0, 0, 1, 1}, {0, 1, 0, 1},
                                     {T(1), T(1.0 - e), T(1.0 - e), T(1)});
  EXPECT_FALSE(hs::driver::count_shifted_b(b, e, {}, hs::FactorOptions{}).valid);
  EXPECT_TRUE(hs::driver::count_shifted_b(b, 0.5 * e, {}, hs::FactorOptions{}).valid);
}

// N(s - error) <= nu <= N(s + error) for the counts of real factorizations beside eigenvalues of
// graded and ill-conditioned pencils; and two counts bracket the right one where they agree.
TYPED_TEST(EvidenceTyped, TheErrorOfACountCoversIt) {
  using T = TypeParam;
  int counts = 0, bracketed = 0;
  for (unsigned seed = 1; seed <= 30; ++seed) {
    Random r(seed);
    std::vector<double> lam;
    const int n = 40 + r.below(60);
    for (int i = 0; i < n; ++i) lam.push_back(0.5 + r.below(400) * 0x1p-4);
    for (int i = 0; i < r.below(4); ++i) lam[at(r.below(n))] = std::ldexp(1.0 + r.below(8), 36);
    const Exact<T> p(lam, 2 + r.below(8), r.below(10), r);
    const double theta = 0.999 * p.least();
    const hs::driver::CountErrors errors(p.a, &p.b, theta);
    const hs::ShiftedPencil<T> pencil(p.a, &p.b);
    const auto fac = hs::make_mumps_factorization<T>(hs::FactorOptions{});
    fac->analyze(pencil, 1.0, -10.0);
    fac->set_null_pivot_detection(false);
    for (int i = 0; i < 6; ++i) {
      const double s = lam[at(r.below(n))] * (1.0 + std::ldexp(r.real() - 0.5, -8 * r.below(6)));
      if (!(s < 1e6) || !fac->factorize(1.0, -s)) continue;
      const index_t nu = fac->inertia().neg;
      const double e = errors(s);
      EXPECT_LE(p.below(s - e), nu) << "seed " << seed << ", s = " << s << ", error " << e;
      EXPECT_GE(p.below(s + e), nu) << "seed " << seed << ", s = " << s << ", error " << e;
      ++counts;
      const auto two = hs::driver::bracketed_count(p.a, &p.b, s, {}, hs::FactorOptions{});
      if (!two) continue;
      ++bracketed;
      EXPECT_EQ(two->error, 0.0);
      EXPECT_EQ(p.below(s), two->nu) << "seed " << seed << ", s = " << s;
    }
  }
  EXPECT_GT(counts, 100);
  EXPECT_GT(bracketed, counts / 6);  // two of the six distances above are within reach
}

TEST(Evidence, TheUnitOfZeroFollowsMostRows) {
  std::vector<index_t> row, col;
  std::vector<double> v;
  for (index_t i = 0; i < 9; ++i)
    row.push_back(i), col.push_back(i), v.push_back(i < 2 ? -1e14 : 50.0);
  const auto a = hs::csr_from_coo<double>(9, 9, row, col, v);
  EXPECT_DOUBLE_EQ(hs::driver::zero_unit<double>(a, nullptr), 5e-11);
  // A diagonal of zeros has a size as well: +-3 in pairs.
  const auto pairs = hs::csr_from_coo<double>(4, 4, {0, 1, 2, 3}, {1, 0, 3, 2}, {3, 3, 3, 3});
  EXPECT_DOUBLE_EQ(hs::driver::zero_unit<double>(pairs, nullptr), 3e-12);
  // Most rows are empty: far less, of the smallest of the others.
  const auto empty = hs::csr_from_coo<double>(9, 9, {0, 1, 2}, {0, 1, 2}, {1e8, 0.5, 7.0});
  EXPECT_DOUBLE_EQ(hs::driver::zero_unit<double>(empty, nullptr), 5e-31);
}

// ------------------------------------------------------------------ solves

// The errors that a solve reports cover the true ones, and the verdict agrees with the result.
TYPED_TEST(EvidenceTyped, ASolveReportsProvenErrors) {
  using T = TypeParam;
  Random r(12);
  std::vector<double> lam;
  for (int i = 0; i < 160; ++i) lam.push_back(1.0 + 0.25 * i);
  const Exact<T> p(lam, 3, 2, r);
  for (const TargetMode mode : {TargetMode::Nearest, TargetMode::Smallest, TargetMode::Largest,
                                TargetMode::Interval}) {
    hs::SolverConfig cfg = config();
    cfg.target.mode = mode;
    cfg.target.sigma = 11.3;
    cfg.target.k = 6;
    cfg.target.lower = 7.9;
    cfg.target.upper = 9.4;
    const auto s = hs::solve(p.a, &p.b, cfg);
    ASSERT_TRUE(s.report.success);
    EXPECT_TRUE(s.report.verdict.performed && s.report.verdict.success)
        << s.report.verdict.statement;
    EXPECT_EQ(s.report.verdict.status, "proven");
    EXPECT_GT(s.report.verdict.b_bound, 0.0);
    EXPECT_LE(s.report.verdict.b_bound, p.least() * (1.0 + 1e-10));
    ASSERT_EQ(s.report.pairs.size(), 6u);
    for (std::size_t j = 0; j < 6; ++j) {
      const double l = s.eigenvalues[j], exact = std::round(4.0 * l) / 4.0;
      EXPECT_LE(std::abs(l - exact), s.report.pairs[j].value_error);
      EXPECT_LE(s.report.pairs[j].value_error, 1e-9);
    }
    const auto j = nlohmann::json::parse(s.report.to_json());
    EXPECT_EQ(j["verdict"]["status"], "proven");
    EXPECT_TRUE(j["verdict"]["zero_band"].is_null());
    EXPECT_TRUE(j["pairs"][0]["value_error"].is_number());
  }
}

TEST(Evidence, TheVerdictStatesTheZeroBand) {
  Random r(3);
  std::vector<double> lam(60, 0.0);
  for (int i = 0; i < 40; ++i) lam.push_back(1.0 + 0.5 * i);
  const Exact<double> p(lam, 3, 0, r);
  hs::SolverConfig cfg = config();
  cfg.target.mode = TargetMode::Smallest;
  cfg.target.k = 5;
  cfg.zero_filter_tol = 1e-8;
  const auto s = hs::solve(p.a, &p.b, cfg);
  ASSERT_TRUE(s.report.success);
  EXPECT_TRUE(s.report.verdict.success) << s.report.verdict.statement;
  EXPECT_TRUE(s.report.verdict.zero_band);
  EXPECT_EQ(s.report.verdict.zero_count, 60);
  const auto j = nlohmann::json::parse(s.report.to_json());
  EXPECT_EQ(j["verdict"]["zero_band"]["count"], 60);
}

TEST(Evidence, WithoutACertificateNothingIsCounted) {
  const auto a = hs::test::laplacian_1d<double>(200);
  hs::SolverConfig cfg = config();
  cfg.target.k = 4;
  cfg.target.sigma = 1.03;
  cfg.certificate = hs::CertificateMode::Off;
  const auto s = hs::solve(a, nullptr, cfg);
  EXPECT_TRUE(s.report.success);
  EXPECT_TRUE(s.report.verdict.success) << s.report.verdict.statement;
  EXPECT_FALSE(s.report.verdict.passed);
  EXPECT_EQ(s.report.verdict.status, "not_counted");
}

TEST(Evidence, ValueTolIsRead) {
  const auto cfg = hs::parse_config(R"({"value_tol": 1e-4})");
  EXPECT_EQ(cfg.value_tol, 1e-4);
  EXPECT_EQ(hs::parse_config(hs::config_to_json(cfg)).value_tol, 1e-4);
  EXPECT_EQ(hs::SolverConfig{}.value_tol, 1e-6);
  EXPECT_THROW(hs::parse_config(R"({"value_tol": 0})"), hs::Error);
  EXPECT_THROW(hs::parse_config(R"({"value_tol": -1})"), hs::Error);
}

// Values found between the ends of an interval and those of its window are not returned.
TEST(Evidence, AnIntervalReturnsNothingFromOutside) {
  Random r(8);
  std::vector<double> lam;
  for (int i = 0; i < 80; ++i) lam.push_back(1.0 + i);
  const Exact<double> p(lam, 1, 0, r);
  hs::SolverConfig cfg = config();
  cfg.target.mode = TargetMode::Interval;
  cfg.target.lower = 10.0;  // on an eigenvalue: the window's end moves
  cfg.target.upper = 20.5;
  const auto s = hs::solve(p.a, &p.b, cfg);
  ASSERT_TRUE(s.report.success);
  EXPECT_EQ(s.eigenvalues.size(), 11u);
  for (const double l : s.eigenvalues) EXPECT_TRUE(l > 10.0 - 1e-6 && l < 20.5) << l;
  EXPECT_TRUE(s.report.verdict.success) << s.report.verdict.statement;
}

// HS_VERDICT_LOG: a line for every solve.
TEST(Evidence, TheLogHasALineForEverySolve) {
  const hs::test::TempDir dir;
  const std::string file = dir.file("log.jsonl");
  ASSERT_EQ(::setenv("HS_VERDICT_LOG", file.c_str(), 1), 0);
  const auto a = hs::test::laplacian_1d<double>(150);
  hs::SolverConfig cfg = config();
  cfg.target.k = 3;
  cfg.target.sigma = 0.52;
  hs::solve(a, nullptr, cfg);
  cfg.target.sigma = 1.52;
  hs::solve(a, nullptr, cfg);
  ::unsetenv("HS_VERDICT_LOG");
  std::ifstream in(file);
  std::string line;
  int lines = 0;
  while (std::getline(in, line)) {
    const auto j = nlohmann::json::parse(line);
    EXPECT_EQ(j["search_complete"], true);
    EXPECT_EQ(j["verdict"]["success"], true) << line;
    EXPECT_GE(j["counts"].size(), 2u);
    ++lines;
  }
  EXPECT_EQ(lines, 2);
}

}  // namespace
