// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// What follows a refusal (driver/settle, DESIGN §3.6-8e): given the pairs of a search with one
// fault each, on pencils with known eigenvalues and eigenvectors, the right work is done for the
// reason of the refusal, and what cannot be repaired is returned as it was, without success.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <numeric>
#include <string>
#include <vector>

#include "driver/settle.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/solver.hpp"
#include "support/exact_pencil.hpp"

namespace {

using hs::cplx;
using hs::index_t;
using hs::TargetMode;
using hs::driver::CountMaker;
using hs::driver::SettleLimits;
using hs::driver::Settlement;
using hs::test::Exact;
using hs::test::Random;

std::size_t at(index_t i) {
  return static_cast<std::size_t>(i);
}

std::vector<double> levels(int n, double first = 1.0, double step = 0.25) {
  std::vector<double> lam;
  for (int i = 0; i < n; ++i) lam.push_back(first + step * i);
  return lam;
}

/// A search that has found what the test says, and what a solve has beside it.
template <class T>
struct Search {
  const Exact<T>& p;
  hs::SolverConfig cfg;
  hs::SolveReport rep;
  hs::driver::PhaseClock clock;
  std::unique_ptr<hs::driver::Ctx> c;
  hs::ShiftedPencil<T> pencil;
  std::unique_ptr<hs::SparseFactorization<T>> fac;
  hs::Solution<T> sol;

  explicit Search(const Exact<T>& problem) : p(problem), pencil(p.a, &p.b) {
    cfg.threads = 1;
    cfg.memory_budget_gb = 4.0;
    double most = 0.0;
    for (const double l : p.lam) most = std::max(most, std::abs(l));
    rep.scale = most;
    rep.norm2_a = most;
    rep.norm2_b = 1.0;
    c = std::make_unique<hs::driver::Ctx>(hs::driver::Ctx{cfg, nullptr, rep, clock});
    fac = hs::make_mumps_factorization<T>(hs::driver::factor_options_from(cfg, 1000.0));
    fac->analyze(pencil, 1.0, -10.0);
  }
  void nearest(double sigma, index_t k) {
    cfg.target = hs::Target{};
    cfg.target.mode = TargetMode::Nearest;
    cfg.target.sigma = sigma;
    cfg.target.k = k;
    rep.sigma_used = sigma;
  }
  void interval(double lower, double upper) {
    cfg.target = hs::Target{};
    cfg.target.mode = TargetMode::Interval;
    cfg.target.lower = lower;
    cfg.target.upper = upper;
  }
  /// Returned: the eigenvectors with these numbers.
  void finds(const std::vector<index_t>& which) {
    sol.eigenvectors.resize(p.x.rows(), static_cast<index_t>(which.size()));
    for (std::size_t j = 0; j < which.size(); ++j) {
      sol.eigenvalues.push_back(p.lam[at(which[j])]);
      std::copy_n(p.x.col(which[j]), p.x.rows(), sol.eigenvectors.col(static_cast<index_t>(j)));
    }
  }
  /// Column j gets a part of eigenvector `other`.
  void spoil(index_t j, index_t other, double part) {
    for (index_t i = 0; i < p.x.rows(); ++i)
      sol.eigenvectors(i, j) =
          T(std::sqrt(1.0 - part * part)) * sol.eigenvectors(i, j) + T(part) * p.x(i, other);
  }
  /// Found and not returned: the sum of two eigenvectors, or one of them (i == j).
  void leaves(index_t i, index_t j) {
    auto& others = hs::driver::unreturned_vectors<T>(*c);
    if (others.rows() == 0) others.resize(p.x.rows(), 0);
    others.resize_cols(others.cols() + 1);
    const double part = i == j ? 0.5 : std::sqrt(0.5);
    for (index_t q = 0; q < p.x.rows(); ++q)
      others(q, others.cols() - 1) = T(part) * (p.x(q, i) + p.x(q, j));
    c->unreturned_lambda.push_back(0.5 * (p.lam[at(i)] + p.lam[at(j)]));
  }
  /// The search says that all is found in [lower, upper].
  void claims(double lower, double upper, index_t count) {
    c->search.complete = true;
    c->search.windows = {{{lower, upper, count}, false}};
    rep.certificate.performed = true;
    rep.certificate.method = "exact";
    rep.certificate.lower = lower;
    rep.certificate.upper = upper;
    rep.certificate.count_inertia = rep.certificate.count_found = count;
  }
  /// By a randomized check of the pairs in it instead.
  void clears(double radius, index_t inside, double error, bool proven) {
    const double sigma = cfg.target.sigma;
    claims(sigma - radius, sigma + radius, inside);
    rep.certificate.method = "randomized";
    rep.certificate.count_inertia = -1;
    c->evidence.cleared = hs::driver::ClearedRadius{sigma, radius, 1e-9, proven, inside, error};
  }
  void counts(const std::vector<double>& points, index_t wrong_by = 0) {
    for (const double s : points)
      c->evidence.counts.push_back({s, p.below(s) + wrong_by, CountMaker::Main, false, -1.0});
    rep.certificate.performed = true;
  }
  /// The settlement as solve_definite makes it. Returns the work done.
  std::string settle(const SettleLimits& limits = {}) {
    Settlement<T> s(*c, pencil, *fac);
    s.settle(sol, limits);
    s.publish(sol);
    std::string work;
    for (const std::string& step : c->search.steps) work += (work.empty() ? "" : " ") + step;
    return work;
  }
  bool warned(const std::string& text) const {
    return std::any_of(rep.warnings.begin(), rep.warnings.end(),
                       [&](const std::string& w) { return w.find(text) != std::string::npos; });
  }
  void expect_values(const std::vector<double>& want) const {
    std::vector<double> got = sol.eigenvalues;
    std::sort(got.begin(), got.end());
    ASSERT_EQ(got.size(), want.size());
    for (std::size_t i = 0; i < want.size(); ++i)
      EXPECT_NEAR(got[i], want[i], 1e-6 * std::max(1.0, std::abs(want[i]))) << i;
    ASSERT_EQ(rep.pairs.size(), want.size());
    EXPECT_EQ(sol.eigenvectors.cols(), static_cast<index_t>(want.size()));
    for (std::size_t j = 0; j < rep.pairs.size(); ++j) {
      EXPECT_EQ(rep.pairs[j].lambda_re, sol.eigenvalues[j]);
      const auto residual = hs::driver::bound_pairs<T>(p.a, &p.b, 1.0, sol.eigenvalues,
                                                       {&sol.eigenvectors}, 1.0, 1.0);
      EXPECT_LE(residual.abs_residual[j], 1e-6) << "the vector of value " << j;
    }
  }
};

template <class T>
class SettleTyped : public ::testing::Test {};
using Scalars = ::testing::Types<double, cplx>;
TYPED_TEST_SUITE(SettleTyped, Scalars);

TYPED_TEST(SettleTyped, ARightResultNeedsNoWork) {
  Random r(1);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  Search<TypeParam> s(p);
  s.nearest(5.1, 4);
  s.finds({16, 17, 15, 18});
  s.counts({4.6, 5.6});
  EXPECT_EQ(s.settle(), "");
  EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
  EXPECT_TRUE(s.rep.certificate.passed);
  EXPECT_TRUE(s.rep.certificate.rigorous);
  EXPECT_EQ(s.rep.certificate.failure_probability, 0.0);
  EXPECT_NE(s.rep.certificate.statement.find(s.rep.verdict.statement), std::string::npos);
  EXPECT_TRUE(s.rep.warnings.empty());
  s.expect_values({4.75, 5.0, 5.25, 5.5});
}

TYPED_TEST(SettleTyped, WhatTheCountsShowIsFound) {
  Random r(2);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  Search<TypeParam> s(p);
  s.nearest(5.1, 4);
  s.finds({16, 17, 18, 19});  // not 4.75, the third
  s.counts({4.3, 6.1});
  EXPECT_NE(s.settle().find("find"), std::string::npos);
  EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
  s.expect_values({4.75, 5.0, 5.25, 5.5});
}

TYPED_TEST(SettleTyped, CopiesAreFound) {
  Random r(3);
  std::vector<double> lam = levels(60);
  for (int i = 0; i < 6; ++i) lam.push_back(5.0);
  const Exact<TypeParam> p(lam, 3, 4, r);
  Search<TypeParam> s(p);
  s.interval(4.6, 5.6);
  s.finds({15, 16, 17, 18, 60, 61});
  s.counts({4.6, 5.6});
  EXPECT_NE(s.settle().find("find"), std::string::npos);
  EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
  s.expect_values({4.75, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.25, 5.5});
}

TYPED_TEST(SettleTyped, CountsAreMadeWhereTheVerdictAsksForThem) {
  Random r(4);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  Search<TypeParam> s(p);
  s.nearest(5.1, 4);
  s.finds({16, 17, 15, 18});
  s.counts({5.6});
  EXPECT_EQ(s.settle(), "count");
  EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
  EXPECT_GT(s.c->evidence.counts.size(), 1u);
  s.expect_values({4.75, 5.0, 5.25, 5.5});
}

// A part of an eigenvector with a huge eigenvalue: the backward error is small, the value wrong by
// 4e-5 of itself.
TYPED_TEST(SettleTyped, ValuesThatAreNotGoodEnoughGetAnInverseStep) {
  Random r(5);
  std::vector<double> lam = levels(60);
  lam.push_back(0x1p40);
  const Exact<TypeParam> p(lam, 1, 0, r);
  Search<TypeParam> s(p);
  s.nearest(5.1, 4);
  s.finds({16, 17, 15, 18});
  s.spoil(1, 60, 1.5e-8);
  s.sol.eigenvalues[1] += 0x1p40 * 2.25e-16;
  s.counts({4.6, 5.6});
  EXPECT_NE(s.settle().find("polish"), std::string::npos);
  EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
  s.expect_values({4.75, 5.0, 5.25, 5.5});
  for (const auto& pair : s.rep.pairs) EXPECT_LE(pair.value_error, 1e-6 * std::abs(pair.lambda_re));
}

// Its error is 100 and a zero unit 500: it may as well be zero. Not if an earlier search of the
// solve has proven more about it.
TYPED_TEST(SettleTyped, AValueThatWasToldFromZeroIsNoZero) {
  Random r(6);
  std::vector<double> lam = levels(60, 1.0, 0x1p44);
  lam[0] = 0x1p-2;
  const Exact<TypeParam> p(lam, 1, 0, r);
  for (const bool told : {false, true}) {
    Search<TypeParam> s(p);
    s.interval(-1.0, 1.0);
    s.finds({0});
    s.spoil(0, 40, 1.4e-11);  // a residual of 1e4, 1e6 away from the rest
    s.counts({-1e6, 1e6});
    if (told) s.c->evidence.told = {{0x1p-2, 1e-4}};
    SettleLimits none;
    none.polish = none.count = none.find = 0;
    EXPECT_EQ(s.settle(none), "");
    EXPECT_EQ(s.rep.success, !told) << s.rep.verdict.statement;
    EXPECT_EQ(s.rep.verdict.zero_values, told ? 0 : 1);
    EXPECT_EQ(s.warned("ACC"), told);
  }
}

TYPED_TEST(SettleTyped, VectorsAreMadeOrthonormal) {
  Random r(6);
  std::vector<double> lam = levels(60);
  lam.push_back(5.0);
  const Exact<TypeParam> p(lam, 3, 4, r);
  Search<TypeParam> s(p);
  s.nearest(5.1, 5);
  s.finds({16, 60, 17, 15, 18});
  s.spoil(1, 16, 0.6);  // both belong to 5.0
  s.counts({4.6, 5.6});
  EXPECT_EQ(s.settle(), "orthonormalize");
  EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
  s.expect_values({4.75, 5.0, 5.0, 5.25, 5.5});
}

// Fewer eigenvalues counted than pairs found: one of the two is wrong, and no count is dropped to
// make the others agree.
TYPED_TEST(SettleTyped, CountsThatContradictThePairsStay) {
  Random r(7);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  Search<TypeParam> s(p);
  s.nearest(5.1, 4);
  s.finds({16, 17, 15, 18});
  s.counts({4.6});
  s.counts({5.6}, -1);
  s.settle();
  EXPECT_FALSE(s.rep.success);
  EXPECT_FALSE(s.rep.certificate.passed);
  EXPECT_FALSE(s.rep.certificate.rigorous);
  EXPECT_EQ(s.rep.certificate.failure_probability, 1.0);
  EXPECT_TRUE(s.warned("no success: ")) << s.rep.verdict.statement;
  s.expect_values({4.75, 5.0, 5.25, 5.5});
}

// No limits left: the pairs come back as they were.
TYPED_TEST(SettleTyped, WithoutWorkTheFaultIsReported) {
  Random r(8);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  Search<TypeParam> s(p);
  s.nearest(5.1, 4);
  s.finds({16, 17, 18, 19});
  s.counts({4.3, 6.1});
  SettleLimits none;
  none.orthonormalize = none.polish = none.find = none.count = 0;
  EXPECT_EQ(s.settle(none), "");
  EXPECT_FALSE(s.rep.success);
  EXPECT_TRUE(s.warned("no success: "));
  s.expect_values({5.0, 5.25, 5.5, 5.75});
}

// All searches of a solve together make so many factorizations after refusals, and no more.
TYPED_TEST(SettleTyped, TheWorkOfASolveIsLimited) {
  Random r(12);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  Search<TypeParam> s(p);
  s.nearest(5.1, 4);
  s.finds({16, 17, 18, 19});
  s.counts({4.3, 6.1});
  s.c->retry_work = hs::driver::kRetryWork;
  EXPECT_EQ(s.settle(), "");
  EXPECT_FALSE(s.rep.success);
  EXPECT_EQ(s.c->retry_work, hs::driver::kRetryWork);
  s.expect_values({5.0, 5.25, 5.5, 5.75});
}

TYPED_TEST(SettleTyped, OnlyWhatLiesInAnIntervalIsReturned) {
  Random r(9);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  Search<TypeParam> s(p);
  s.interval(4.75, 5.3);  // an end on an eigenvalue
  s.finds({14, 15, 16, 17, 18});
  s.counts({4.4, 5.6});
  EXPECT_EQ(s.settle(), "");
  EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
  EXPECT_TRUE(s.warned("2 eigenvalue(s) found between the ends of the interval"));
  s.expect_values({4.75, 5.0, 5.25});
}

// The final values decide which k are returned: here the search has taken them for others.
TYPED_TEST(SettleTyped, TheNearestAreChosenByTheirFinalValues) {
  Random r(10);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  Search<TypeParam> s(p);
  s.nearest(5.1, 3);
  s.finds({16, 17, 18});
  s.c->unreturned_lambda = {5.61};  // the vector of 4.75 with a wrong value
  auto& others = hs::driver::unreturned_vectors<TypeParam>(*s.c);
  others.resize(p.x.rows(), 1);
  std::copy_n(p.x.col(15), p.x.rows(), others.col(0));
  s.counts({4.6, 5.6});
  EXPECT_EQ(s.settle(), "");
  EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
  s.expect_values({4.75, 5.0, 5.25});
}

// Pairs that were found and not returned are evidence only as eigenpairs of their own: a second
// copy of a returned one, and a vector that is none, are left out.
TYPED_TEST(SettleTyped, OnlyGoodPairsStandBesideTheReturnedOnes) {
  Random r(13);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  for (const bool copy : {true, false}) {
    Search<TypeParam> s(p);
    s.nearest(5.1, 4);
    s.finds({16, 17, 15, 18});
    copy ? s.leaves(17, 17) : s.leaves(0, 33);  // the quotient 5.125
    s.counts({4.6, 5.6});
    EXPECT_EQ(s.settle(), "");
    EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
    EXPECT_EQ(s.rep.verdict.pairs, 4);
    s.expect_values({4.75, 5.0, 5.25, 5.5});
  }
}

// A radius that a randomized check has cleared. Its statement is no proof without a proven bound of
// B; counts, where there are enough, are asked first; and where the error of its factorization
// leaves too little of it, or a pair is missing that it was made with, counts are made.
TYPED_TEST(SettleTyped, AClearedRadiusIsWeakerThanCounts) {
  Random r(14);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  const auto search = [&](index_t inside, double error, bool counted) {
    auto s = std::make_unique<Search<TypeParam>>(p);
    s->nearest(5.1, 4);
    s->finds({16, 17, 15, 18});
    s->clears(0.5, inside, error, /*proven=*/false);
    if (counted) s->counts({4.59, 5.61});
    return s;
  };
  auto s = search(4, 1e-9, false);
  EXPECT_EQ(s->settle(), "");
  EXPECT_TRUE(s->rep.success) << s->rep.verdict.statement;
  EXPECT_TRUE(s->rep.certificate.passed);
  EXPECT_FALSE(s->rep.certificate.rigorous);
  EXPECT_EQ(s->rep.certificate.failure_probability, 1e-9);
  EXPECT_EQ(s->rep.certificate.method, "randomized");
  EXPECT_EQ(s->rep.certificate.count_inertia, -1);
  EXPECT_EQ(s->rep.certificate.count_found, 4);
  s = search(4, 1e-9, true);
  EXPECT_EQ(s->settle(), "");
  EXPECT_TRUE(s->rep.success && s->rep.certificate.rigorous) << s->rep.verdict.statement;
  EXPECT_EQ(s->rep.certificate.failure_probability, 0.0);
  EXPECT_EQ(s->rep.certificate.method, "exact");
  EXPECT_EQ(s->rep.certificate.count_inertia, 4);
  for (const bool lost : {false, true}) {
    s = lost ? search(5, 1e-9, false) : search(4, 0.2, false);
    EXPECT_EQ(s->settle(), lost ? "find" : "count");
    EXPECT_TRUE(s->rep.success && s->rep.certificate.rigorous) << s->rep.verdict.statement;
    EXPECT_EQ(s->rep.certificate.failure_probability, 0.0);
    EXPECT_EQ(s->rep.certificate.method, "exact");
    EXPECT_EQ(s->rep.certificate.count_inertia, s->rep.certificate.count_found);
    s->expect_values({4.75, 5.0, 5.25, 5.5});
  }
}

// The certificate states the window of the search only where the counts cover it, and only with as
// many pairs as the search has counted.
TYPED_TEST(SettleTyped, TheCertificateStatesWhatIsKnown) {
  Random r(15);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  for (const auto& [lower, count] : {std::pair(4.6, 4), std::pair(3.9, 4), std::pair(4.6, 5)}) {
    const bool covered = lower == 4.6 && count == 4;  // three more lie above 3.9
    Search<TypeParam> s(p);
    s.nearest(5.1, 4);
    s.finds({16, 17, 15, 18});
    s.claims(lower, 5.6, count);
    s.counts({4.6, 5.6});
    EXPECT_EQ(s.settle(), "");
    EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
    const auto& cert = s.rep.certificate;
    EXPECT_TRUE(cert.passed);
    EXPECT_NEAR(cert.lower, 4.6, covered ? 0.0 : 1e-6);
    EXPECT_NEAR(cert.upper, 5.6, covered ? 0.0 : 1e-6);
    EXPECT_EQ(cert.count_found, 4);
    EXPECT_EQ(cert.count_inertia, 4);
  }
  // The search has given up before a check of its own; the counts are enough.
  Search<TypeParam> s(p);
  s.nearest(5.1, 4);
  s.finds({16, 17, 15, 18});
  s.counts({4.6, 5.6});
  s.rep.certificate.performed = false;
  EXPECT_EQ(s.settle(), "");
  EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
  EXPECT_TRUE(s.rep.certificate.passed && s.rep.certificate.performed);
  EXPECT_EQ(s.rep.certificate.method, "exact");
}

// The error of a count in single precision is not that of one in double: one that is not known
// stays unknown.
TYPED_TEST(SettleTyped, SingleCountsHaveTheirOwnError) {
  Random r(16);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  Search<TypeParam> s(p);
  s.nearest(5.1, 4);
  s.finds({16, 17, 15, 18});
  s.counts({4.6, 5.6});
  s.c->evidence.counts[0].maker = CountMaker::Single;
  EXPECT_EQ(s.settle(), "count");
  EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
}

// Two searches one after the other, as after a refusal: the second finds nothing, and the pairs
// that the first has not returned are not its own.
TYPED_TEST(SettleTyped, ASecondSearchStartsWithoutThePairsOfTheFirst) {
  Random r(17);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  Search<TypeParam> s(p);
  s.nearest(5.1, 4);
  s.finds({16, 17, 15, 18});
  s.leaves(19, 19);
  s.leaves(14, 14);
  Settlement<TypeParam> first(*s.c, s.pencil, *s.fac);
  SettleLimits none;
  none.orthonormalize = none.polish = none.find = none.count = 0;
  first.settle(s.sol, none);
  EXPECT_EQ(hs::driver::unreturned_vectors<TypeParam>(*s.c).cols(), 0);
  hs::Solution<TypeParam> nothing;
  nothing.eigenvectors.resize(p.x.rows(), 0);
  Settlement<TypeParam> second(*s.c, s.pencil, *s.fac);
  EXPECT_FALSE(second.settle(nothing, none));
  // A search of an empty window forgets what an earlier one has left.
  s.interval(5.05, 5.2);
  s.leaves(19, 19);
  const auto empty = hs::driver::solve_definite<TypeParam>(
      *s.c, s.pencil, *s.fac, s.rep.norm2_a, s.rep.norm2_b, s.rep.scale, 0.0,
      hs::driver::SpectrumEstimate{});
  EXPECT_TRUE(empty.eigenvalues.empty());
  EXPECT_TRUE(s.c->unreturned_lambda.empty());
  EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
  EXPECT_EQ(hs::driver::unreturned_vectors<TypeParam>(*s.c).cols(), 0);
}

TYPED_TEST(SettleTyped, NoPairsAtAll) {
  Random r(11);
  const Exact<TypeParam> p(levels(60), 3, 4, r);
  for (const bool empty : {true, false}) {
    Search<TypeParam> s(p);
    s.interval(5.05, empty ? 5.2 : 5.3);
    s.finds({});
    s.counts({s.cfg.target.lower, s.cfg.target.upper});
    s.settle();
    EXPECT_TRUE(s.rep.success) << s.rep.verdict.statement;
    s.expect_values(empty ? std::vector<double>{} : std::vector<double>{5.25});
  }
}

}  // namespace
