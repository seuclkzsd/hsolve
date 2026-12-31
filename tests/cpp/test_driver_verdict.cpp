// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// The verdict on a result (driver/verdict, DESIGN §3.6-8e) against pencils whose eigenvalues and
// eigenvectors are known exactly. A result is made from them and handed to judge() with the counts
// as a factorization would give them; then something is made wrong. Each fault belongs to one rule:
// without that rule the test fails.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include "driver/evidence.hpp"
#include "driver/verdict.hpp"
#include "hsolve/sparse.hpp"

namespace {

using hs::cplx;
using hs::index_t;
using hs::TargetMode;
using hs::driver::CountMaker;
using hs::driver::Reason;
using hs::driver::Verdict;
using hs::driver::VerdictInput;
using hs::driver::VerdictStatus;

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

std::size_t at(index_t i) { return static_cast<std::size_t>(i); }

/// Numbers that depend on the seed only, not on the standard library.
class Random {
 public:
  explicit Random(unsigned seed) : gen_(seed) {}
  int below(int m) { return static_cast<int>(gen_() % static_cast<unsigned>(m)); }
  double real() { return static_cast<double>(gen_() >> 11) * 0x1p-53; }

 private:
  std::mt19937_64 gen_;
};

/// A = W^H diag(lam) W and B = W^H W with W = I + integers below the diagonal in chains of `chain`
/// rows: no entry is rounded. The columns of W^-1 are the eigenvectors, integers as well. theta:
/// a lower bound of the least eigenvalue of diag(B)^-1/2 B diag(B)^-1/2 = 1 / ||W^-1 D^1/2||^2.
template <class T>
struct Exact {
  hs::CsrMatrix<T> a, b;
  std::vector<double> lam;  ///< ascending
  hs::DenseMatrix<T> x;     ///< X^H B X = I, in the order of lam
  double theta = 1.0;

  Exact(std::vector<double> values, int chain, Random& r) : lam(std::move(values)) {
    std::sort(lam.begin(), lam.end());
    const auto n = static_cast<index_t>(lam.size());
    // Row q of W belongs to eigenvalue of[q]: neighbours in a chain are not neighbours on the line.
    std::vector<index_t> of(lam.size());
    std::iota(of.begin(), of.end(), index_t{0});
    for (index_t i = n - 1; i > 0; --i)
      std::swap(of[at(i)], of[at(r.below(static_cast<int>(i) + 1))]);
    std::vector<T> w(lam.size() + 1, T(0));  // w[i] = W(i, i - 1)
    for (index_t i = 1; i < n; ++i) {
      if (i % chain == 0) continue;
      const double re = r.below(2) == 0 ? 1.0 : -1.0;
      if constexpr (hs::is_complex_v<T>)
        w[at(i)] = T(re, r.below(3) - 1);
      else
        w[at(i)] = re;
    }
    std::vector<index_t> row, col;
    std::vector<T> va, vb;
    const auto put = [&](index_t i, index_t j, T u, T v) {
      row.push_back(i), col.push_back(j), va.push_back(u), vb.push_back(v);
    };
    std::vector<double> diag(lam.size());
    for (index_t i = 0; i < n; ++i) {
      const double l = lam[at(of[at(i)])], next = i + 1 < n ? std::norm(w[at(i + 1)]) : 0.0;
      diag[at(i)] = 1.0 + next;
      put(i, i, T(l + (next > 0.0 ? next * lam[at(of[at(i + 1)])] : 0.0)), T(1.0 + next));
      if (w[at(i)] == T(0)) continue;
      put(i, i - 1, w[at(i)] * l, w[at(i)]);
      put(i - 1, i, hs::conj_if(w[at(i)]) * l, hs::conj_if(w[at(i)]));
    }
    x.resize(n, n);
    double frobenius = 0.0;  // of diag(B)^1/2 W^-1, over one chain at a time
    double worst = 0.0;
    for (index_t j = 0; j < n; ++j) {
      if (j % chain == 0) worst = std::max(worst, frobenius), frobenius = 0.0;
      T value(1);
      x(j, of[at(j)]) = value;
      frobenius += diag[at(j)];
      for (index_t i = j + 1; i < n && w[at(i)] != T(0); ++i) {
        value *= -w[at(i)];
        x(i, of[at(j)]) = value;
        frobenius += std::norm(value) * diag[at(i)];
      }
    }
    theta = 1.0 / std::max(worst, frobenius);
    a = hs::csr_from_coo<T>(n, n, row, col, va);
    b = hs::csr_from_coo<T>(n, n, row, col, vb);
  }

  index_t below(double s) const {
    return std::lower_bound(lam.begin(), lam.end(), s) - lam.begin();
  }
};

/// A result as a solve leaves it: columns of X, the first `returned` of them asked for.
template <class T>
struct Result {
  const Exact<T>& p;
  hs::Target target;
  std::vector<double> lambda;
  hs::DenseMatrix<T> x;
  index_t returned = 0;
  std::vector<double> points;    ///< where eigenvalues are counted
  std::vector<index_t> wrong;    ///< added to these counts
  double zero_half_width = -1.0;
  std::optional<hs::driver::ZeroBand> band;
  double theta;
  bool proven = true;
  double tol = 1e-10;

  Result(const Exact<T>& pencil, hs::Target t, const std::vector<index_t>& found, index_t k)
      : p(pencil), target(t), returned(k), theta(pencil.theta) {
    x.resize(p.x.rows(), static_cast<index_t>(found.size()));
    for (std::size_t j = 0; j < found.size(); ++j) {
      lambda.push_back(p.lam[at(found[j])]);
      std::copy_n(p.x.col(found[j]), p.x.rows(), x.col(static_cast<index_t>(j)));
    }
  }

  VerdictInput input() const {
    VerdictInput in;
    in.target = target;
    in.order = p.a.nrows;
    in.tol = tol;
    in.zero_half_width = zero_half_width;
    in.band = band;
    in.zero_unit = hs::driver::zero_unit(p.a, &p.b);
    in.weight_proven = proven;
    in.lambda = lambda;
    in.returned = returned;
    const double a_norm = std::max(std::abs(p.lam.front()), std::abs(p.lam.back()));
    const auto bounds = hs::driver::bound_pairs<T>(p.a, &p.b, theta, lambda, {&x}, a_norm, 1.0);
    in.backward_error = bounds.backward_error;
    in.residual = bounds.residual;
    in.defect = bounds.defect;
    in.gram = bounds.gram;
    in.overlap = bounds.overlap;
    const hs::driver::CountErrors errors(p.a, &p.b, theta);
    for (std::size_t i = 0; i < points.size(); ++i)
      in.counts.push_back({points[i], p.below(points[i]) + (i < wrong.size() ? wrong[i] : 0),
                           CountMaker::Main, true, errors(points[i])});
    return in;
  }
  Verdict verdict() const { return hs::driver::judge(input()); }
  /// The same with counts of two factorizations that agree.
  Verdict verdict_of_exact_counts() const {
    VerdictInput in = input();
    for (auto& r : in.counts) r.error = 0.0;
    return hs::driver::judge(in);
  }
  /// How far the end of what is known may lie from a point of `points`.
  double reach() const {
    double most = 0.0;
    for (const auto& r : input().counts) most = std::max(most, r.error);
    return most * (1.0 + 1e-6) + 1e-14;
  }
};

hs::Target nearest(double sigma, index_t k) {
  hs::Target t;
  t.mode = TargetMode::Nearest;
  t.sigma = sigma;
  t.k = k;
  return t;
}
hs::Target one_end(TargetMode mode, index_t k) {
  hs::Target t;
  t.mode = mode;
  t.k = k;
  return t;
}
hs::Target interval(double lower, double upper) {
  hs::Target t;
  t.mode = TargetMode::Interval;
  t.lower = lower;
  t.upper = upper;
  return t;
}

std::string text(const Verdict& v) {
  return std::string(verdict_status_name(v.status)) + " | " + v.statement;
}

template <class T>
class VerdictTyped : public ::testing::Test {
 protected:
  // 1, 2, ..., 40 and what a test changes.
  static Exact<T> pencil(int chain = 3) {
    std::vector<double> lam;
    for (int i = 1; i <= 40; ++i) lam.push_back(i);
    Random r(7);
    return Exact<T>(lam, chain, r);
  }
  // sigma = 10.2, k = 4: 10, 11, 9, 12; counted at 8.3 and 12.5.
  static Result<T> four(const Exact<T>& p) {
    Result<T> r(p, nearest(10.2, 4), {9, 10, 8, 11}, 4);
    r.points = {8.3, 12.5};
    return r;
  }
};
using Scalars = ::testing::Types<double, cplx>;
TYPED_TEST_SUITE(VerdictTyped, Scalars);

TYPED_TEST(VerdictTyped, ACompleteResultIsProven) {
  const auto p = this->pencil();
  const auto r = this->four(p);
  const Verdict v = r.verdict();
  EXPECT_TRUE(v.success && v.passed && v.rigorous) << text(v);
  EXPECT_EQ(v.status, VerdictStatus::Proven);
  EXPECT_EQ(v.pairs, 4);
  EXPECT_LT(r.reach(), 1e-7);
  EXPECT_NEAR(v.lower, 8.3, r.reach());
  EXPECT_NEAR(v.upper, 12.5, r.reach());
  const auto counts = r.input().counts;
  EXPECT_EQ(v.count_error, std::max(counts[0].error, counts[1].error));
  EXPECT_NEAR(v.far, 1.8, 1e-9);
  EXPECT_LT(v.doubt, 0.0);
  ASSERT_EQ(v.value_error.size(), 4u);
  for (const double e : v.value_error) EXPECT_LT(e, 1e-10);
}

// Fault 1. V5: fewer pairs than counted.
TYPED_TEST(VerdictTyped, AMissingPairIsSeen) {
  const auto p = this->pencil();
  Result<TypeParam> r(p, nearest(10.2, 4), {9, 10, 8, 12}, 4);  // 13 instead of 12
  r.points = {8.3, 13.5};
  const Verdict v = r.verdict();
  EXPECT_FALSE(v.success || v.passed) << text(v);
  EXPECT_TRUE(v.has(Reason::Cluster)) << text(v);
  EXPECT_EQ(v.missing, 1);
  EXPECT_EQ(v.missing_lower, 8.3);
  EXPECT_EQ(v.missing_upper, 13.5);
}

// The same with two copies of an eigenvalue, of which one was found.
TYPED_TEST(VerdictTyped, AMissingCopyIsSeen) {
  Random rand(3);
  const Exact<TypeParam> p({1, 2, 3, 3, 4, 5, 6}, 2, rand);
  Result<TypeParam> r(p, nearest(3.1, 3), {2, 4, 1}, 3);
  r.points = {1.5, 4.5};
  const Verdict v = r.verdict();
  EXPECT_FALSE(v.success || v.passed) << text(v);
  EXPECT_TRUE(v.has(Reason::Cluster)) << text(v);
}

// Fault 2. V2: a pair twice makes the numbers agree.
TYPED_TEST(VerdictTyped, ADoubledPairIsSeen) {
  const auto p = this->pencil();
  Result<TypeParam> r(p, nearest(10.2, 4), {9, 10, 8, 8}, 4);  // 12 is missing
  r.points = {8.3, 12.5};
  const Verdict v = r.verdict();
  EXPECT_FALSE(v.success || v.passed) << text(v);
  EXPECT_TRUE(v.has(Reason::Dependent)) << text(v);
  EXPECT_TRUE(std::isnan(v.value_error[0]));
}

// Fault 3. The residual of a value that was moved reaches back to where it was: V3 and V9.
TYPED_TEST(VerdictTyped, AMovedValueIsSeen) {
  const auto p = this->pencil();
  auto r = this->four(p);
  r.lambda[3] = 12.001;
  EXPECT_TRUE(r.verdict().has(Reason::Residual)) << text(r.verdict());
  r.tol = 1e-3;  // the residual itself is small enough now
  const Verdict v = r.verdict();
  EXPECT_FALSE(v.success) << text(v);
  EXPECT_EQ(v.reasons, std::vector<Reason>{Reason::Accuracy}) << text(v);
  EXPECT_GE(v.value_error[3], 1e-3 * (1.0 - 1e-12));
  EXPECT_LT(v.value_error[3], 1.1e-3);
  // Rounding excuses little where the tolerance itself is below it.
  VerdictInput in = this->four(p).input();
  in.backward_error[1] = in.tol + 1e-16;
  EXPECT_TRUE(hs::driver::judge(in).success);
  in.backward_error[1] = 1e-17;
  in.tol = 1e-20;
  EXPECT_TRUE(hs::driver::judge(in).has(Reason::Residual));
}

// A value of a neighbour: two values, one eigenvalue each, on the same side of a count.
TYPED_TEST(VerdictTyped, AValueMovedBeyondAnEndIsNotCountedThere) {
  const auto p = this->pencil();
  auto r = this->four(p);
  r.points = {8.3, 12.0005};
  r.lambda[3] = 12.001;
  r.tol = 1e-3;
  const Verdict v = r.verdict();
  EXPECT_FALSE(v.passed) << text(v);
  EXPECT_TRUE(v.has(Reason::Place)) << text(v);
}

// Fault 4. V5: a count that is wrong by one, either way.
TYPED_TEST(VerdictTyped, AWrongCountIsSeen) {
  const auto p = this->pencil();
  auto r = this->four(p);
  r.wrong = {0, 1};
  EXPECT_TRUE(r.verdict().has(Reason::Cluster)) << text(r.verdict());
  EXPECT_FALSE(r.verdict().passed);
  r.wrong = {0, -1};
  EXPECT_TRUE(r.verdict().has(Reason::Excess)) << text(r.verdict());
  EXPECT_FALSE(r.verdict().passed);
  // One right count more, between the pairs, does not hide it.
  r.points = {8.3, 12.5, 10.5};
  r.wrong = {0, -1, 0};
  EXPECT_FALSE(r.verdict().passed) << text(r.verdict());
}

// V4: a count whose error covers an eigenvalue proves nothing about that.
TYPED_TEST(VerdictTyped, TheErrorOfACountCounts) {
  const auto p = this->pencil();
  Result<TypeParam> r(p, nearest(10.2, 5), {9, 10, 8, 7, 12}, 5);  // 13 instead of 12
  r.points = {7.3, 13.5};
  VerdictInput in = r.input();
  in.counts[1].nu -= 1;  // that of 12.4, within its error of 2: it agrees with the pairs
  in.counts[1].error = 2.0;
  const Verdict v = hs::driver::judge(in);
  EXPECT_FALSE(v.success) << text(v);
  // One whose error is not known (-1) is no count at all.
  r.points = {7.3, 14.9};
  in = r.input();
  in.counts[1].nu -= 2;
  EXPECT_TRUE(hs::driver::judge(in).success) << text(hs::driver::judge(in));
  in.counts[1].error = -1.0;
  EXPECT_FALSE(hs::driver::judge(in).success) << text(hs::driver::judge(in));
}

// Fault 5. V8: what is known has to reach as far as the pairs, on both sides.
TYPED_TEST(VerdictTyped, AWindowThatDoesNotReachIsSeen) {
  const auto p = this->pencil();
  Result<TypeParam> r(p, nearest(10.2, 4), {9, 10, 11, 12}, 4);  // 10 11 12 13: 9 is nearer
  r.points = {9.5, 13.5};
  const Verdict v = r.verdict();
  EXPECT_TRUE(v.passed) << text(v);  // everything in [9.5, 13.5] is found
  EXPECT_FALSE(v.success) << text(v);
  EXPECT_EQ(v.status, VerdictStatus::Narrower);
  EXPECT_EQ(v.reasons, std::vector<Reason>{Reason::Short}) << text(v);
  EXPECT_NEAR(v.doubt, 2.8 - 0.7, r.reach() + 1e-9);
  // It asks for the counts that decide.
  ASSERT_GE(v.ask.size(), 2u);
  EXPECT_NEAR(v.ask[0], 10.2 - 2.8, 1e-5);
  EXPECT_LT(v.ask[0], 10.2 - 2.8);

  Result<TypeParam> s(p, one_end(TargetMode::Smallest, 2), {1, 2}, 2);  // 2, 3 without 1
  s.points = {1.5, 3.5};
  EXPECT_FALSE(s.verdict().success) << text(s.verdict());
  Result<TypeParam> l(p, one_end(TargetMode::Largest, 2), {38, 37}, 2);  // 39, 38 without 40
  l.points = {37.5, 39.5};
  EXPECT_FALSE(l.verdict().success) << text(l.verdict());
}

// V8: one that was found lies nearer than one that is returned.
TYPED_TEST(VerdictTyped, AWrongChoiceIsSeen) {
  const auto p = this->pencil();
  Result<TypeParam> r(p, nearest(10.2, 3), {9, 10, 11, 8}, 3);  // 9 is nearer than 12
  r.points = {8.3, 12.5};
  const Verdict v = r.verdict();
  EXPECT_FALSE(v.success) << text(v);
  EXPECT_EQ(v.reasons, std::vector<Reason>{Reason::Tie}) << text(v);
}

// Fault 6. V2: vectors that are not orthogonal.
TYPED_TEST(VerdictTyped, VectorsThatAreNotOrthonormalAreSeen) {
  const auto p = this->pencil();
  auto r = this->four(p);
  r.tol = 1e-5;
  for (index_t i = 0; i < r.x.rows(); ++i) r.x(i, 1) += TypeParam(3e-7) * r.x(i, 0);
  Verdict v = r.verdict();
  EXPECT_FALSE(v.success || v.passed) << text(v);
  EXPECT_TRUE(v.has(Reason::Orthonormality)) << text(v);
  for (index_t i = 0; i < r.x.rows(); ++i) r.x(i, 1) = TypeParam(1.4) * r.x(i, 1);
  v = r.verdict();
  EXPECT_TRUE(v.has(Reason::Dependent)) << text(v);
}

// Fault 7. V7: a zero band that leaves out more than was asked for.
TYPED_TEST(VerdictTyped, AZeroBandThatIsTooWideIsSeen) {
  Random rand(5);
  const Exact<TypeParam> p({0, 0, 0, 0.25, 1, 2, 3, 4, 5}, 3, rand);
  Result<TypeParam> r(p, one_end(TargetMode::Smallest, 2), {4, 5}, 2);  // 1, 2 without 0.25
  r.points = {-0.5, 0.5, 2.5};
  r.zero_half_width = 0.01;
  r.band = hs::driver::ZeroBand{-0.5, 0.5};
  Verdict v = r.verdict();
  EXPECT_FALSE(v.success) << text(v);
  EXPECT_TRUE(v.has(Reason::Band)) << text(v);
  EXPECT_EQ(v.in_band, 4);
  // As wide as it was asked for.
  r.zero_half_width = 0.5;
  v = r.verdict();
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_NE(v.statement.find("4 were counted"), std::string::npos) << text(v);
  // Asked for by nobody.
  r.zero_half_width = -1.0;
  EXPECT_FALSE(r.verdict().success);
  const double unit = hs::driver::zero_unit(p.a, &p.b);
  Result<TypeParam> thin(p, one_end(TargetMode::Smallest, 2), {3, 4}, 2);  // 0.25, 1
  thin.points = {-50.0 * unit, 50.0 * unit, 1.5};
  thin.band = hs::driver::ZeroBand{-50.0 * unit, 50.0 * unit};
  EXPECT_FALSE(thin.verdict_of_exact_counts().success) << text(thin.verdict_of_exact_counts());
  thin.zero_half_width = 0.0;
  EXPECT_TRUE(thin.verdict_of_exact_counts().success) << text(thin.verdict_of_exact_counts());
  // Counts at its ends in vain: further out, as far as the band may reach.
  VerdictInput in = thin.input();
  in.counts[0].error = in.counts[1].error = -1.0;
  in.counts[2].error = 0.0;
  v = hs::driver::judge(in);
  EXPECT_FALSE(v.success || v.band) << text(v);
  ASSERT_EQ(v.ask.size(), 2u);
  EXPECT_NEAR(v.ask[0], -99.5 * unit, 1e-6 * unit);
  EXPECT_NEAR(v.ask[1], 99.5 * unit, 1e-6 * unit);
  for (const double s : v.ask) in.counts.push_back({s, p.below(s), CountMaker::Counter, true, 0.0});
  v = hs::driver::judge(in);
  EXPECT_TRUE(v.success) << text(v);
  // A tighter count that a zero lies on: one further out, as far as the band may reach, will do.
  in.counts.push_back({0.0, p.below(0.0) + 1, CountMaker::Shift, true, 5.0 * unit});
  v = hs::driver::judge(in);
  EXPECT_TRUE(v.success) << text(v);
  // Two counts at the same place, and a zero lies on it: the one that leaves it in the band is the
  // one that agrees with the pairs beyond, whichever was made first.
  for (const bool larger_first : {false, true}) {
    in = thin.input();
    in.counts.clear();
    const index_t one = larger_first ? 1 : 0;
    for (const index_t more : {one, 1 - one}) {
      in.counts.push_back({-50.0 * unit, 1 - more, CountMaker::Main, true, 5.0 * unit});
      in.counts.push_back({50.0 * unit, 2 + more, CountMaker::Main, true, 5.0 * unit});
    }
    in.counts.push_back({1.5, 5, CountMaker::Main, true, 0.0});
    v = hs::driver::judge(in);
    EXPECT_TRUE(v.success) << text(v);
    EXPECT_EQ(v.in_band, 3) << text(v);
  }
  // Inside of what was asked for: nothing is returned, and what was found does not compete.
  Result<TypeParam> in_it(p, nearest(0.2, 1), {4, 3}, 1);  // 1, with 0.25 found and left out
  in_it.points = {-0.2, 0.2, 0.3, 1.5};
  in_it.zero_half_width = 0.3;
  in_it.band = hs::driver::ZeroBand{-0.2, 0.2};
  EXPECT_TRUE(in_it.verdict().success) << text(in_it.verdict());
  std::swap(in_it.lambda[0], in_it.lambda[1]);
  for (index_t i = 0; i < in_it.x.rows(); ++i) std::swap(in_it.x(i, 0), in_it.x(i, 1));
  v = in_it.verdict();
  EXPECT_FALSE(v.success) << text(v);
  EXPECT_EQ(v.reasons, std::vector<Reason>{Reason::Band}) << text(v);
  // Too wide, but far from the answer.
  Result<TypeParam> far(p, nearest(4.1, 2), {7, 8}, 2);  // 4, 5
  far.points = {-0.5, 0.5, 3.1, 5.5};
  far.zero_half_width = 0.01;
  far.band = hs::driver::ZeroBand{-0.5, 0.5};
  v = far.verdict();
  EXPECT_TRUE(v.success) << text(v);
  ASSERT_TRUE(v.band.has_value());
  EXPECT_NEAR(v.band->upper, 0.5, far.reach());
  // Errors of the counts beside zero that are larger than the band: some of the three zeros are
  // counted below it. The number of pairs that are no zeros must not suffer from that.
  Result<TypeParam> all(p, nearest(0.0, 1), {3, 0, 1, 2, 4, 5}, 1);  // 0.25, zeros, 1, 2
  all.zero_half_width = 0.001;
  all.band = hs::driver::ZeroBand{-0.001, 0.001};
  in = all.input();
  in.counts.clear();
  for (const auto& [s, nu] : std::vector<std::pair<double, index_t>>{
           {-0.0011, 0}, {-0.001, 1}, {0.001, 2}, {0.0011, 3}, {2.5, 6}})
    in.counts.push_back({s, nu, CountMaker::Main, true, 0.1});
  v = hs::driver::judge(in);
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_EQ(v.in_band, 3) << text(v);
  EXPECT_EQ(v.pairs, 3) << text(v);
  // No count tells how many there are.
  in.counts.erase(in.counts.begin());
  in.counts.erase(in.counts.begin() + 2);
  v = hs::driver::judge(in);
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_EQ(v.in_band, 3) << text(v);
  EXPECT_EQ(v.pairs, 3) << text(v);
}

// Fault 8. A bound of B that is not proven, and what one that is wrong would do.
TYPED_TEST(VerdictTyped, AWrongBoundOfBIsSeen) {
  Random rand(11);
  std::vector<double> lam;
  for (int i = 1; i <= 24; ++i) lam.push_back(i);
  const Exact<TypeParam> p(lam, 12, rand);
  ASSERT_LT(p.theta, 0.02);
  auto r = this->four(p);
  r.proven = false;
  Verdict v = r.verdict();
  EXPECT_FALSE(v.success || v.passed || v.rigorous) << text(v);
  EXPECT_EQ(v.reasons, std::vector<Reason>{Reason::Weight}) << text(v);
  EXPECT_TRUE(std::isnan(v.value_error[0]));
  // The residual of a moved value, measured with the bound, covers the move; with theta = 1 (a
  // diagonal B) it may not.
  r.proven = true;
  bool too_small = false;
  for (int j = 0; j < 4; ++j) {
    auto moved = r;
    moved.lambda[at(j)] += 1e-3;
    EXPECT_GE(moved.input().residual[at(j)], 1e-3) << j;
    moved.theta = 1.0;
    too_small = too_small || moved.input().residual[at(j)] < 1e-3;
  }
  EXPECT_TRUE(too_small || p.theta > 0.5);
}

// Fault 9. V0.
TYPED_TEST(VerdictTyped, NumbersThatAreNoneAreSeen) {
  const auto p = this->pencil();
  const VerdictInput good = this->four(p).input();
  for (int which = 0; which < 6; ++which) {
    VerdictInput in = good;
    (which == 0   ? in.lambda[1]
     : which == 1 ? in.backward_error[2]
     : which == 2 ? in.residual[0]
     : which == 3 ? in.defect[3]
     : which == 4 ? in.gram
                  : in.overlap) = which % 2 ? kNaN : std::numeric_limits<double>::infinity();
    const Verdict v = hs::driver::judge(in);
    EXPECT_FALSE(v.success || v.passed) << which;
    EXPECT_EQ(v.reasons, std::vector<Reason>{Reason::NotFinite}) << which << text(v);
  }
  auto r = this->four(p);
  r.x(3, 1) = TypeParam(kNaN);
  EXPECT_TRUE(r.verdict().has(Reason::NotFinite)) << text(r.verdict());
}

TYPED_TEST(VerdictTyped, TheNumberOfPairsIsTheOneAskedFor) {
  const auto p = this->pencil();
  auto r = this->four(p);
  r.target.k = 5;
  const Verdict v = r.verdict();
  EXPECT_TRUE(v.passed) << text(v);  // the statement about the window is true
  EXPECT_FALSE(v.success);
  EXPECT_EQ(v.reasons, std::vector<Reason>{Reason::Number}) << text(v);
}

TYPED_TEST(VerdictTyped, AnIntervalHoldsWhatIsReturned) {
  const auto p = this->pencil();
  Result<TypeParam> r(p, interval(8.5, 12.5), {8, 9, 10, 11}, 4);
  r.points = {8.4, 12.6};
  EXPECT_TRUE(r.verdict().success) << text(r.verdict());
  // A pair found inside and not returned: LEFTOUT.
  r.returned = 3;
  EXPECT_EQ(r.verdict().reasons, std::vector<Reason>{Reason::LeftOut}) << text(r.verdict());
  // One from outside: EXTRA.
  Result<TypeParam> more(p, interval(8.5, 11.5), {8, 9, 10, 11}, 4);
  more.points = {8.4, 12.6};
  EXPECT_EQ(more.verdict().reasons, std::vector<Reason>{Reason::Extra}) << text(more.verdict());
  more.returned = 3;  // found, not returned, outside: as it should be
  EXPECT_TRUE(more.verdict().success) << text(more.verdict());
  // Not counted up to the end.
  Result<TypeParam> open(p, interval(8.5, 12.95), {8, 9, 10, 11}, 4);
  open.points = {8.4, 12.6};
  EXPECT_FALSE(open.verdict().success) << text(open.verdict());
  // An empty one.
  Result<TypeParam> none(p, interval(8.2, 8.8), {}, 0);
  none.points = {8.2, 8.8};
  EXPECT_TRUE(none.verdict().success) << text(none.verdict());
  none.wrong = {0, 1};
  EXPECT_FALSE(none.verdict().success) << text(none.verdict());
}

// One count is enough where the pairs below it are all there are: nobody has to say so.
TYPED_TEST(VerdictTyped, OneCountIsEnoughAtAnEndOfTheSpectrum) {
  const auto p = this->pencil();
  Result<TypeParam> r(p, nearest(1.4, 3), {0, 1, 2}, 3);
  r.points = {3.5};
  const Verdict v = r.verdict();
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_TRUE(std::isinf(v.lower));
}

TYPED_TEST(VerdictTyped, OtherEvidencePassesThroughAsWhatItIs) {
  const auto p = this->pencil();
  auto r = this->four(p);
  r.points.clear();
  VerdictInput in = r.input();
  EXPECT_EQ(hs::driver::judge(in).reasons, std::vector<Reason>{Reason::NoCount});
  in.counting = false;  // certificate = off
  Verdict v = hs::driver::judge(in);
  EXPECT_TRUE(v.success && !v.passed && !v.rigorous) << text(v);
  EXPECT_EQ(v.status, VerdictStatus::NotCounted);
  EXPECT_NE(v.statement.find("nothing was counted"), std::string::npos);
  in.counting = true;
  in.cleared = hs::driver::ClearedRadius{10.2, 1.9, 1e-9, true, 4, 0.0};
  v = hs::driver::judge(in);
  EXPECT_TRUE(v.success && v.passed && v.rigorous && v.by_radius) << text(v);
  EXPECT_EQ(v.failure_probability, 1e-9);
  EXPECT_NE(v.statement.find("with probability 1 - 1e-09"), std::string::npos) << text(v);
  EXPECT_EQ(v.pairs, 4);
  // Its end on a pair: on which side the eigenvalue lies is not known, so it is left outside.
  in.cleared->radius = 12.0 - 10.2;
  in.cleared->inside = 3;
  in.residual[3] = 1e-9;
  v = hs::driver::judge(in);
  EXPECT_TRUE(v.success && v.passed) << text(v);
  EXPECT_EQ(v.pairs, 3);
  EXPECT_LT(v.upper, 12.0 - 0.9e-9);
  in.cleared->proven = false;
  v = hs::driver::judge(in);
  EXPECT_TRUE(v.success && !v.rigorous) << text(v);
  in.cleared->radius = 1.7;  // 12 is at 1.8
  EXPECT_FALSE(hs::driver::judge(in).success);
  // The same at its lower end.
  Result<TypeParam> two(p, nearest(10.2, 2), {9, 10, 8}, 2);
  two.points.clear();
  in = two.input();
  in.residual[2] = 1e-9;
  in.cleared = hs::driver::ClearedRadius{10.2, 10.2 - 9.0, 1e-9, true, 2, 0.0};
  v = hs::driver::judge(in);
  EXPECT_TRUE(v.success && v.passed) << text(v);
  EXPECT_EQ(v.pairs, 2);
  EXPECT_GT(v.lower, 9.0 + 0.9e-9);
  // Nothing of it left beside the only pair: counts around that pair decide.
  Result<TypeParam> one(p, nearest(12.0, 1), {11}, 1);
  one.points.clear();
  in = one.input();
  in.residual[0] = 1e-9;
  in.cleared = hs::driver::ClearedRadius{12.0, 1e-10, 1e-9, true, 1, 0.0};
  v = hs::driver::judge(in);
  EXPECT_FALSE(v.success) << text(v);
  ASSERT_EQ(v.ask.size(), 2u) << text(v);
  for (const double s : v.ask) in.counts.push_back({s, p.below(s), CountMaker::Counter, true, 0.0});
  v = hs::driver::judge(in);
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_EQ(v.pairs, 1);
}

// V5: a cleared radius is about the matrix that was factorized and about the pairs that the check
// was made with. It loses the error of a count at its centre, holds only where as many pairs are
// there as were found inside, and gives way to counts.
TYPED_TEST(VerdictTyped, AClearedRadiusHoldsWithinItsErrorAndForItsPairs) {
  const auto p = this->pencil();
  auto r = this->four(p);
  r.points.clear();
  VerdictInput in = r.input();
  const hs::driver::ClearedRadius cleared{10.2, 1.9, 1e-9, true, 4, 0.05};  // 12 is at 1.8
  in.cleared = cleared;
  Verdict v = hs::driver::judge(in);
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_NEAR(v.lower, 10.2 - 1.85, 1e-12);
  EXPECT_NEAR(v.upper, 10.2 + 1.85, 1e-12);
  EXPECT_EQ(v.count_error, 0.05);
  const auto refused = [&](Reason why, index_t inside, double error) {
    in.cleared = cleared;
    in.cleared->inside = inside;
    in.cleared->error = error;
    const Verdict w = hs::driver::judge(in);
    EXPECT_FALSE(w.success || w.passed || w.by_radius) << inside << " " << error << text(w);
    EXPECT_EQ(w.reasons, std::vector<Reason>{why}) << inside << " " << error << text(w);
    EXPECT_FALSE(w.ask.empty()) << text(w);
  };
  refused(Reason::Place, 4, 0.2);     // too much for the farthest pair
  refused(Reason::Count, 4, 1.9);     // nothing is left
  refused(Reason::Count, 4, 700.0);
  refused(Reason::Count, 4, -1.0);    // not known
  refused(Reason::Count, -1, 0.05);
  refused(Reason::Cluster, 5, 0.05);  // a pair that was found is not among those handed over
  refused(Reason::Excess, 3, 0.05);   // one that the check has not seen
  // It says that nothing is missing, and it is wrong: 8, 9, 10, 11 without 12. Two counts show it.
  Result<TypeParam> wrong(p, nearest(10.2, 4), {9, 10, 8, 7}, 4);
  wrong.points.clear();
  in = wrong.input();
  in.cleared = hs::driver::ClearedRadius{10.2, 2.3, 1e-9, true, 4, 0.0};
  EXPECT_TRUE(hs::driver::judge(in).success);
  for (const double s : {11.5, 12.25})
    in.counts.push_back({s, p.below(s), CountMaker::Counter, true, 0.0});
  v = hs::driver::judge(in);
  EXPECT_FALSE(v.success || v.passed) << text(v);
  EXPECT_TRUE(v.has(Reason::Cluster)) << text(v);
  in.counts[1].error = -1.0;  // such a count says nothing
  EXPECT_TRUE(hs::driver::judge(in).success);
  // Counts at its ends that agree with it, and one that shows nothing new inside: it stands.
  in = r.input();
  in.cleared = cleared;
  for (const double s : {9.5, 12.05})
    in.counts.push_back({s, p.below(s), CountMaker::Counter, true, 0.0});
  EXPECT_TRUE(hs::driver::judge(in).success) << text(hs::driver::judge(in));
}

// V9: a value has the accuracy that was asked for, or cannot be told from zero at all with an error
// of a zero unit. The report says what the errors are.
TYPED_TEST(VerdictTyped, ASmallValueIsAccurateOrZero) {
  Random rand(11);
  const Exact<TypeParam> p({0x1p-10, 1, 2, 3, 4, 5}, 1, rand);
  Result<TypeParam> r(p, one_end(TargetMode::Smallest, 2), {0, 1}, 2);
  r.points = {-0.5, 1.5};
  VerdictInput in = r.input();
  in.zero_unit = 0x1p-8;
  const auto with = [&](double error) {
    in.residual[0] = in.defect[0] = error;
    return hs::driver::judge(in);
  };
  Verdict v = with(1e-7 * 0x1p-10);
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_NEAR(v.accuracy, 1e-7, 1e-8);
  EXPECT_EQ(v.zero_values, 0);
  // Within a zero unit, but its size is known: wrong by a quarter of it is not accurate.
  v = with(0x1p-12);
  EXPECT_EQ(v.reasons, std::vector<Reason>{Reason::Accuracy}) << text(v);
  EXPECT_NEAR(v.accuracy, 0.25, 0.01);
  EXPECT_EQ(v.zero_values, 0);
  // It may as well be zero. The accuracy is that of the other one.
  v = with(0x1p-9);
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_LT(v.accuracy, 1e-9);
  EXPECT_EQ(v.zero_values, 1);
  EXPECT_NEAR(v.value_error[0], 0x1p-9, 0x1p-12);
  // More than a zero unit.
  v = with(0x1p-7);
  EXPECT_EQ(v.reasons, std::vector<Reason>{Reason::Accuracy}) << text(v);
  EXPECT_EQ(v.zero_values, 1);
  in.zero_unit = 0x1p-10;
  EXPECT_FALSE(with(0x1p-9).success);
  // Nobody has proven anything about B: there is no error to speak of.
  in.weight_proven = false;
  EXPECT_TRUE(std::isnan(with(1e-10).accuracy));
}

// V9: a value that was told from zero once is not one that cannot be told from zero because a later
// step has made its error larger.
TYPED_TEST(VerdictTyped, AZeroWasNeverToldFromZero) {
  Random rand(13);
  const Exact<TypeParam> p({0, 0x1p-10, 1, 2, 3, 4}, 1, rand);
  Result<TypeParam> r(p, one_end(TargetMode::Smallest, 3), {0, 1, 2}, 3);
  r.points = {-0.5, 1.5};
  VerdictInput in = r.input();
  in.zero_unit = 0x1p-6;
  const auto with = [&](double first, double second, std::vector<hs::driver::ToldValue> told) {
    in.residual[0] = in.defect[0] = first;
    in.residual[1] = in.defect[1] = second;
    in.told = std::move(told);
    return hs::driver::judge(in);
  };
  const std::vector<Reason> no{Reason::Accuracy};
  Verdict v = with(1e-300, 0x1p-9, {});
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_EQ(v.zero_values, 2);
  EXPECT_EQ(v.zero, (std::vector<char>{1, 1, 0}));
  v = with(1e-300, 0x1p-9, {{0x1p-10, 0x1p-14}});
  EXPECT_EQ(v.reasons, no) << text(v);
  EXPECT_GT(v.accuracy, 1.0);
  // The larger error does not have to be about the same value.
  EXPECT_EQ(with(1e-300, 0x1p-9, {{0x1p-9, 0x1p-14}}).reasons, no);
  EXPECT_TRUE(with(1e-300, 0x1p-9, {{0x1p-7, 0x1p-14}}).success);  // that of another eigenvalue
  EXPECT_TRUE(with(1e-300, 0x1p-9, {{0x1p-10, 0x1p-8}}).success);  // it knew less
  EXPECT_TRUE(with(1e-300, 1e-7 * 0x1p-10, {{0x1p-10, 0x1p-14}}).success);  // still told
  // The first cannot be told from zero, and the second is the one that was: they are apart.
  v = with(0x1.ep-11, 1e-7 * 0x1p-10, {{0x1p-10, 0x1p-12}});
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_EQ(v.zero_values, 1);
  // Not where the errors meet: it may be either of them.
  EXPECT_EQ(with(0x1p-9, 0x1p-11, {{0x1p-10, 0x1p-14}}).reasons, no);
}

// V9: the null vectors of an assembled matrix have values of the rounding of its entries, and the
// residual is sharper than that. Nobody wants six digits of them; of a value that is accurate all
// the same nobody says that it is a zero.
TYPED_TEST(VerdictTyped, AZeroOfTheEntries) {
  Random rand(14);
  const Exact<TypeParam> p({0x1p-10, 1, 2, 3, 4, 5}, 1, rand);
  Result<TypeParam> r(p, one_end(TargetMode::Smallest, 2), {0, 1}, 2);
  r.points = {-0.5, 1.5};
  VerdictInput in = r.input();
  in.zero_unit = 0x1p-8;
  const auto with = [&](double error, double units) {
    in.residual[0] = in.defect[0] = error;
    in.entries = {units * 0x1p-10 / hs::driver::kVerdictEntryUnits, 0.0};
    return hs::driver::judge(in);
  };
  const std::vector<Reason> no{Reason::Accuracy};
  Verdict v = with(0x1p-12, 1.5);
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_EQ(v.zero, (std::vector<char>{1, 0}));
  EXPECT_EQ(v.zero_values, 1);
  EXPECT_LT(v.accuracy, 1e-9);
  // The whole of value +- error has to lie there.
  EXPECT_EQ(with(0x1p-12, 1.125).reasons, no);
  EXPECT_EQ(with(0x1p-12, 0.0).reasons, no);
  in.entries.clear();
  EXPECT_EQ(hs::driver::judge(in).reasons, no);
  v = with(1e-7 * 0x1p-10, 1.5);
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_EQ(v.zero_values, 0);
  EXPECT_NEAR(v.accuracy, 1e-7, 1e-8);
  // What an earlier verdict has told from zero does not matter here.
  in.told = {{0x1p-10, 0x1p-14}};
  EXPECT_TRUE(with(0x1p-12, 1.5).success);
  // Within 100 zero units as well, however much huge entries leave open.
  in.zero_unit = 1.01e-2 * (0x1p-10 + 0x1p-12);
  EXPECT_TRUE(with(0x1p-12, 1.5).success) << text(with(0x1p-12, 1.5));
  in.zero_unit = 0.99e-2 * (0x1p-10 + 0x1p-12);
  for (const double units : {1.5, 1e3, 1e12}) {
    v = with(0x1p-12, units);
    EXPECT_EQ(v.reasons, no) << text(v);
    EXPECT_EQ(v.zero_values, 0);
  }
}

// V8: of two at nearly the same distance the wrong one is returned. 1e-8 of the distance or of the
// shift is allowed, a zero unit only if the last one that is returned is a zero.
TYPED_TEST(VerdictTyped, ATieIsNarrow) {
  Random rand(12);
  const Exact<TypeParam> p({1, 10, 12, 20, 30}, 2, rand);
  const auto judged = [&](double beyond_the_middle) {
    Result<TypeParam> r(p, nearest(11.0 + beyond_the_middle, 1), {1, 2}, 1);  // 10 for 12
    r.points = {8.0, 14.0};
    return r.verdict();
  };
  EXPECT_TRUE(judged(0x1p-25).success) << text(judged(0x1p-25));  // 6e-8 of 1.1e-7
  const Verdict v = judged(0x1p-23);                              // 2.4e-7
  EXPECT_FALSE(v.success) << text(v);
  EXPECT_EQ(v.reasons, std::vector<Reason>{Reason::Tie}) << text(v);
  const Exact<TypeParam> q({0x1p-20, 0x1p-19, 1, 2, 3}, 1, rand);
  Result<TypeParam> small(q, one_end(TargetMode::Smallest, 1), {1, 0}, 1);
  small.points = {-0.5, 0.5};
  VerdictInput in = small.input();
  for (const double unit : {0x1p-20, 0x1.01p-19, 0x1p-8}) {  // both can be told from zero
    in.zero_unit = unit;
    const Verdict told = hs::driver::judge(in);
    EXPECT_EQ(told.reasons, std::vector<Reason>{Reason::Tie}) << text(told);
    EXPECT_EQ(told.zero_values, 0);
  }
  in.residual[0] = in.defect[0] = 0x1.1p-19;  // the returned one cannot
  Verdict zero = hs::driver::judge(in);
  EXPECT_TRUE(zero.success) << text(zero);
  EXPECT_EQ(zero.zero_values, 1);
  in.zero_unit = 0x1p-19;
  EXPECT_TRUE(hs::driver::judge(in).has(Reason::Tie)) << text(hs::driver::judge(in));
  // Two zeros of the entries: which of them is returned does not matter either.
  in = small.input();
  in.zero_unit = 0x1p-8;
  in.residual[0] = in.defect[0] = 0x1p-24;
  in.entries.assign(2, 0x1p-22);
  zero = hs::driver::judge(in);
  EXPECT_TRUE(zero.success) << text(zero);
  EXPECT_EQ(zero.zero_values, 1);
}

// Two counts whose errors end at the same place, and the numbers differ: an eigenvalue lies within
// the errors. The sentence names the number that the pairs agree with, whichever was made first.
TYPED_TEST(VerdictTyped, TheNumberOfPairsIsThatOfTheTighterCount) {
  const auto p = this->pencil();
  auto r = this->four(p);
  r.points.clear();
  for (const bool larger_first : {false, true}) {
    VerdictInput in = r.input();
    const index_t one = larger_first ? 1 : 0;
    for (const index_t more : {one, 1 - one}) {  // 13 is counted below 12.875 or not, 8 below 8.125
      in.counts.push_back({12.875, 12 + more, CountMaker::Main, true, 0.25});
      in.counts.push_back({8.125, 7 + more, CountMaker::Main, true, 0.25});
    }
    const Verdict v = hs::driver::judge(in);
    EXPECT_TRUE(v.success) << text(v);
    EXPECT_EQ(v.pairs, 4) << text(v);
  }
}

// V6: a residual too large to prove a value to value_tol. Two counts beside the value, which the
// verdict asks for, enclose its eigenvalue; where one is in vain, another point.
TYPED_TEST(VerdictTyped, CountsBesideAValueEncloseItsEigenvalue) {
  const auto p = this->pencil();
  VerdictInput in = this->four(p).input();
  in.residual[3] = in.defect[3] = 1e-3;  // that of 12
  Verdict v = hs::driver::judge(in);
  EXPECT_EQ(v.reasons, std::vector<Reason>{Reason::Accuracy}) << text(v);
  ASSERT_EQ(v.ask.size(), 2u) << text(v);
  EXPECT_NEAR(v.ask[0], 12.0, 1.2e-5);
  EXPECT_LT(v.ask[0], 12.0);
  EXPECT_GT(v.ask[1], 12.0);
  const double below = v.ask[0], above = v.ask[1];
  const auto counted = [&](double s, index_t wrong) {
    in.counts.push_back({s, p.below(s) + wrong, CountMaker::Counter, true, 0.0});
  };
  in.counts.push_back({below, -1, CountMaker::Counter, true, -1.0});
  counted(above, 0);
  v = hs::driver::judge(in);
  EXPECT_FALSE(v.success) << text(v);
  ASSERT_FALSE(v.ask.empty()) << text(v);
  const double other = *std::min_element(v.ask.begin(), v.ask.end());
  EXPECT_NE(other, below);
  EXPECT_LT(other, 12.0);
  EXPECT_GT(other, 12.0 - 1.2e-5);
  const std::vector<hs::driver::CountRecord> before = in.counts;
  for (const double s : v.ask) counted(s, 0);
  v = hs::driver::judge(in);
  EXPECT_TRUE(v.success && v.rigorous) << text(v);
  EXPECT_LE(v.value_error[3], 1.2e-5);
  EXPECT_GE(v.value_error[3], std::max(12.0 - other, above - 12.0));
  // The count says that the eigenvalue lies on the other side: the value is wrong.
  in.counts = before;
  counted(other, 1);
  v = hs::driver::judge(in);
  EXPECT_FALSE(v.success) << text(v);
  // On both sides: none of the pairs has it, and the numbers contradict each other.
  in.counts = before;
  counted(12.0 - 2e-3, 1);
  EXPECT_FALSE(hs::driver::judge(in).passed);
}

// A stretch between two counts of the same number is empty: what an error bound of a value says of
// it is cut there, on the side where it reaches beyond the only count.
TYPED_TEST(VerdictTyped, AnEmptyStretchEndsTheErrorOfAValue) {
  const auto p = this->pencil();
  VerdictInput in = this->four(p).input();
  in.residual[3] = 0.4;  // 12 +- 0.4, counted at 12.5
  in.defect[3] = 0.3;
  const auto exact = [&](double s) {
    in.counts.push_back({s, p.below(s), CountMaker::Counter, true, 0.0});
  };
  EXPECT_GT(hs::driver::judge(in).value_error[3], 0.3);
  exact(12.25);
  EXPECT_LT(hs::driver::judge(in).value_error[3], 0.41);
  exact(12.0 + 1e-6);
  exact(12.0 - 1e-6);
  const Verdict v = hs::driver::judge(in);
  EXPECT_TRUE(v.success) << text(v);
  EXPECT_NEAR(v.value_error[3], 1e-6, 1e-9);
}

// Values that are wrong by less than their bounds say, and counts wherever the verdict asks for
// them: the error it proves is never smaller than the true one.
TYPED_TEST(VerdictTyped, CountsBesideAValueNeverHideItsError) {
  int proven = 0, refused = 0;
  for (unsigned seed = 1; seed <= 400; ++seed) {
    Random r(9000 + seed);
    std::vector<double> lam;
    const int n = 12 + r.below(20);
    for (int i = 0; i < n; ++i) lam.push_back(1.0 + 0.25 * r.below(3 * n));  // with copies
    const Exact<TypeParam> p(lam, 1 + r.below(3), r);
    const index_t k = 2 + r.below(4);
    std::vector<index_t> found(at(k));
    std::iota(found.begin(), found.end(), index_t{0});
    for (index_t i = k; i < n && p.lam[at(i)] < p.lam[at(k - 1)] + 0.1; ++i) found.push_back(i);
    Result<TypeParam> res(p, one_end(TargetMode::Smallest, k), found, k);
    res.points = {p.lam[at(found.back())] + 0.1};
    res.tol = 1e-1;
    res.theta = p.theta * std::pow(10.0, -10.0 * r.real());  // bounds far above the errors
    std::vector<double> wrong(found.size(), 0.0);
    for (double& e : wrong)
      if (r.below(3) == 0) e = std::pow(10.0, -9.0 + 7.0 * r.real()) * (r.below(2) ? 1.0 : -1.0);
    for (std::size_t j = 0; j < wrong.size(); ++j) res.lambda[j] += wrong[j];
    VerdictInput in = res.input();
    Verdict v = hs::driver::judge(in);
    for (int round = 0; round < 5 && !v.success && !v.ask.empty(); ++round) {
      EXPECT_LE(v.ask.size(), 8u) << seed;
      for (const double s : v.ask) {
        const bool fails = r.below(6) == 0;
        in.counts.push_back(
            {s, fails ? -1 : p.below(s), CountMaker::Counter, true, fails ? -1.0 : 0.0});
      }
      v = hs::driver::judge(in);
    }
    (v.success ? proven : refused)++;
    // The values in ascending order belong to the eigenvalues in ascending order.
    std::vector<std::size_t> order(found.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(),
              [&](std::size_t i, std::size_t j) { return res.lambda[i] < res.lambda[j]; });
    ASSERT_EQ(v.error.size(), found.size()) << seed;
    for (std::size_t i = 0; i < order.size(); ++i)
      EXPECT_GE(v.error[order[i]],
                std::abs(res.lambda[order[i]] - p.lam[at(found[i])]) * (1.0 - 1e-9))
          << "seed " << seed << ": " << text(v);
    EXPECT_FALSE(v.has(Reason::Excess)) << "seed " << seed << ": " << text(v);
  }
  EXPECT_GT(proven, 150);
  EXPECT_GT(refused, 40);
}

TEST(Verdict, GroupsHoldAsManyEigenvaluesAsValues) {
  const auto g = hs::driver::value_groups({1.0, 2.0, 2.1, 5.0}, {0.1, 0.06, 0.06, 0.1}, 0.0);
  ASSERT_EQ(g.size(), 3u);
  EXPECT_EQ(g[1].first, 1);
  EXPECT_EQ(g[1].last, 3);
  EXPECT_NEAR(g[1].lower, 2.0 - 0.06 * std::sqrt(2.0), 1e-12);
  // Intervals that touch only after they were joined: joined, too.
  EXPECT_EQ(hs::driver::value_groups({1.0, 1.3, 1.62}, {0.16, 0.16, 0.1}, 0.0).size(), 1u);
  EXPECT_EQ(hs::driver::value_groups({}, {}, 0.0).size(), 0u);
}

// Random results with random faults on random spectra: a success is right by the exact
// eigenvalues, and a result without a fault is a success.
TYPED_TEST(VerdictTyped, EverySuccessIsRight) {
  using T = TypeParam;
  int proven = 0, refused = 0, asked = 0;
  for (unsigned seed = 1; seed <= 1500; ++seed) {
    Random r(seed);
    std::vector<double> lam;
    const int n = 8 + r.below(24);
    for (int i = 0; i < n; ++i) lam.push_back(r.below(3 * n) * 0.25 - 2.0);  // with copies
    const Exact<T> p(lam, 1 + r.below(4), r);
    hs::Target t;
    const int mode = r.below(4);
    std::vector<index_t> all(lam.size());
    std::iota(all.begin(), all.end(), index_t{0});
    index_t k = 1 + r.below(5);
    double lo = 0.0, hi = 0.0;
    const auto between = [&](double s, double dir) {  // a point off the eigenvalues beyond s
      return s + dir * (0.03 + 0.2 * r.real());
    };
    if (mode == 0) {
      t = nearest(p.lam[at(r.below(n))] + 0.25 * (r.real() - 0.5), k);
      std::stable_sort(all.begin(), all.end(), [&](index_t i, index_t j) {
        return std::abs(p.lam[at(i)] - t.sigma) < std::abs(p.lam[at(j)] - t.sigma);
      });
      const double far = std::abs(p.lam[at(all[at(k - 1)])] - t.sigma);
      lo = between(t.sigma - far, -1.0), hi = between(t.sigma + far, 1.0);
    } else if (mode == 3) {
      const double a = p.lam[at(r.below(n))] - 0.1, b = a + 0.4 + 3.0 * r.real();
      t = interval(a, b);
      lo = a, hi = b;
      if (p.lam[at(std::min<index_t>(p.below(b), n - 1))] - b < 1e-3 ||
          b - p.lam[at(std::max<index_t>(p.below(b) - 1, 0))] < 1e-3)
        continue;
    } else {
      t = one_end(mode == 1 ? TargetMode::Smallest : TargetMode::Largest, k);
      if (mode == 2) std::reverse(all.begin(), all.end());
      const double last = p.lam[at(all[at(k - 1)])];
      lo = mode == 1 ? p.lam.front() - 1.0 : between(last, -1.0);
      hi = mode == 1 ? between(last, 1.0) : p.lam.back() + 1.0;
    }
    std::vector<index_t> found, others;
    for (const index_t i : all) {
      if (!(p.lam[at(i)] >= lo && p.lam[at(i)] <= hi)) continue;
      (mode == 3 || static_cast<index_t>(found.size()) < k ? found : others).push_back(i);
    }
    if (mode == 3) k = static_cast<index_t>(found.size());
    const int fault = r.below(8);
    const auto drop = [&](std::vector<index_t>& of) {
      if (!of.empty()) of.erase(of.begin() + r.below(static_cast<int>(of.size())));
    };
    if (fault == 1) drop(found);
    if (fault == 1 && mode != 3 && !others.empty()) {
      found.push_back(others.back());
      others.pop_back();
    }
    if (fault == 2) drop(others);
    if (fault == 3 && !found.empty() && !others.empty()) std::swap(found.back(), others.back());
    const auto returned = static_cast<index_t>(found.size());
    found.insert(found.end(), others.begin(), others.end());
    Result<T> res(p, t, found, returned);
    res.points = {lo, hi};
    if (fault == 4) res.wrong = {0, r.below(2) ? 1 : -1};
    if (fault == 5 && !found.empty()) {
      res.tol = 1e-2;
      res.lambda[at(r.below(static_cast<int>(found.size())))] += 0.02 * (r.real() - 0.5);
    }
    if (fault == 6) (r.below(2) ? res.points[0] : res.points[1]) = 0.5 * (lo + hi) + 0.031;
    VerdictInput in = res.input();
    if (fault == 7)  // counts that prove little: those that the verdict asks for do
      for (hs::driver::CountRecord& c : in.counts) c.error = r.real();
    Verdict v = hs::driver::judge(in);
    if (fault == 7) {
      for (int round = 0; round < 4 && !v.success; ++round) {
        EXPECT_FALSE(v.ask.empty()) << "seed " << seed << ": " << text(v);
        EXPECT_LE(v.ask.size(), 2u);
        for (const double s : v.ask)  // now and then one of the first ones fails
          if (round < 2 && r.below(5) == 0)
            in.counts.push_back({s, 0, CountMaker::Counter, true, -1.0});
          else
            in.counts.push_back({s, p.below(s), CountMaker::Counter, true, 0.0});
        v = hs::driver::judge(in);
      }
      asked += v.success ? 1 : 0;
    }
    if (fault == 0 || (fault == 7 && !v.ask.empty())) {
      EXPECT_TRUE(v.success) << "seed " << seed << ": " << text(v);
    }
    (v.success ? proven : refused)++;
    if (!v.success) continue;
    // Each returned pair is an eigenpair of its own ...
    std::vector<double> rest = p.lam;
    std::vector<double> got(res.lambda.begin(), res.lambda.begin() + returned);
    double worst = 0.0;
    std::sort(got.begin(), got.end());
    for (const double l : got) {
      const auto it = std::min_element(rest.begin(), rest.end(), [&](double x, double y) {
        return std::abs(x - l) < std::abs(y - l);
      });
      ASSERT_NE(it, rest.end());
      worst = std::max(worst, std::abs(*it - l));
      rest.erase(it);
    }
    EXPECT_LE(worst, 1e-6 * 30.0) << "seed " << seed << ": " << text(v);
    // ... and none of the others should have been returned in place of one.
    double far = 0.0, near = 1e300;
    for (const double l : got)
      far = std::max(far, mode == 0 ? std::abs(l - t.sigma) : mode == 1 ? l + 100.0 : 100.0 - l);
    for (const double l : rest)
      near = std::min(near, mode == 0 ? std::abs(l - t.sigma) : mode == 1 ? l + 100.0 : 100.0 - l);
    if (mode != 3) {
      EXPECT_LE(far, near + 1e-5) << "seed " << seed << ": " << text(v);
      EXPECT_EQ(returned, t.k) << "seed " << seed;
    } else {
      for (const double l : rest)
        EXPECT_FALSE(l > t.lower + 1e-6 && l < t.upper - 1e-6) << "seed " << seed << ": " << l;
      for (const double l : got)
        EXPECT_TRUE(l > t.lower - 1e-6 && l < t.upper + 1e-6) << "seed " << seed << ": " << l;
    }
  }
  EXPECT_GT(proven, 300);
  EXPECT_GT(refused, 300);
  EXPECT_GT(asked, 100);
}

}  // namespace
