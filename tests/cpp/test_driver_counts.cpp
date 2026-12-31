// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// "count = found" has to mean that nothing is missing, also where a few huge eigenvalues raise the
// scale so far that rounding errors of the factorization reach the wanted ones (driver/count_check,
// DESIGN §3.6-8b). The pencils here have eigenvalues that are known exactly, whatever the scale and
// the condition of B: a passed certificate with another count, or a success with another set of
// eigenvalues, is an error of the driver and not of the reference.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <nlohmann/json.hpp>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include "driver/count_check.hpp"
#include "driver/evidence.hpp"
#include "driver/internal.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/log.hpp"
#include "hsolve/solver.hpp"
#include "hsolve/sparse.hpp"
#include "linalg/double_double.hpp"
#include "support/fixtures.hpp"
#include "support/ldl_reader.hpp"

namespace {

using hs::cplx;
using hs::index_t;
using hs::TargetMode;

/// Numbers that depend on the seed only, not on the standard library.
class Random {
 public:
  explicit Random(unsigned seed) : gen_(seed) {}
  int below(int m) { return static_cast<int>(gen_() % static_cast<unsigned>(m)); }
  double real() { return static_cast<double>(gen_() >> 11) * 0x1p-53; }
  double sign() { return below(2) == 0 ? 1.0 : -1.0; }

 private:
  std::mt19937_64 gen_;
};

template <class T>
struct ExactPencil {
  hs::CsrMatrix<T> a, b;
  std::vector<double> lam;  ///< ascending
  hs::DenseMatrix<T> x;     ///< the eigenvectors P W^-1, X^H B X = I
  std::vector<double> lam_of_x;
  double unit = 0.0;  ///< all but the huge ones are multiples of it
};

/// A = P W^H diag(lam) W P^T and B = P W^H W P^T with W = I + integers below the diagonal, in
/// chains of `chain` rows: every entry is a double without rounding, so the eigenvalues are lam
/// exactly. cond(B) grows like big^(2 chain). Rows and columns are scaled by powers of 2 up to
/// 2^spread.
template <class T>
ExactPencil<T> exact_pencil(Random& r, std::vector<double> lam, double unit, int chain, int big,
                            int spread = 0) {
  const auto n = static_cast<index_t>(lam.size());
  const auto at = [](index_t i) { return static_cast<std::size_t>(i); };
  std::vector<index_t> p(lam.size());
  std::iota(p.begin(), p.end(), index_t{0});
  for (index_t i = n - 1; i > 0; --i) {
    std::swap(lam[at(i)], lam[at(r.below(i + 1))]);
    std::swap(p[at(i)], p[at(r.below(i + 1))]);
  }
  std::vector<index_t> row, col;
  std::vector<T> va, vb;
  std::vector<double> d(lam.size(), 1.0);
  for (index_t i = 0; spread > 0 && i < n; ++i) d[at(i)] = std::ldexp(1.0, r.below(spread + 1));
  const auto put = [&](index_t i, index_t j, T a, T b) {
    const T f(d[at(i)] * d[at(j)]);
    row.push_back(p[at(i)]), col.push_back(p[at(j)]), va.push_back(a * f), vb.push_back(b * f);
  };
  std::vector<T> w(lam.size() + 1, T(0));  // w[i] = W(i, i - 1)
  for (index_t i = 1; i < n; ++i) {
    if (i % chain == 0) continue;
    const double re = r.sign() * (std::max(1, big - 1) + r.below(2));
    if constexpr (hs::is_complex_v<T>)
      w[at(i)] = T(re, r.below(2 * big + 1) - big);
    else
      w[at(i)] = re;
  }
  for (index_t i = 0; i < n; ++i) {
    const double next = i + 1 < n ? std::norm(w[at(i + 1)]) : 0.0;
    put(i, i, T(lam[at(i)] + (next > 0.0 ? next * lam[at(i + 1)] : 0.0)), T(1.0 + next));
    if (w[at(i)] == T(0)) continue;
    put(i, i - 1, w[at(i)] * lam[at(i)], w[at(i)]);
    put(i - 1, i, hs::conj_if(w[at(i)]) * lam[at(i)], hs::conj_if(w[at(i)]));
  }
  ExactPencil<T> out;
  out.x.resize(n, n);
  for (index_t j = 0; j < n; ++j) {
    T value(1);
    out.x(p[at(j)], j) = T(1.0 / d[at(j)]);
    for (index_t i = j + 1; i < n && w[at(i)] != T(0); ++i) {
      value *= -w[at(i)];
      out.x(p[at(i)], j) = value * T(1.0 / d[at(i)]);
    }
  }
  out.lam_of_x = lam;
  out.a = hs::csr_from_coo<T>(n, n, row, col, va);
  out.b = hs::csr_from_coo<T>(n, n, row, col, vb);
  std::sort(lam.begin(), lam.end());
  out.lam = std::move(lam);
  out.unit = unit;
  return out;
}

/// How far rounding errors of the size of those in the entries can move each eigenvalue lam_of_x.
template <class T>
std::vector<double> sensitivity(const ExactPencil<T>& p) {
  std::vector<double> out;
  for (index_t j = 0; j < p.x.cols(); ++j) {
    double sum = 0.0;
    const double l = std::abs(p.lam_of_x[static_cast<std::size_t>(j)]);
    for (const auto& [m, f] : {std::pair{&p.a, 1.0}, std::pair{&p.b, l}})
      for (index_t i = 0; i < m->nrows; ++i)
        for (auto e = m->rowptr[static_cast<std::size_t>(i)];
             e < m->rowptr[static_cast<std::size_t>(i) + 1]; ++e)
          sum += f * std::abs(p.x(i, j)) * std::abs(m->values[static_cast<std::size_t>(e)]) *
                 std::abs(p.x(m->colind[static_cast<std::size_t>(e)], j));
    out.push_back(0x1p-53 * sum);
  }
  return out;
}

/// The eigenvalues before `level`, as smallest (side = 1) or largest (side = -1) comes to them, of
/// which the result s does not contain the eigenvectors. Left out are those that the certificate
/// states as equal to others or as zero, and those that rounding of the entries can move there.
template <class T>
std::vector<double> missing_before(const ExactPencil<T>& p, const hs::Solution<T>& s, double level,
                                   double side) {
  const auto at = [](index_t i) { return static_cast<std::size_t>(i); };
  const std::string& note = s.report.certificate.note;
  const auto numbers = [&](const char* start, const char* format, double& u, double& v) {
    const auto said = note.find(start);
    if (said == std::string::npos) return false;
    EXPECT_EQ(std::sscanf(note.c_str() + said, format, &u, &v), 2) << note;
    return true;
  };
  double centre = 0.0, width = -1.0, zero_lo = 0.0, zero_hi = 0.0;
  numbers("(all in ", "(all in %lf +- %lf)", centre, width);
  const bool zeros = numbers("zero band (", "zero band (%lf, %lf)", zero_lo, zero_hi);
  const auto moved = sensitivity(p);
  double group = 0.0;
  for (std::size_t j = 0; j < moved.size(); ++j)
    if (p.lam_of_x[j] == level || (zeros && p.lam_of_x[j] == 0.0)) group = std::max(group, moved[j]);
  std::vector<double> missing;
  for (index_t j = 0; j < p.x.cols(); ++j) {
    const double l = p.lam_of_x[at(j)], margin = 100.0 * std::max(group, moved[at(j)]);
    if (!(side * (level - l) > margin) || std::abs(l - centre) <= width) continue;
    if (zeros && l > zero_lo - margin && l < zero_hi + margin) continue;
    // How much of its eigenvector is in the span of the result.
    std::vector<T> bx(p.lam.size(), T(0));
    for (index_t i = 0; i < p.b.nrows; ++i)
      for (auto e = p.b.rowptr[at(i)]; e < p.b.rowptr[at(i) + 1]; ++e)
        bx[at(i)] += p.b.values[at(e)] * p.x(p.b.colind[at(e)], j);
    double part = 0.0;
    for (index_t q = 0; q < s.eigenvectors.cols(); ++q) {
      T c(0);
      for (index_t i = 0; i < p.b.nrows; ++i) c += hs::conj_if(bx[at(i)]) * s.eigenvectors(i, q);
      part += std::norm(c);
    }
    if (!(part > 0.5)) missing.push_back(l);
  }
  return missing;
}

/// A few levels with several copies of each between 0.5 and 60, and `huge` eigenvalues of up to
/// 2^exponent.
std::vector<double> levels_and_huge(Random& r, index_t n, double unit, int huge, int exponent) {
  std::vector<double> level(static_cast<std::size_t>(std::max<index_t>(3, n / (3 + r.below(12)))));
  for (double& v : level) v = unit * std::floor((0.5 + 59.5 * r.real()) / unit);
  std::vector<double> lam;
  for (index_t i = 0; i < n - huge; ++i)
    lam.push_back(level[static_cast<std::size_t>(r.below(static_cast<int>(level.size())))]);
  for (int i = 0; i < huge; ++i)
    lam.push_back(std::floor(std::ldexp(0.3 + 0.7 * r.real(), exponent)));
  return lam;
}

index_t below(const std::vector<double>& lam, double s) {
  return std::lower_bound(lam.begin(), lam.end(), s) - lam.begin();
}

hs::SolverConfig config() {
  hs::SolverConfig cfg;
  cfg.threads = 1;
  cfg.memory_budget_gb = 4.0;
  return cfg;
}

template <class T>
class CountsTyped : public ::testing::Test {};
using Scalars = ::testing::Types<double, cplx>;
TYPED_TEST_SUITE(CountsTyped, Scalars);

// Every count that is called certain is that of the pencil, although many of the factorizations
// give another one; and few are not certain.
TYPED_TEST(CountsTyped, ACertainCountIsThatOfThePencil) {
  using T = TypeParam;
  int wrong = 0, uncertain = 0, counts = 0;
  for (unsigned seed = 1; seed <= 40; ++seed) {
    Random r(seed);
    const double unit = 0x1p-8;
    const auto p =
        exact_pencil<T>(r, levels_and_huge(r, 40 + r.below(80), unit, 4, 34 + r.below(3)), unit,
                        5 + 3 * r.below(3), 2);
    const hs::SolverConfig cfg = config();
    hs::SolveReport rep;
    hs::driver::PhaseClock clock;
    hs::driver::Ctx c{cfg, nullptr, rep, clock};
    const hs::ShiftedPencil<T> pencil(p.a, &p.b);
    const auto fac = hs::make_mumps_factorization<T>(hs::driver::factor_options_from(cfg, 1000.0));
    fac->analyze(pencil, 1.0, -10.0);
    for (int i = 0; i < 6; ++i) {
      // Half a unit beside an eigenvalue: nothing is closer.
      const double s =
          p.lam[static_cast<std::size_t>(r.below(static_cast<int>(p.lam.size()) - 4))] +
          r.sign() * 0.5 * unit;
      fac->set_null_pivot_detection(false);
      if (!fac->factorize(1.0, -s)) continue;  // a pivot of exactly zero
      const index_t nu = fac->inertia().neg, truth = below(p.lam, s);
      c.held = {};
      const auto checked = hs::driver::check_count(c, pencil, *fac, s, nu);
      ++counts;
      wrong += nu != truth;
      uncertain += !checked.certain;
      if (checked.certain) {
        EXPECT_EQ(checked.nu, truth) << "seed " << seed << ", s = " << s;
      }
    }
  }
  EXPECT_GT(wrong, 5) << "the test does not reach the counts it is about";
  EXPECT_LE(uncertain, counts / 20);
}

// The counts of bordered_count(), down to 1e-11 of an eigenvalue beside it and with eigenvalues of
// 1e10: all right, and most points are counted, where two moved factorizations find nothing.
TYPED_TEST(CountsTyped, ABorderedCountIsRightBesideAnEigenvalue) {
  using T = TypeParam;
  int bracketed = 0, points = 0;
  std::map<double, int> by;
  for (unsigned seed = 1; seed <= 40; ++seed) {
    Random r(9000 + seed);
    const double unit = 0x1p-8;
    const auto p =
        exact_pencil<T>(r, levels_and_huge(r, 40 + r.below(80), unit, 4, 34 + r.below(3)), unit,
                        5 + 3 * r.below(3), 2);
    const hs::SolverConfig cfg = config();
    hs::SolveReport rep;
    hs::driver::PhaseClock clock;
    hs::driver::Ctx c{cfg, nullptr, rep, clock};
    const hs::ShiftedPencil<T> pencil(p.a, &p.b);
    const auto fac = hs::make_mumps_factorization<T>(hs::driver::factor_options_from(cfg, 1000.0));
    fac->analyze(pencil, 1.0, -10.0);
    for (const double part : {1e-3, 1e-6, 1e-9, 1e-11}) {
      const double l = p.lam[static_cast<std::size_t>(r.below(static_cast<int>(p.lam.size()) - 4))];
      const double s = l * (1.0 + r.sign() * part);
      ++points;
      const auto found = hs::driver::bordered_count(c, pencil, *fac, s);
      if (found) {
        ++by[part];
        EXPECT_EQ(found->nu, below(p.lam, s)) << "seed " << seed << ", s = " << s;
        EXPECT_EQ(found->error, 0.0);
        EXPECT_EQ(found->s, s);
      }
      const auto two = hs::driver::bracketed_count<T>(p.a, &p.b, s, fac->pivot_order(),
                                                      hs::driver::factor_options_from(cfg, 1000.0));
      bracketed += two.has_value();
      if (two) {
        EXPECT_EQ(two->nu, below(p.lam, s));
      }
    }
  }
  // At least 33 of 40 at 1e-9 and 28 at 1e-11 with the kernels for AVX-512.
  EXPECT_GE(by[1e-3], points / 4 * 9 / 10);
  EXPECT_GE(by[1e-6], points / 4 * 8 / 10);
  EXPECT_GE(by[1e-9], points / 4 * 6 / 10);
  EXPECT_LE(bracketed, points / 2);
}

// Levels of up to 30 copies, k in the midst of one, no huge eigenvalues: the first run finds some
// of the copies, and a rerun that starts with the same random vectors has no part in the others.
TYPED_TEST(CountsTyped, RerunsFindTheOtherCopies) {
  using T = TypeParam;
  int failed = 0;
  // Of the first 18000 problems, those where such a rerun misses copies, with either scalar.
  for (unsigned seed :
       {1906, 2432, 2558, 6508, 8779, 9447, 12505, 12628, 12774, 13342, 14358, 14381, 17332}) {
    Random r(7000 + seed);
    const double unit = 0x1p-8;
    const auto p = exact_pencil<T>(r, levels_and_huge(r, 40 + r.below(160), unit, 0, 0), unit,
                                   1 + r.below(8), 1, 8 * r.below(2));
    const TargetMode modes[] = {TargetMode::Nearest, TargetMode::Interval, TargetMode::Smallest};
    const int m = static_cast<int>(p.lam.size()), i = r.below(m), k = 1 + r.below(m / 4);
    auto cfg = config();
    cfg.target.mode = modes[r.below(3)];
    cfg.target.sigma =
        p.lam[static_cast<std::size_t>(i)] + (r.below(2) == 0 ? 0.25 * unit : r.real());
    cfg.target.k = k;
    cfg.target.lower = p.lam[static_cast<std::size_t>(i)] - 0.5 * unit;
    cfg.target.upper = p.lam[static_cast<std::size_t>(std::min(m - 1, i + k))] + 0.5 * unit;
    failed += !hs::solve(p.a, &p.b, cfg).report.success;
  }
  EXPECT_LE(failed, 3);
}

// Intervals that end half a unit beside eigenvalues. hsolve before the check of the counts: as many
// pairs as counted, and an eigenvalue in the middle of the interval missing.
TYPED_TEST(CountsTyped, NoIntervalPassesWithAnotherCount) {
  using T = TypeParam;
  int passed = 0, solved = 0;
  for (unsigned seed = 1; seed <= 150; ++seed) {
    Random r(1000 + seed);
    const double unit = 0x1p-8;
    const auto p = exact_pencil<T>(
        r, levels_and_huge(r, 40 + r.below(80), unit, 1 + 3 * r.below(2), 30 + r.below(7)), unit,
        5 + 3 * r.below(3), 2);
    const auto m = static_cast<int>(p.lam.size()) - 4;
    const int i = r.below(m), j = std::min(m - 1, i + 1 + r.below(25));
    auto cfg = config();
    cfg.target.mode = TargetMode::Interval;
    cfg.target.lower = p.lam[static_cast<std::size_t>(i)] - 0.5 * unit;
    cfg.target.upper = p.lam[static_cast<std::size_t>(j)] + 0.5 * unit;
    ++solved;
    try {
      const auto s = hs::solve(p.a, &p.b, cfg);
      const auto& cert = s.report.certificate;  // whose window can be wider than what was asked for
      if (!cert.passed) continue;
      ++passed;
      const index_t truth = below(p.lam, cert.upper) - below(p.lam, cert.lower);
      const index_t asked = below(p.lam, cfg.target.upper) - below(p.lam, cfg.target.lower);
      EXPECT_GE(truth, asked);
      EXPECT_EQ(cert.count_inertia, truth) << "seed " << seed;
      // What the wider window holds outside of the interval is returned only where its error does
      // not prove that it is outside.
      EXPECT_GE(static_cast<index_t>(s.eigenvalues.size()), asked) << "seed " << seed;
      EXPECT_LE(static_cast<index_t>(s.eigenvalues.size()), truth) << "seed " << seed;
    } catch (const hs::Error&) {  // B too close to singular
    }
  }
  EXPECT_GT(passed, solved * 3 / 4);
}

// An interval that ends just beyond copies of an eigenvalue, B nearly singular (down to 1e-13 of its
// diagonal): residuals below the tolerance leave values off by 1e-3 there, and a copy whose value
// lies outside of the interval is not one that was not asked for.
TYPED_TEST(CountsTyped, AnInaccurateCopyIsNotOutside) {
  using T = TypeParam;
  int solved = 0, passed = 0, off = 0;
  for (unsigned seed = 1; seed <= 200; ++seed) {
    Random r(9100 + seed);
    const double unit = 0x1p-8;
    const auto p = exact_pencil<T>(
        r, levels_and_huge(r, 40 + r.below(60), unit, 1 + 3 * r.below(2), 24 + r.below(10)), unit,
        6 + 2 * r.below(4), 2);
    const auto m = static_cast<int>(p.lam.size()) - 4;
    const int i = r.below(m), j = std::min(m - 1, i + r.below(12));
    auto cfg = config();
    cfg.target.mode = TargetMode::Interval;
    cfg.target.lower = p.lam[static_cast<std::size_t>(i)] - 0.5 * unit;
    cfg.target.upper =
        p.lam[static_cast<std::size_t>(j)] + unit * std::pow(10.0, -4.0 + 3.0 * r.real());
    ++solved;
    try {
      const auto s = hs::solve(p.a, &p.b, cfg);
      if (!s.report.success) continue;
      ++passed;
      const index_t asked = below(p.lam, cfg.target.upper) - below(p.lam, cfg.target.lower);
      EXPECT_GE(static_cast<index_t>(s.eigenvalues.size()), asked) << "seed " << seed;
      off += std::any_of(s.eigenvalues.begin(), s.eigenvalues.end(), [&](double l) {
        return l < cfg.target.lower || l > cfg.target.upper;
      });
    } catch (const hs::Error&) {  // B too close to singular
    }
  }
  EXPECT_GT(passed, 0);
  std::printf("solved %d passed %d with a value outside %d\n", solved, passed, off);
}

// Smallest / largest that end inside a large group of copies, one or two eigenvalues just outside
// it. The copies are cut off by counts taken when the group is met, after the ends of the windows
// were checked: a wrong one of these hid the eigenvalue outside, with success. Where the
// certificate says that all eigenvalues in a range count as equal, any of these may be returned.
TYPED_TEST(CountsTyped, CutsInsideAClusterAreChecked) {
  using T = TypeParam;
  const auto at = [](index_t i) { return static_cast<std::size_t>(i); };
  int succeeded = 0;
  // Random problems, and those of the first 2000 where a cut that was not checked hid one.
  std::vector<unsigned> seeds(80);
  std::iota(seeds.begin(), seeds.end(), 1u);
  for (unsigned seed : {1200, 1233, 1257, 1350, 1973}) seeds.push_back(seed);
  for (unsigned seed : seeds) {
    Random r(5000 + seed);
    const double unit = std::ldexp(1.0, -6 - r.below(7));
    const int n = 70 + r.below(130);
    const int huge = std::vector<int>{1, 4, 20}[at(r.below(3))];
    const int copies = 40 + r.below(n - huge - 45), outside = 1 + r.below(3) / 2;
    const double side = r.below(2) == 0 ? 1.0 : -1.0;  // smallest : largest
    const double level = unit * std::floor((2.0 + 58.0 * r.real()) / unit);
    std::vector<double> lam(at(copies), level);
    for (int i = 0; i < outside; ++i) {
      const double d = std::pow(10.0, -2.0 + 2.5 * r.real());
      lam.push_back(level - side * unit * std::ceil(d / unit));
    }
    for (int i = n - huge - copies - outside; i > 0; --i)
      lam.push_back(level + side * unit * std::ceil((0.5 + 39.5 * r.real()) / unit));
    const int exponent = 28 + r.below(9);
    for (int i = 0; i < huge; ++i)
      lam.push_back(side * std::floor(std::ldexp(0.3 + 0.7 * r.real(), exponent)));
    // One at a time: the order in which arguments are evaluated is up to the compiler.
    const int chain = 5 + 3 * r.below(3);
    const int big = 1 + r.below(3);
    const int spread = 3 * r.below(2);
    const auto p = exact_pencil<T>(r, lam, unit, chain, big, spread);
    auto cfg = config();
    if (r.below(3) == 0) cfg.tol = 1e-12;
    cfg.zero_filter_tol = -1.0;
    // The question is what is missing: with a B that is nearly singular and eigenvalues of up to
    // 2^36 a value that is proven to 1e-6 of its size is asked too much of many a problem.
    cfg.value_tol = 1e-3;
    cfg.target.mode = side > 0 ? TargetMode::Smallest : TargetMode::Largest;
    cfg.target.k = std::vector<index_t>{2, 3, 6, 10}[at(r.below(4))];
    try {
      const auto s = hs::solve(p.a, &p.b, cfg);
      if (!s.report.success) continue;
      ++succeeded;
      for (const double l : missing_before(p, s, level, side))
        ADD_FAILURE() << "seed " << seed << ": " << l << " is missing beside " << level;
    } catch (const hs::Error&) {  // B too close to singular
    }
  }
  // Enough for the test to mean something. The others are refused because of a value or a count (46
  // of 85 and 23 of 40 succeed for complex numbers): B is nearly singular beside huge eigenvalues.
  EXPECT_GT(succeeded, static_cast<int>(seeds.size()) * 2 / 5);
}

// The k nearest eigenvalues with a dense spectrum on one side of sigma and a sparse one on the
// other: the window of the first run ends in the sparse side long before the k-th distance. The
// values themselves are only as good as the tolerance allows beside eigenvalues of 2^40.
TYPED_TEST(CountsTyped, NearestKnowsBothSidesOfSigma) {
  using T = TypeParam;
  int succeeded = 0, solved = 0;
  // Random problems, and those of the first 18000 where one side of the window was too short.
  std::vector<unsigned> seeds(150);
  std::iota(seeds.begin(), seeds.end(), 1u);
  for (unsigned seed :
       {3998, 4933, 5545, 9042, 10654, 11636, 12340, 13943, 14061, 14338, 15573, 17339, 17973})
    seeds.push_back(seed);
  for (unsigned seed : seeds) {
    Random r(2000 + seed);
    const double unit = std::ldexp(1.0, -6 - r.below(5));
    const index_t n = 30 + r.below(90);
    const int huge = 1 + 3 * r.below(2);
    const double centre = 5.0 + 295.0 * r.real(), side = r.sign();
    const double dense = r.below(2) == 0 ? 0.05 : 0.3, sparse = r.below(2) == 0 ? 5.0 : 30.0;
    std::vector<double> lam;
    double near = 0.0, far = 0.0;
    for (index_t i = 0; i < n - huge; ++i) {
      double& d = r.below(3) == 0 ? far : near;
      d -= (&d == &far ? sparse : dense) * std::log(1.0 - r.real());
      lam.push_back(unit * std::floor((centre + (&d == &far ? side : -side) * d) / unit));
    }
    const double sigma =
        lam[static_cast<std::size_t>(r.below(static_cast<int>(lam.size())))] + r.real();
    for (int i = 0; i < huge; ++i)
      lam.push_back(std::floor(std::ldexp(0.3 + 0.7 * r.real(), 32 + r.below(8))));
    const auto p = exact_pencil<T>(r, lam, unit, 2 << r.below(3), 1 + r.below(2), 8 * r.below(2));
    auto cfg = config();
    if (r.below(3) == 0) cfg.tol = 1e-8;
    cfg.target.sigma = sigma;
    cfg.target.k = std::vector<index_t>{1, 2, 3, 5, 8, 12}[static_cast<std::size_t>(r.below(6))];
    ++solved;
    try {
      const auto s = hs::solve(p.a, &p.b, cfg);
      if (!s.report.success) continue;
      ++succeeded;
      ASSERT_EQ(static_cast<index_t>(s.eigenvalues.size()), cfg.target.k);
      double farthest = 0.0;
      for (double l : s.eigenvalues) farthest = std::max(farthest, std::abs(l - sigma));
      const auto nearer = std::count_if(p.lam.begin(), p.lam.end(), [&](double l) {
        return std::abs(l - sigma) < 0.98 * farthest - 0.2;
      });
      EXPECT_LT(nearer, cfg.target.k) << "seed " << seed << ": " << farthest;
    } catch (const hs::Error&) {
    }
  }
  EXPECT_GT(succeeded, solved * 9 / 10);
}

// sigma on a triple eigenvalue, k = 6: the run at sigma finds the three copies, and nothing useful
// for the others. The window around those holds hundreds of eigenvalues; a rerun must not be sent
// to find them all (712 applications).
TEST(Counts, SigmaOnAMultipleEigenvalue) {
  constexpr index_t m = 16, n = m * m * m;
  const cplx hop = -std::polar(1.0, 0.7 / static_cast<double>(m));
  std::vector<index_t> row, col;
  std::vector<cplx> val;
  const auto put = [&](index_t i, index_t j, cplx v) {
    row.push_back(i), col.push_back(j), val.push_back(v);
    if (i != j) row.push_back(j), col.push_back(i), val.push_back(std::conj(v));
  };
  for (index_t z = 0; z < m; ++z)
    for (index_t y = 0; y < m; ++y)
      for (index_t x = 0; x < m; ++x) {
        const index_t i = x + m * (y + m * z);
        put(i, i, 6.0);
        put(i, (x + 1) % m + m * (y + m * z), hop);
        put(i, x + m * ((y + 1) % m + m * z), hop);
        put(i, x + m * (y + m * ((z + 1) % m)), hop);
      }
  const auto a = hs::csr_from_coo<cplx>(n, n, row, col, val);
  const auto level = [](int q) {
    return 2.0 - 2.0 * std::cos((2.0 * M_PI * q + 0.7) / static_cast<double>(m));
  };
  std::vector<double> lam;
  for (int x = 0; x < m; ++x)
    for (int y = 0; y < m; ++y)
      for (int z = 0; z < m; ++z) lam.push_back(level(x) + level(y) + level(z));
  std::sort(lam.begin(), lam.end());
  auto cfg = config();
  cfg.target.sigma = 1.052488878920723;
  cfg.target.k = 6;
  const auto s = hs::solve<cplx>(a, nullptr, cfg);
  EXPECT_TRUE(s.report.success);
  EXPECT_LT(s.report.op_applies, 500);  // 200 to 360, depending on the processor
  const auto distance = [&](double p, double q) {
    return std::abs(p - cfg.target.sigma) < std::abs(q - cfg.target.sigma);
  };
  std::sort(lam.begin(), lam.end(), distance);
  ASSERT_LT(std::abs(lam[2] - cfg.target.sigma), 1e-12);
  ASSERT_GT(std::abs(lam[3] - cfg.target.sigma), 1e-3);
  ASSERT_EQ(s.eigenvalues.size(), 6u);
  for (std::size_t j = 0; j < 6; ++j)
    EXPECT_NEAR(std::abs(s.eigenvalues[j] - cfg.target.sigma), std::abs(lam[j] - cfg.target.sigma),
                1e-9);
}

/// max |X^H B X - I|.
template <class T>
double orthonormality_loss(const hs::DenseMatrix<T>& x, const hs::CsrMatrix<T>& b) {
  std::vector<T> bx(static_cast<std::size_t>(x.rows()));
  double loss = 0.0;
  for (index_t j = 0; j < x.cols(); ++j) {
    hs::spmv(b, x.col(j), bx.data());
    for (index_t i = 0; i <= j; ++i) {
      T sum(i == j ? -1.0 : 0.0);
      for (index_t r = 0; r < x.rows(); ++r)
        sum += hs::conj_if(x(r, i)) * bx[static_cast<std::size_t>(r)];
      loss = std::max(loss, std::abs(sum));
    }
  }
  return loss;
}

// With cond(B) of 1e8 and more, vectors can miss max |X^H B X - I| <= 1e-8 with every count right:
// neither the certificate passes then nor the solve.
TYPED_TEST(CountsTyped, SuccessMeansBOrthonormal) {
  using T = TypeParam;
  int refused = 0;
  // One in a hundred of such problems gets there: these do, as real or as complex ones.
  for (unsigned seed :
       {69, 313, 501, 525, 660, 710, 725, 755, 966, 969, 972, 1176, 1289, 1364, 1383}) {
    Random r(3000 + seed);
    const double unit = 0x1p-6;
    const index_t n = 40 + r.below(100);
    std::vector<double> lam;
    for (index_t i = 0; i < n; ++i)
      lam.push_back(unit * std::floor(std::pow(10.0, -1.0 + 4.0 * r.real()) / unit));
    if (seed % 3 != 0)
      for (int i = 0; i < 1 + 3 * r.below(2); ++i)
        lam[static_cast<std::size_t>(i)] = std::ldexp(1.0 + r.below(8), 30);
    const auto p = exact_pencil<T>(r, lam, unit, 9 + r.below(5), 3);
    auto cfg = config();
    const TargetMode modes[] = {TargetMode::Nearest, TargetMode::Smallest, TargetMode::Largest};
    cfg.target.mode = modes[r.below(3)];
    cfg.target.sigma = 100.0 * r.real();
    cfg.target.k = 5 + r.below(40);
    try {
      const auto s = hs::solve(p.a, &p.b, cfg);
      if (s.report.problem != hs::ProblemType::GeneralizedDefinite)
        continue;  // too ill-conditioned
      const double loss = orthonormality_loss(s.eigenvectors, p.b);
      if (s.report.success) {
        EXPECT_LE(loss, 1.3e-8) << "seed " << seed;
      }
      if (loss > 1.3e-8) {
        EXPECT_FALSE(s.report.certificate.passed) << "seed " << seed;
        ++refused;
      }
    } catch (const hs::Error&) {
    }
  }
  // How many get there depends on the rounding of the BLAS kernels, thus on the processor.
  if (refused == 0) GTEST_SKIP() << "no problem reaches such vectors on this processor";
}

// An interval, 1e-15 to 1e-9 of the scale wide, around an eigenvalue with many copies is solved a
// second time with wider steps if it fails. If that fails too, the report is the first one's.
TYPED_TEST(CountsTyped, AFailedSecondAttemptLeavesTheFirstReport) {
  using T = TypeParam;
  const hs::test::TempDir dir;
  int failed_twice = 0;
  // Which problems fail twice depends on the rounding of the BLAS kernels, thus on the processor.
  for (unsigned seed = 1; seed <= 400 || (failed_twice == 0 && seed <= 2000); ++seed) {
    Random r(4000 + seed);
    const double unit = 0x1p-8;
    const int exponent = 26 + r.below(11);
    const auto p =
        exact_pencil<T>(r, levels_and_huge(r, 30 + r.below(90), unit, 1 + 3 * r.below(2), exponent),
                        unit, 2 + 2 * r.below(4), 1 + r.below(3));
    const double width = std::ldexp(std::pow(10.0, -15.0 + 6.0 * r.real()), exponent);
    const double c = p.lam[static_cast<std::size_t>(r.below(static_cast<int>(p.lam.size()) - 4))];
    auto cfg = config();
    cfg.target.mode = TargetMode::Interval;
    cfg.target.lower = c - width * (r.below(2) == 0 ? 0.0 : r.real());
    cfg.target.upper = c + width * (r.below(2) == 0 ? 1e-3 : r.real());
    if (!(cfg.target.upper > cfg.target.lower)) continue;
    const std::string path = (dir.path() / "log").string();
    std::filesystem::remove(path);
    hs::Solution<T> s;
    try {
      hs::Logger log(0, path);
      s = hs::solve(p.a, &p.b, cfg, &log);
    } catch (const hs::Error&) {
      continue;
    }
    const auto& cert = s.report.certificate;
    if (cert.passed) {
      EXPECT_EQ(cert.count_inertia, below(p.lam, cert.upper) - below(p.lam, cert.lower)) << seed;
    }
    std::ifstream in(path);
    nlohmann::json first;
    bool again = false;
    for (std::string line; std::getline(in, line);) {
      const auto e = nlohmann::json::parse(line);
      if (e.value("event", "") == "certificate" && first.is_null()) first = e;
      again = again || (e.value("event", "") == "interval_by_scale" && !e.at("solved").get<bool>());
    }
    if (!again || first.is_null()) continue;
    ++failed_twice;
    EXPECT_FALSE(s.report.success);
    // A certificate that passes without a success states another window, where all is known.
    if (!cert.passed) {
      EXPECT_EQ(cert.lower, first.at("lower").get<double>()) << seed;
      EXPECT_EQ(cert.upper, first.at("upper").get<double>()) << seed;
      EXPECT_EQ(cert.count_found, first.at("count_found").get<index_t>()) << seed;
    }
    EXPECT_EQ(s.report.pairs.size(), s.eigenvalues.size()) << seed;
  }
  if (failed_twice == 0) GTEST_SKIP() << "no problem fails twice on this processor";
}

// An interval whose ends the verdict wants to know more closely than a count tells: the ends lie
// farther outside, and no count has to be made again. An eigenvalue just outside of the interval is
// not returned, one just inside is. The second interval leaves out a null space.
TYPED_TEST(CountsTyped, TheEndsOfAnIntervalLieBeyondTheErrorOfACount) {
  using T = TypeParam;
  const hs::test::TempDir dir;
  const double unit = 0x1p-20, upper = 50.0;
  for (const double lower : {40.0, 0x1p-10}) {
    int tested = 0, succeeded = 0;
    for (unsigned seed = 1; seed <= 20; ++seed) {
      auto cfg = config();
      cfg.target.mode = TargetMode::Interval;
      cfg.target.lower = lower;
      cfg.target.upper = upper;
      ExactPencil<T> p;
      double error = 0.0, open = 1.0;
      for (int exponent = 7; exponent <= 29 && !(error > open); ++exponent) {
        Random r(50000 + seed);
        std::vector<double> lam{lower - unit, lower + unit};
        for (int i = 0; i < 60; ++i)
          lam.push_back(unit * std::floor((1.0 + 80.0 * r.real()) / unit));
        for (int i = 0; i < 3; ++i) lam.push_back(std::ldexp(1.0 + r.below(3), exponent));
        if (lower < 1.0) lam.insert(lam.end(), 20, 0.0);
        p = exact_pencil<T>(r, lam, unit, 5, 1);
        hs::SolveReport rep;
        hs::driver::PhaseClock clock;
        hs::driver::Ctx c{cfg, nullptr, rep, clock};
        const hs::driver::Proofs& known = hs::driver::proofs(c, p.a, &p.b);
        error = known.errors(lower);
        open = std::max(1e-8 * lower, known.zero_unit);
      }
      if (!(error > open)) continue;
      ++tested;
      const std::string path = (dir.path() / "log").string();
      std::filesystem::remove(path);
      const auto s = [&] {
        hs::Logger log(0, path);
        return hs::solve(p.a, &p.b, cfg, &log);
      }();
      if (!s.report.success) continue;
      ++succeeded;
      EXPECT_LT(s.report.certificate.lower, lower) << seed;
      EXPECT_GE(s.report.certificate.lower, std::max(0.5 * lower, lower - 1e-3 * (upper - lower)))
          << seed;
      EXPECT_EQ(static_cast<index_t>(s.eigenvalues.size()),
                below(p.lam, upper) - below(p.lam, lower))
          << seed;
      EXPECT_GT(s.eigenvalues.front(), lower) << seed;
      std::ifstream in(path);
      for (std::string line; std::getline(in, line);) {
        const auto e = nlohmann::json::parse(line);
        EXPECT_FALSE(e.value("event", "") == "settle" && e.value("step", "") == "count") << line;
      }
    }
    EXPECT_GT(tested, 10) << lower;
    EXPECT_GT(succeeded, tested * 2 / 3) << lower;
  }
}

// The step that improves the pairs is kept where the bounds of their errors get small by it. Judged
// by residuals in the norm of diag(B)^-1 instead, it moved values from an error of 1e-8 to 3e-5 of
// their size where B is nearly singular.
TYPED_TEST(CountsTyped, APolishedValueIsRight) {
  using T = TypeParam;
  const hs::test::TempDir dir;
  int kept = 0, fired = 0;
  double worst = 0.0;
  for (unsigned seed = 1; seed <= 600; ++seed) {
    Random r(41000 + seed);
    const double unit = 0x1p-8;
    const auto p = exact_pencil<T>(
        r, levels_and_huge(r, 40 + r.below(80), unit, 1 + 3 * r.below(2), 16 + r.below(22)), unit,
        1 + r.below(9), 1 + r.below(2));
    const auto m = static_cast<int>(p.lam.size()) - 4;
    const int i = r.below(m), j = std::min(m - 1, i + r.below(12));
    auto cfg = config();
    if (r.below(2) == 0) {
      cfg.target.mode = TargetMode::Interval;
      cfg.target.lower = p.lam[static_cast<std::size_t>(i)] - 0.5 * unit;
      cfg.target.upper = p.lam[static_cast<std::size_t>(j)] + 0.5 * unit;
    } else {
      cfg.target.sigma = p.lam[static_cast<std::size_t>(i)] + 0.3 * unit;
      cfg.target.k = 1 + r.below(12);
      // Without a count nothing follows the step, also where a neighbour of the last pair is missing.
      if (r.below(3) > 0) cfg.certificate = hs::CertificateMode::Off;
    }
    const std::string file = (dir.path() / "log").string();
    std::filesystem::remove(file);
    bool polished = false;
    std::string steps;
    hs::Solution<T> s;
    try {
      hs::Logger log(0, file);
      s = hs::solve(p.a, &p.b, cfg, &log);
    } catch (const hs::Error&) {  // B too close to singular
    }
    std::ifstream in(file);
    for (std::string line; std::getline(in, line);) {
      const auto e = nlohmann::json::parse(line);
      const std::string event = e.value("event", "");
      if (event == "lanczos") polished = false;  // a rerun adds pairs of its own
      if (event != "polish") continue;
      ++fired;
      steps += line + "\n";
      polished = e.at("kept").template get<bool>();
      if (!polished) continue;
      // Kept only if the bounds of the new values are within value_tol (in units of 1e-7).
      EXPECT_LE(e.at("after").template get<double>(), 10.0) << "seed " << seed << '\n' << line;
      EXPECT_LT(e.at("after").template get<double>(), e.at("before").template get<double>());
    }
    if (!polished || !s.report.success) continue;
    ++kept;
    const double sigma = cfg.target.mode == TargetMode::Nearest ? std::abs(cfg.target.sigma) : 0.0;
    for (const double l : s.eigenvalues) {
      double error = std::numeric_limits<double>::infinity();
      for (const double e : p.lam) error = std::min(error, std::abs(l - e));
      worst = std::max(worst, error / std::max(std::abs(l), sigma));
      // At most 8e-9 on every kind of processor; 4e-7 with the values of the products in double
      // precision.
      EXPECT_LE(error, 1e-7 * std::max(std::abs(l), sigma))
          << "seed " << seed << ": " << l << ", " << s.report.verdict.b_bound_source << ' '
          << s.report.verdict.b_bound << ", " << s.report.verdict.statement << '\n'
          << steps;
    }
  }
  std::printf("tried %d kept %d worst %.2g\n", fired, kept, worst);
  EXPECT_GT(kept, 0);
}

TEST(DoubleDouble, KeepsWhatADoubleLoses) {
  using hs::linalg::DoubleDouble;
  const double a = 1.0 + 0x1p-40, b = 1.0 - 0x1p-40;
  // a b = 1 - 2^-80, and in doubles 1.
  const DoubleDouble left = DoubleDouble(a) * DoubleDouble(b) - DoubleDouble(1.0);
  EXPECT_EQ(hs::linalg::to_scalar(left), -0x1p-80);
  DoubleDouble sum(1e16);
  for (int i = 0; i < 1000; ++i) sum = sum + DoubleDouble(0.125);
  EXPECT_EQ(hs::linalg::to_scalar(sum - DoubleDouble(1e16)), 125.0);
}

// The same with three eigenvalues far away on that side, which are a window of their own: a wrong
// count between them and the group hid the eigenvalue that lies there.
TYPED_TEST(CountsTyped, NothingIsLeftOutBetweenTwoWindows) {
  using T = TypeParam;
  const auto at = [](index_t i) { return static_cast<std::size_t>(i); };
  int succeeded = 0;
  std::vector<unsigned> seeds(40);
  std::iota(seeds.begin(), seeds.end(), 1u);
  for (unsigned seed : seeds) {
    Random r(20000 + seed);
    const double unit = std::ldexp(1.0, -6 - r.below(7));
    const int n = 80 + r.below(120), huge = r.below(2) == 0 ? 4 : 20;
    const int copies = 40 + r.below(n - huge - 55);
    const double side = r.below(2) == 0 ? 1.0 : -1.0;  // smallest : largest
    const double level = unit * std::floor((2.0 + 58.0 * r.real()) / unit);
    std::vector<double> lam(at(copies), level);
    lam.push_back(level - side * unit * std::ceil(std::pow(10.0, -2.0 + 2.5 * r.real()) / unit));
    for (int i = 0; i < 3; ++i)
      lam.push_back(level - side * unit * std::ceil((100.0 + 50.0 * r.real()) / unit));
    while (static_cast<int>(lam.size()) < n - huge)
      lam.push_back(level + side * unit * std::ceil((0.5 + 39.5 * r.real()) / unit));
    const int exponent = 30 + r.below(7);
    for (int i = 0; i < huge; ++i)
      lam.push_back(side * std::floor(std::ldexp(0.3 + 0.7 * r.real(), exponent)));
    const int chain = 5 + 3 * r.below(3);
    const int big = 1 + r.below(3);
    const auto p = exact_pencil<T>(r, lam, unit, chain, big);
    auto cfg = config();
    cfg.zero_filter_tol = -1.0;
    cfg.value_tol = 1e-3;  // see CutsInsideAClusterAreChecked
    cfg.target.mode = side > 0 ? TargetMode::Smallest : TargetMode::Largest;
    cfg.target.k = 5 + r.below(6);
    try {
      const auto s = hs::solve(p.a, &p.b, cfg);
      if (!s.report.success) continue;
      ++succeeded;
      for (const double l : missing_before(p, s, level, side))
        ADD_FAILURE() << "seed " << seed << ": " << l << " is missing beside " << level;
    } catch (const hs::Error&) {  // B too close to singular
    }
  }
  // Enough for the test to mean something. The others are refused because of a value or a count (46
  // of 85 and 23 of 40 succeed for complex numbers): B is nearly singular beside huge eigenvalues.
  EXPECT_GT(succeeded, static_cast<int>(seeds.size()) * 2 / 5);
}

// Smallest with a zero band and one eigenvalue below it (largest: above): a wrong count at that end
// of the band makes it one of the zeros, and no window is left whose end would be checked.
TYPED_TEST(CountsTyped, NothingIsLeftOutBehindTheZeroBand) {
  using T = TypeParam;
  int succeeded = 0;
  std::vector<unsigned> seeds(40);
  std::iota(seeds.begin(), seeds.end(), 1u);
  for (unsigned seed : seeds) {
    Random r(30000 + seed);
    const double unit = 0x1p-10;
    const double side = r.below(2) == 0 ? 1.0 : -1.0;  // smallest : largest
    std::vector<double> lam(static_cast<std::size_t>(5 + r.below(40)), 0.0);
    lam.push_back(-side * unit * std::ceil(std::pow(10.0, -2.0 + 2.0 * r.real()) / unit));
    double level = 1e300;
    for (int i = 30 + r.below(60); i > 0; --i) {
      const double v = unit * std::ceil((0.5 + 59.5 * r.real()) / unit);
      level = std::min(level, v);
      lam.push_back(side * v);
    }
    const int exponent = 30 + r.below(7);
    for (int i = 0; i < 4; ++i)
      lam.push_back(side * std::floor(std::ldexp(0.3 + 0.7 * r.real(), exponent)));
    const int chain = 5 + 3 * r.below(3);
    const int big = 1 + r.below(3);
    const auto p = exact_pencil<T>(r, lam, unit, chain, big);
    auto cfg = config();
    cfg.zero_filter_tol = r.below(2) == 0 ? 1e-13 : 1e-12;
    cfg.target.mode = side > 0 ? TargetMode::Smallest : TargetMode::Largest;
    cfg.target.k = 2 + r.below(8);
    try {
      const auto s = hs::solve(p.a, &p.b, cfg);
      if (!s.report.success) continue;
      ++succeeded;
      for (const double l : missing_before(p, s, side * level, side))
        ADD_FAILURE() << "seed " << seed << ": " << l << " is missing";
    } catch (const hs::Error&) {  // B too close to singular
    }
  }
  EXPECT_GT(succeeded, static_cast<int>(seeds.size()) / 2);
}

// The first eigenvalues beyond the zero band are a large group of copies, away from the band: the
// window of the group begins in the gap, where the count is that of the zeros.
TYPED_TEST(CountsTyped, AGroupAwayFromTheZeroBand) {
  using T = TypeParam;
  struct Case {
    int zeros, copies, others;
    double level;
    index_t k;
  };
  for (const Case& c : {Case{60, 100, 300, 5.0, 5}, Case{4, 24, 60, 1.0, 2}}) {
    for (const int before : {0, 3}) {  // eigenvalues on the other side of the band
      for (const double side : {1.0, -1.0}) {
        std::vector<double> lam(static_cast<std::size_t>(c.zeros), 0.0);
        lam.insert(lam.end(), static_cast<std::size_t>(c.copies), side * c.level);
        for (int i = 0; i < c.others; ++i) lam.push_back(side * (c.level + 1.0 + 0.125 * i));
        for (int i = 0; i < before; ++i) lam.push_back(-side * (2.0 + i));
        const auto a = hs::test::prescribed_spectrum<T>(lam, 4, 11);
        auto cfg = config();
        cfg.zero_filter_tol = 1e-8;
        cfg.target.mode = side > 0 ? TargetMode::Smallest : TargetMode::Largest;
        cfg.target.k = c.k + before;
        const auto s = hs::solve<T>(a, nullptr, cfg);
        const std::string what = std::to_string(c.zeros) + " zeros, " + std::to_string(before) +
                                 " before, side " + std::to_string(side);
        EXPECT_TRUE(s.report.success) << what;
        EXPECT_TRUE(s.report.certificate.passed) << what;
        for (const auto& w : s.report.warnings)
          EXPECT_EQ(w.find("outside the windows"), std::string::npos) << what << ": " << w;
        ASSERT_EQ(static_cast<index_t>(s.eigenvalues.size()), cfg.target.k) << what;
        int copies = 0;
        for (const double l : s.eigenvalues) copies += std::abs(l - side * c.level) < 1e-8;
        EXPECT_EQ(copies, static_cast<int>(c.k)) << what;
      }
    }
  }
}

}  // namespace
