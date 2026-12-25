// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// The Hermitian L D L^H of a complex K (ComplexForm::Hermitian; zmumps patched with
// patches/mumps-5.8.2-hermitian.patch, src/factor/complex_form.hpp). Two things can go wrong
// silently and are what these tests are about: a conjugation missing on some path (the inertia of a
// complex symmetric or half-conjugated matrix, solutions of another system), and a MUMPS without
// the patch. Every inertia is compared with dense eigenvalues, every solve with K itself; the
// matrices reach 2x2 pivots, delayed pivots, null pivots, the fronts under and above the L0-OpenMP
// layer, the inner and outer block sizes, and out-of-core panels.
#include <gtest/gtest.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "factor/complex_form.hpp"
#include "factor/mumps_api.hpp"
#include "factor/mumps_factorization.hpp"
#include "hsolve/error.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/sparse.hpp"
#include "linalg/dense_ops.hpp"
#include "support/fixtures.hpp"

#ifndef HSOLVE_MUMPS_ROOT
#define HSOLVE_MUMPS_ROOT ""
#endif

namespace {

using hs::ComplexForm;
using hs::cplx;
using hs::CsrMatrix;
using hs::FactorOptions;
using hs::FactorPrecision;
using hs::index_t;
using hs::Inertia;
using hs::ShiftedPencil;
using Hermitian = hs::mumps::MumpsFactorization<cplx, cplx>;

FactorOptions options(ComplexForm form, int threads = 2, int ordering = 0) {
  FactorOptions o;
  o.complex_form = form;
  o.threads = threads;
  o.ordering = ordering;
  o.deterministic = false;  // the L0-OpenMP layer, as in a default solve
  return o;
}

// Tests of the form itself need a MUMPS that has it (HS_MUMPS=env links one that does not; the
// Probe tests check that a build with the patch never skips).
class HermitianForm : public ::testing::Test {
 protected:
  void SetUp() override {
    if (!hs::mumps::hermitian_probe().ok) GTEST_SKIP() << hs::mumps::hermitian_probe().reason;
  }
};

index_t below(const std::vector<double>& w, double s) {
  return std::lower_bound(w.begin(), w.end(), s) - w.begin();
}

// Largest ||K x - b|| / (||K||_1 ||x||) over nrhs random right-hand sides (leading dimension n +
// 3).
double backward_error(hs::SparseFactorization<cplx>& f, const CsrMatrix<cplx>& k, index_t nrhs,
                      std::uint64_t seed) {
  const index_t n = k.nrows, ld = n + 3;
  std::vector<cplx> b(static_cast<std::size_t>(ld * nrhs), cplx(0));
  for (index_t j = 0; j < nrhs; ++j) hs::linalg::fill_random(b.data() + j * ld, n, seed, j);
  std::vector<cplx> x = b, r(static_cast<std::size_t>(n));
  f.solve(x.data(), nrhs, ld);
  double worst = 0.0;
  for (index_t j = 0; j < nrhs; ++j) {
    hs::spmv(k, x.data() + j * ld, r.data());
    for (index_t i = 0; i < n; ++i) r[i] -= b[i + j * ld];
    worst = std::max(worst, hs::linalg::norm2(n, r.data()) /
                                (hs::norm_one(k) * hs::linalg::norm2(n, x.data() + j * ld)));
  }
  return worst;
}

// Sparse Hermitian matrix on an nx x ny grid (5-point couplings, each a random complex number) plus
// `dense` mutually coupled vertices; every zero_every-th diagonal entry is zero (0: none), the
// others are random of both signs.
CsrMatrix<cplx> grid_matrix(index_t nx, index_t ny, index_t dense, int zero_every,
                            std::uint64_t seed) {
  std::mt19937_64 g(seed);
  std::normal_distribution<double> z;
  std::vector<index_t> r, c;
  std::vector<cplx> v;
  auto add = [&](index_t i, index_t j, cplx x) {
    r.push_back(i), c.push_back(j), v.push_back(x);
    if (i != j) r.push_back(j), c.push_back(i), v.push_back(std::conj(x));
  };
  auto draw = [&] {
    const double re = z(g), im = z(g);
    return cplx(re, im);
  };
  const index_t n = nx * ny + dense;
  for (index_t i = 0; i < n; ++i)
    add(i, i, zero_every > 0 && i % zero_every == 0 ? 0.0 : 2.0 * z(g));
  for (index_t y = 0; y < ny; ++y)
    for (index_t x = 0; x < nx; ++x) {
      const index_t i = x + nx * y;
      if (x + 1 < nx) add(i, i + 1, draw());
      if (y + 1 < ny) add(i, i + nx, draw());
    }
  for (index_t i = nx * ny; i < n; ++i) {
    for (index_t j = i + 1; j < n; ++j) add(i, j, draw());
    add((i * 37) % std::max<index_t>(1, nx * ny), i, draw());
  }
  return hs::csr_from_coo(n, n, r, c, v, false);
}

// Middles of `count` spectral gaps spread over the ascending spectrum w.
std::vector<double> gap_shifts(const std::vector<double>& w, int count) {
  std::vector<double> s;
  const auto n = static_cast<index_t>(w.size());
  for (int t = 1; t <= count; ++t)
    for (index_t k = std::max<index_t>(1, n * t / (count + 1)); k < n; ++k)
      if (w[k] - w[k - 1] > 1e-6 * (w.back() - w.front())) {
        s.push_back(0.5 * (w[k - 1] + w[k]));
        break;
      }
  return s;
}

// Factorizes A - s B at shifts in gaps, compares the inertia with the dense spectrum and solves.
void expect_exact(const CsrMatrix<cplx>& a, const CsrMatrix<cplx>* b, const FactorOptions& o,
                  int shifts, const hs::mumps::MumpsControlOverrides& overrides = {},
                  double solve_tol = 1e-13) {
  const auto w = hs::test::dense_eigenvalues(a, b);
  const index_t n = a.nrows;
  const ShiftedPencil<cplx> pencil(a, b);
  Hermitian f(o);
  f.set_control_overrides(overrides);
  std::vector<double> at = gap_shifts(w, shifts);
  at.push_back(w.front() - 1.0);
  at.push_back(w.back() + 1.0);
  f.analyze(pencil, 1.0, -at[0]);
  for (const double s : at) {
    SCOPED_TRACE("shift " + std::to_string(s));
    ASSERT_TRUE(f.factorize(1.0, -s));
    const Inertia in = f.inertia();
    EXPECT_TRUE(in.valid);
    EXPECT_EQ(in.neg, below(w, s));
    EXPECT_EQ(in.zero, 0);
    EXPECT_EQ(in.pos, n - below(w, s));
    const auto k = pencil.assemble_full(1.0, -s);
    EXPECT_LE(backward_error(f, k, 1, 3), solve_tol);
    EXPECT_LE(backward_error(f, k, 5, 4), solve_tol);
  }
}

// ---------------------------------------------------------------------------------- the probe

TEST(HermitianProbe, ALibraryWithThePatchPasses) {
  const auto& p = hs::mumps::hermitian_probe();
  EXPECT_EQ(p.ok, p.reason.empty()) << p.reason;
  // The two of order 2 alone have one front, no delayed pivots and no coupling between fronts.
  EXPECT_EQ(p.systems == 3, p.ok);
  const std::string root = HSOLVE_MUMPS_ROOT;
  std::ifstream info(root + "/BUILD-INFO.txt");
  std::stringstream text;
  text << info.rdbuf();
  if (!root.empty() && text.str().find("hermitian.patch") != std::string::npos) {
    EXPECT_TRUE(p.ok) << p.reason;  // every other test of this file would be skipped
  }
}

// KEEP(457) = 0 is what an unpatched library does with the entry: complex-symmetric L D L^T, no
// error, no negative pivot reported.
TEST(HermitianProbe, AComplexSymmetricFactorizationFails) {
  const auto p = hs::mumps::probe_hermitian(0);
  EXPECT_FALSE(p.ok);
  EXPECT_EQ(p.systems, 0);
  EXPECT_NE(p.reason.find("negative pivots"), std::string::npos) << p.reason;
}

// ------------------------------------------------------------------------- choice of the form

TEST(ComplexFormChoice, TheEmbeddingServesWhatThePatchDoesNotCover) {
  const auto a = grid_matrix(6, 5, 0, 3, 1);
  const ShiftedPencil<cplx> pencil(a, nullptr);
  const bool available = hs::mumps::hermitian_probe().ok;
  auto form_of = [&](auto edit) {
    FactorOptions o;
    edit(o);
    auto f = hs::make_mumps_factorization<cplx>(o);
    EXPECT_EQ(f->stats().complex_form, hs::resolved_complex_form<cplx>(o));
    EXPECT_EQ(f->stats().complex_form == ComplexForm::RealEmbedding,
              !f->stats().complex_form_reason.empty());
    f->analyze(pencil, 1.0, 0.1);
    EXPECT_TRUE(f->factorize(1.0, 0.1));
    EXPECT_EQ(static_cast<index_t>(f->pivot_order().size()),
              f->stats().complex_form == ComplexForm::Hermitian ? a.nrows : 2 * a.nrows);
    return f->stats().complex_form;
  };
  const ComplexForm best = available ? ComplexForm::Hermitian : ComplexForm::RealEmbedding;
  EXPECT_EQ(form_of([](FactorOptions&) {}), best);
  EXPECT_EQ(form_of([](FactorOptions& o) { o.out_of_core = true; }), best);
  EXPECT_EQ(form_of([](FactorOptions& o) { o.precision = FactorPrecision::Single; }),
            ComplexForm::RealEmbedding);
  EXPECT_EQ(form_of([](FactorOptions& o) { o.blr = true; }), ComplexForm::RealEmbedding);
  EXPECT_EQ(form_of([](FactorOptions& o) { o.blr_estimates = true; }), ComplexForm::RealEmbedding);
  EXPECT_EQ(form_of([](FactorOptions& o) { o.complex_form = ComplexForm::RealEmbedding; }),
            ComplexForm::RealEmbedding);
  // Asked for where it does not exist: an error, never another matrix.
  auto refused = [](auto edit) {
    FactorOptions o;
    o.complex_form = ComplexForm::Hermitian;
    edit(o);
    try {
      hs::make_mumps_factorization<cplx>(o);
    } catch (const hs::Error& e) {
      return e.code() == hs::Error::Code::Unsupported;
    }
    return false;
  };
  EXPECT_TRUE(refused([](FactorOptions& o) { o.precision = FactorPrecision::Single; }));
  EXPECT_TRUE(refused([](FactorOptions& o) { o.blr = true; }));
  EXPECT_EQ(refused([](FactorOptions&) {}), !available);
  // Real matrices have no such choice.
  EXPECT_EQ(hs::make_mumps_factorization<double>()->stats().complex_form, ComplexForm::Auto);
  EXPECT_EQ(hs::resolved_complex_form<double>(), ComplexForm::Auto);
}

// The patched drivers refuse what the patch does not convert (INFO -800) instead of returning the
// numbers of a half-converted path.
TEST_F(HermitianForm, UncoveredMumpsFeaturesAreRefused) {
  const auto a = grid_matrix(6, 5, 0, 3, 1);
  const ShiftedPencil<cplx> pencil(a, nullptr);
  auto info = [&](const hs::mumps::MumpsControlOverrides& o, bool solve) {
    Hermitian f(options(ComplexForm::Auto));
    f.set_control_overrides(o);
    try {
      f.analyze(pencil, 1.0, 0.1);
      if (f.factorize(1.0, 0.1) && solve) backward_error(f, a, 1, 1);
    } catch (const hs::Error&) {
    }
    return f.stats().last_info1;
  };
  EXPECT_EQ(info({}, true), 0);
  EXPECT_EQ(info({{{35, 2}}, {}, {}}, false), -800) << "BLR";
  EXPECT_EQ(info({{{33, 1}}, {}, {}}, false), -800) << "determinant";
  EXPECT_EQ(info({{{10, 2}}, {}, {}}, true), -800) << "iterative refinement";
  EXPECT_EQ(info({{{11, 1}}, {}, {}}, true), -800) << "error analysis";
}

// ------------------------------------------------------------------------------- tiny and dense

TEST_F(HermitianForm, OrdersOneTwoThree) {
  auto dense = [](index_t n, std::vector<cplx> upper) {
    hs::DenseMatrix<cplx> d(n, n);
    std::size_t k = 0;
    for (index_t i = 0; i < n; ++i)
      for (index_t j = i; j < n; ++j) {
        d(i, j) = upper[k];
        d(j, i) = std::conj(upper[k++]);
      }
    return hs::test::from_dense(d);
  };
  const cplx i(0.0, 1.0);
  const std::vector<CsrMatrix<cplx>> cases = {
      dense(1, {3.0}),
      dense(1, {-3.0}),
      dense(2, {1.0, 2.0 * i, 1.0}),        // -1, 3; as a symmetric matrix det = 5
      dense(2, {0.0, 1.0 + 2.0 * i, 0.0}),  // a 2x2 pivot
      dense(2, {0.0, i, 5.0}),
      dense(2, {-4.0, 1.0 - i, -4.0}),
      dense(3, {0.0, i, 1.0, 0.0, 2.0 - i, 0.0}),  // zero diagonal, odd order
      dense(3, {1.0, 3.0 * i, -2.0 + i, 0.0, 1.0 + i, -1.0})};
  for (std::size_t c = 0; c < cases.size(); ++c)
    for (const int ordering : {0, 5}) {
      SCOPED_TRACE("case " + std::to_string(c) + ", ordering " + std::to_string(ordering));
      const auto w = hs::test::dense_eigenvalues<cplx>(cases[c], nullptr);
      const ShiftedPencil<cplx> pencil(cases[c], nullptr);
      Hermitian f(options(ComplexForm::Auto, 1, ordering));
      f.analyze(pencil, 1.0, 0.0);
      ASSERT_TRUE(f.factorize(1.0, 0.0));
      EXPECT_EQ(f.inertia().neg, below(w, 0.0));
      constexpr double kRoundoff = 16 * std::numeric_limits<double>::epsilon();
      EXPECT_LE(backward_error(f, cases[c], 1, 5), kRoundoff);
      EXPECT_LE(backward_error(f, cases[c], 3, 6), kRoundoff);
    }
}

TEST_F(HermitianForm, RandomPencilsHaveTheInertiaOfTheirSpectrum) {
  std::uint64_t seed = 100;
  for (const index_t n : {2, 3, 4, 7, 13, 40, 90})
    for (const double density : {0.05, 0.3, 1.0}) {
      SCOPED_TRACE("n " + std::to_string(n) + ", density " + std::to_string(density));
      const auto a = hs::test::random_hermitian<cplx>(n, density, ++seed);
      const auto b = hs::test::random_hpd<cplx>(n, density, ++seed);
      expect_exact(a, nullptr, options(ComplexForm::Auto), 5);
      expect_exact(a, &b, options(ComplexForm::Auto), 5);
    }
}

// ------------------------------------------------------------------------ 2x2 and delayed pivots

TEST_F(HermitianForm, ZeroDiagonalsWithEveryOrderingAndThreadCount) {
  const auto a = grid_matrix(17, 19, 0, 2, 7);
  const auto b = hs::test::random_hpd<cplx>(a.nrows, 0.01, 8);
  index_t delayed = 0;
  for (const int ordering : {0, 2, 3, 4, 5, 6, 7, hs::kOrderingNestedDissection})
    for (const int threads : {1, 4, 16}) {
      SCOPED_TRACE("ordering " + std::to_string(ordering) + ", threads " + std::to_string(threads));
      const FactorOptions o = options(ComplexForm::Auto, threads, ordering);
      expect_exact(a, nullptr, o, 3);
      expect_exact(a, &b, o, 2);
      const ShiftedPencil<cplx> pencil(a, nullptr);
      Hermitian f(o);
      f.analyze(pencil, 1.0, 0.0);
      static_cast<void>(f.factorize(1.0, 0.0));
      delayed += f.stats().delayed_pivots;
    }
  EXPECT_GT(delayed, 0)
      << "no factorization delayed a pivot: the assembly of delayed columns is untested";
}

// A trailing dense block of 700 vertices makes a root front far above the L0 layer, wider than two
// outer panels, below which the grid's small fronts run under L0.
TEST_F(HermitianForm, ALargeFrontAboveTheL0Layer) {
  const auto a = grid_matrix(23, 21, 700, 3, 9);
  for (const int threads : {1, 4, 16}) {
    SCOPED_TRACE("threads " + std::to_string(threads));
    expect_exact(a, nullptr, options(ComplexForm::Auto, threads), 3);
  }
  FactorOptions node_level = options(ComplexForm::Auto, 4);
  node_level.deterministic = true;  // no L0 layer
  expect_exact(a, nullptr, node_level, 2);
}

// The same with block sizes so small that every front goes through several outer panels, inner
// panels, triangle stripes and contribution-block stripes (mumps_api.hpp; KEEP(4..8) inner panels
// and stripes, KEEP(218), KEEP(57/58), KEEP(420), KEEP(498/499)).
TEST_F(HermitianForm, EveryBlockedUpdate) {
  const auto a = grid_matrix(19, 17, 90, 2, 10);
  hs::mumps::MumpsControlOverrides small;
  small.keep = {{420, 12}, {498, 12}, {58, 9}, {57, 18}, {499, 5}, {4, 4},
                {5, 4},    {6, 4},    {7, 6},  {8, 5},   {218, 7}};
  for (const int threads : {1, 4}) {
    SCOPED_TRACE("threads " + std::to_string(threads));
    expect_exact(a, nullptr, options(ComplexForm::Auto, threads), 4, small);
    expect_exact(a, nullptr, options(ComplexForm::Auto, threads, 5), 4, small);
  }
}

// A 2x2 pivot may be definite: |k11| below the threshold against |k12|, |k22| so large that the
// determinant is positive. It counts for two eigenvalues of the sign of its diagonal, or for none.
// Without scaling (which would make a 1x1 pivot of k11), in both orders and inside a larger front.
TEST_F(HermitianForm, DefinitePivotsOfOrderTwo) {
  FactorOptions o = options(ComplexForm::Auto);
  o.scaling = 0;
  for (const bool large_first : {false, true})
    for (const double sign : {1.0, -1.0})
      for (const index_t pairs : {1, 40}) {
        SCOPED_TRACE(std::to_string(pairs) + " pairs, sign " + std::to_string(sign) +
                     ", large first " + std::to_string(large_first));
        const index_t n = 2 * pairs;
        std::vector<index_t> r, c;
        std::vector<cplx> v;
        for (index_t i = 0; i < pairs; ++i) {
          const index_t small = 2 * i + (large_first ? 1 : 0),
                        large = 2 * i + (large_first ? 0 : 1);
          r.push_back(small), c.push_back(small), v.push_back(0.005 * sign);
          r.push_back(large), c.push_back(large), v.push_back(1000.0 * sign);
          r.push_back(small), c.push_back(large), v.push_back(cplx(0.6, 0.8));
          r.push_back(large), c.push_back(small), v.push_back(cplx(0.6, -0.8));
          for (index_t j = 0; j < 2 * i; ++j)  // one front, too weak to change a sign
            for (const index_t k : {2 * i, 2 * i + 1}) {
              r.push_back(k), c.push_back(j), v.push_back(cplx(0.0, 1e-6));
              r.push_back(j), c.push_back(k), v.push_back(cplx(0.0, -1e-6));
            }
        }
        const auto k = hs::csr_from_coo(n, n, r, c, v, false);
        const ShiftedPencil<cplx> pencil(k, nullptr);
        Hermitian f(o);
        f.analyze(pencil, 1.0, 0.0);
        ASSERT_TRUE(f.factorize(1.0, 0.0));
        EXPECT_EQ(f.inertia().neg, sign < 0.0 ? n : 0);
        EXPECT_LE(backward_error(f, k, 3, 37), 1e-13);
      }
}

// The pivot threshold compares moduli: entries with |Re| close to |Im| (where Re^2 - Im^2 is a
// thousandth of |z|^2) against small diagonals. Taking them for small lets the factors grow.
TEST_F(HermitianForm, PivotThresholdUsesTheModulus) {
  const index_t n = 150;
  std::mt19937_64 g(43);
  std::uniform_real_distribution<double> u(0.5, 1.0);
  std::vector<index_t> r, c;
  std::vector<cplx> v;
  for (index_t i = 0; i < n; ++i) {
    r.push_back(i), c.push_back(i), v.push_back(1e-5 * u(g));
    for (index_t j = i + 1; j < n; ++j) {
      const double m = u(g) * (g() % 2 == 0 ? 1.0 : -1.0);
      r.push_back(i), c.push_back(j), v.push_back(m * cplx(1.0 + 1e-7, 1.0));
      r.push_back(j), c.push_back(i), v.push_back(m * cplx(1.0 + 1e-7, -1.0));
    }
  }
  const auto k = hs::csr_from_coo(n, n, r, c, v, false);
  const ShiftedPencil<cplx> pencil(k, nullptr);
  Hermitian f(options(ComplexForm::Auto));
  f.analyze(pencil, 1.0, 0.0);
  ASSERT_TRUE(f.factorize(1.0, 0.0));
  EXPECT_EQ(f.inertia().neg, below(hs::test::dense_eigenvalues<cplx>(k, nullptr), 0.0));
  EXPECT_LE(backward_error(f, k, 3, 44), 1e-14);
}

// Branches of the patched routines behind MUMPS controls that hsolve leaves at their defaults: the
// arrowhead routine of runs with several processes (KEEP(399) = 1), the restricted pivot searches
// (KEEP(468)), no threshold pivoting (CNTL(1) = 0) and static pivoting (CNTL(4), small enough never
// to change a pivot). The matrix is diagonally dominant and indefinite, so no pivot order is
// unstable - except for static pivoting, which needs fronts without an acceptable pivot.
TEST_F(HermitianForm, ControlsLeftAtTheirDefaults) {
  auto dominant = grid_matrix(23, 21, 200, 0, 23);
  for (index_t i = 0; i < dominant.nrows; ++i) {
    double off = 0.0;
    for (index_t p = dominant.rowptr[i]; p < dominant.rowptr[i + 1]; ++p)
      if (dominant.colind[p] != i) off += std::abs(dominant.values[p]);
    for (index_t p = dominant.rowptr[i]; p < dominant.rowptr[i + 1]; ++p)
      if (dominant.colind[p] == i) dominant.values[p] = (i % 3 == 0 ? -1.0 : 1.0) * (1.0 + off);
  }
  const ShiftedPencil<cplx> pencil(dominant, nullptr);
  const std::vector<std::pair<const char*, hs::mumps::MumpsControlOverrides>> cases = {
      {"KEEP(399) = 1", {{}, {{399, 1}}, {}}},
      {"KEEP(468) = 0", {{}, {{468, 0}}, {}}},
      {"KEEP(468) = 1", {{}, {{468, 1}}, {}}},
      {"KEEP(468) = 2", {{}, {{468, 2}}, {}}},
      {"CNTL(1) = 0", {{}, {}, {{1, 0.0}}}},
      {"CNTL(1) = 0, narrow panels",
       {{}, {{420, 12}, {498, 12}, {4, 4}, {5, 4}, {6, 4}}, {{1, 0.0}}}}};
  for (const auto& [name, overrides] : cases)
    for (const int threads : {1, 4}) {
      SCOPED_TRACE(std::string(name) + ", threads " + std::to_string(threads));
      Hermitian f(options(ComplexForm::Auto, threads));
      f.set_control_overrides(overrides);
      f.analyze(pencil, 1.0, 0.0);
      ASSERT_TRUE(f.factorize(1.0, 0.0));
      EXPECT_EQ(f.inertia().neg, (dominant.nrows + 2) / 3);
      EXPECT_LE(backward_error(f, dominant, 1, 24), 1e-13);
      EXPECT_LE(backward_error(f, dominant, 5, 25), 1e-13);
    }

  // Strongly coupled pairs (2i, 2i + 1), 50 against 0.2 on the diagonal and less than 50 in the
  // rest of the row: 2x2 pivots also in the restricted searches, and one negative eigenvalue per
  // pair. (No zero diagonals: KEEP(468) = 1 does not see a partner outside the fully summed part
  // and would take such a row for a null pivot.)
  auto pairs = grid_matrix(24, 20, 200, 0, 28);
  for (index_t i = 0; i < pairs.nrows; ++i) {
    double off = 0.0;
    for (index_t p = pairs.rowptr[i]; p < pairs.rowptr[i + 1]; ++p) {
      const index_t j = pairs.colind[p];
      pairs.values[p] *= 0.05;
      if (j == i) pairs.values[p] = 0.2;
      if ((i ^ 1) != j) off += std::abs(pairs.values[p]);
    }
    ASSERT_LT(off, 50.0);
    for (index_t p = pairs.rowptr[i]; p < pairs.rowptr[i + 1]; ++p)
      if ((i ^ 1) == pairs.colind[p]) pairs.values[p] = std::polar(50.0, i % 2 == 0 ? 0.7 : -0.7);
  }
  const ShiftedPencil<cplx> paired(pairs, nullptr);
  for (const int option : {1, 2}) {
    SCOPED_TRACE("pairs, KEEP(468) = " + std::to_string(option));
    Hermitian f(options(ComplexForm::Auto));
    f.set_control_overrides({{}, {{468, option}}, {}});
    f.analyze(paired, 1.0, 0.0);
    ASSERT_TRUE(f.factorize(1.0, 0.0));
    EXPECT_EQ(f.inertia().neg, pairs.nrows / 2);
    EXPECT_LE(backward_error(f, pairs, 1, 29), 1e-10);
    EXPECT_LE(backward_error(f, pairs, 5, 30), 1e-10);
  }
  // KEEP(468) = 1 delays a row only when it vanishes within the front; the columns the father gets
  // are then updated late, from D L^H of the 1x1 and 2x2 pivots. Exact small integers without
  // scaling: leaves (p, q, r, k) with a 1x1 pivot p, a 2x2 pivot (q, r) with zero diagonals and a
  // row k that is zero after both, in all 24 orders, each coupled to 12 rows of a dense root.
  // (Exact, because the restricted search would take a row of rounding errors for a pivot.)
  constexpr index_t kRoot = 200, kLeaves = 48;
  std::mt19937 g(41);
  auto integer = [&](int most) {
    return static_cast<double>(static_cast<int>(g() % (2 * most + 1)) - most);
  };
  auto gaussian = [&](int most) {
    const double re = integer(most), im = integer(most);
    return cplx(re, im);
  };
  std::vector<index_t> rows, cols;
  std::vector<cplx> values;
  auto add = [&](index_t i, index_t j, cplx x) {
    rows.push_back(i), cols.push_back(j), values.push_back(x);
    if (i != j) rows.push_back(j), cols.push_back(i), values.push_back(std::conj(x));
  };
  std::array<index_t, 4> at = {0, 1, 2, 3};
  for (index_t leaf = 0; leaf < kLeaves; ++leaf, std::next_permutation(at.begin(), at.end())) {
    const auto [p, q, r, k] = at;
    const index_t base = 4 * leaf;
    add(base + p, base + p, 4.0);
    add(base + q, base + r, cplx(0.0, 2.0));  // exact inverse
    add(base + k, base + p, cplx(2.0, 4.0));
    add(base + k, base + k, 5.0);  // |2 + 4i|^2 / 4
    add(base + k, base + q, cplx(1.0, -3.0));
    for (index_t i = 0; i < 4; ++i)
      for (index_t c = 0; c < 12; ++c)
        add(base + i, 4 * kLeaves + (17 * leaf + c) % kRoot, gaussian(3));
  }
  for (index_t i = 0; i < kRoot; ++i)
    for (index_t j = i; j < kRoot; ++j)
      add(4 * kLeaves + i, 4 * kLeaves + j, i == j ? cplx(integer(9)) : gaussian(9));
  const index_t order = 4 * kLeaves + kRoot;
  const auto exact = hs::csr_from_coo(order, order, rows, cols, values, false);
  const auto exact_negative = below(hs::test::dense_eigenvalues<cplx>(exact, nullptr), 0.0);
  const ShiftedPencil<cplx> vanishing(exact, nullptr);
  FactorOptions unscaled = options(ComplexForm::Auto);
  unscaled.scaling = 0;
  for (const int option : {1, 3}) {
    SCOPED_TRACE("vanishing rows, KEEP(468) = " + std::to_string(option));
    Hermitian f(unscaled);
    f.set_null_pivot_detection(false);
    f.set_control_overrides({{}, {{468, option}}, {}});
    f.analyze(vanishing, 1.0, 0.0);
    ASSERT_TRUE(f.factorize(1.0, 0.0));
    EXPECT_EQ(f.stats().delayed_pivots, kLeaves);
    EXPECT_EQ(f.inertia().neg, exact_negative);
    EXPECT_LE(backward_error(f, exact, 1, 31), 1e-10);
    EXPECT_LE(backward_error(f, exact, 5, 32), 1e-10);
  }

  const auto a = grid_matrix(23, 21, 60, 0, 26);
  const auto w = hs::test::dense_eigenvalues<cplx>(a, nullptr);
  const ShiftedPencil<cplx> general(a, nullptr);
  Hermitian f(options(ComplexForm::Auto));
  f.set_null_pivot_detection(false);
  f.set_control_overrides({{}, {}, {{1, 0.5}, {4, 1e-30}}});
  f.analyze(general, 1.0, 0.0);
  ASSERT_TRUE(f.factorize(1.0, 0.0));
  EXPECT_EQ(f.stats().delayed_pivots, 0) << "static pivoting takes the pivots it cannot delay";
  EXPECT_EQ(f.inertia().neg, below(w, 0.0));
  EXPECT_LE(backward_error(f, a, 2, 27), 1e-8);
}

// ------------------------------------------------------------------------- near and at eigenvalues

// Shifts at a relative distance of 1e-7 from an eigenvalue on either side: the counts differ by
// one.
TEST_F(HermitianForm, NearSingularShiftsAreCountedOnTheRightSide) {
  const auto a = grid_matrix(15, 14, 0, 4, 11);
  const auto w = hs::test::dense_eigenvalues<cplx>(a, nullptr);
  const double scale = std::max(std::abs(w.front()), std::abs(w.back()));
  const ShiftedPencil<cplx> pencil(a, nullptr);
  Hermitian f(options(ComplexForm::Auto));
  f.set_null_pivot_detection(false);  // counted, not flagged
  f.analyze(pencil, 1.0, 0.0);
  int tested = 0;
  for (index_t k = 5; k + 1 < a.nrows; k += 23) {
    const double d = 1e-7 * scale;
    if (w[k] - w[k - 1] < 10 * d || w[k + 1] - w[k] < 10 * d) continue;
    ASSERT_TRUE(f.factorize(1.0, -(w[k] - d)));
    EXPECT_EQ(f.inertia().neg, k);
    ASSERT_TRUE(f.factorize(1.0, -(w[k] + d)));
    EXPECT_EQ(f.inertia().neg, k + 1);
    ++tested;
  }
  EXPECT_GE(tested, 5);
}

// Exactly singular matrices: `copies` decoupled grids with random phases that a gauge transform
// removes, so that each has the null vector of the graph Laplacian. Same verdict as the embedding.
TEST_F(HermitianForm, NullPivotsAreFlaggedAsInTheEmbedding) {
  std::mt19937_64 g(12);
  std::uniform_real_distribution<double> angle(0.0, 6.283185307179586);
  for (const index_t copies : {1, 2, 5}) {
    SCOPED_TRACE("copies " + std::to_string(copies));
    const index_t nx = 13, ny = 11, m = nx * ny;
    std::vector<index_t> r, c;
    std::vector<cplx> v;
    std::vector<double> gauge(static_cast<std::size_t>(copies * m));
    for (double& t : gauge) t = angle(g);
    auto edge = [&](index_t i, index_t j) {
      const cplx x = -std::polar(1.0, gauge[i] - gauge[j]);
      r.push_back(i), c.push_back(j), v.push_back(x);
      r.push_back(j), c.push_back(i), v.push_back(std::conj(x));
      r.push_back(i), c.push_back(i), v.push_back(1.0);
      r.push_back(j), c.push_back(j), v.push_back(1.0);
    };
    for (index_t k = 0; k < copies; ++k)
      for (index_t y = 0; y < ny; ++y)
        for (index_t x = 0; x < nx; ++x) {
          const index_t i = k * m + x + nx * y;
          if (x + 1 < nx) edge(i, i + 1);
          if (y + 1 < ny) edge(i, i + nx);
        }
    const auto a = hs::csr_from_coo(copies * m, copies * m, r, c, v);
    const ShiftedPencil<cplx> pencil(a, nullptr);
    for (const ComplexForm form : {ComplexForm::Hermitian, ComplexForm::RealEmbedding}) {
      auto f = hs::make_mumps_factorization<cplx>(options(form));
      f->analyze(pencil, 1.0, 0.0);
      EXPECT_FALSE(f->factorize(1.0, 0.0));
      EXPECT_FALSE(f->inertia().valid);
      EXPECT_EQ(f->inertia().zero, copies);
      EXPECT_EQ(f->stats().null_pivots, form == ComplexForm::Hermitian ? copies : 2 * copies);
      EXPECT_FALSE(f->count(1.0, 0.0).valid);
      // Next to the null space both are valid again and count it on the right side.
      ASSERT_TRUE(f->factorize(1.0, -1e-3));
      EXPECT_EQ(f->inertia().neg, copies);
      ASSERT_TRUE(f->factorize(1.0, 1e-3));
      EXPECT_EQ(f->inertia().neg, 0);
    }
  }
}

// ------------------------------------------------------------------------------- against conj(K)

// conj(K) has the spectrum of K: only solutions tell them apart.
TEST_F(HermitianForm, SolvesWithKNotWithItsConjugate) {
  const auto a = grid_matrix(12, 12, 30, 3, 13);
  auto conjugate = a;
  for (cplx& x : conjugate.values) x = std::conj(x);
  const ShiftedPencil<cplx> pencil(a, nullptr);
  Hermitian f(options(ComplexForm::Auto));
  f.analyze(pencil, 1.0, 0.0);
  ASSERT_TRUE(f.factorize(1.0, 0.0));
  EXPECT_LE(backward_error(f, a, 2, 1), 1e-13);
  EXPECT_GE(backward_error(f, conjugate, 2, 1), 1e-3);
}

// ---------------------------------------------------------------------------------- out of core

TEST_F(HermitianForm, OutOfCoreFactorsAreThoseInCore) {
  namespace fs = std::filesystem;
  const fs::path dir = fs::current_path() / ("factor_hermitian_ooc_" + std::to_string(::getpid()));
  fs::create_directories(dir);
  // 2x2 pivots within and across the panels of a front larger than one panel, delayed pivots.
  const auto a = grid_matrix(23, 21, 500, 2, 14);
  const auto w = hs::test::dense_eigenvalues<cplx>(a, nullptr);
  const ShiftedPencil<cplx> pencil(a, nullptr);
  for (const int threads : {1, 4}) {
    SCOPED_TRACE("threads " + std::to_string(threads));
    FactorOptions o = options(ComplexForm::Auto, threads);
    o.out_of_core = true;
    o.ooc_dir = dir.string();
    auto f = hs::make_mumps_factorization<cplx>(o);
    ASSERT_EQ(f->stats().complex_form, ComplexForm::Hermitian);
    f->analyze(pencil, 1.0, 0.0);
    for (const double s : gap_shifts(w, 3)) {
      const auto k = pencil.assemble_full(1.0, -s);
      f->set_out_of_core(true);
      ASSERT_TRUE(f->factorize(1.0, -s));
      EXPECT_FALSE(fs::is_empty(dir)) << "factors were not written out of core";
      EXPECT_EQ(f->inertia().neg, below(w, s));
      EXPECT_LE(backward_error(*f, k, 1, 15), 1e-13);
      EXPECT_LE(backward_error(*f, k, 6, 16), 1e-13);
      f->set_out_of_core(false);
      ASSERT_TRUE(f->factorize(1.0, -s));
      EXPECT_LE(backward_error(*f, k, 6, 16), 1e-13);
    }
  }
  fs::remove_all(dir);
}

// ------------------------------------------------------------- pivot orders, counters, statistics

TEST_F(HermitianForm, PivotOrdersServeBothForms) {
  const auto a = grid_matrix(20, 18, 300, 3, 17);
  const auto w = hs::test::dense_eigenvalues<cplx>(a, nullptr);
  const double s = gap_shifts(w, 1)[0];
  const ShiftedPencil<cplx> pencil(a, nullptr);
  auto source = [&](ComplexForm form) {
    auto f = hs::make_mumps_factorization<cplx>(options(form, 2, 5));
    f->analyze(pencil, 1.0, -s);
    return f;
  };
  const auto h = source(ComplexForm::Hermitian), e = source(ComplexForm::RealEmbedding);
  for (const auto* from : {h.get(), e.get()})
    for (const ComplexForm to : {ComplexForm::Hermitian, ComplexForm::RealEmbedding}) {
      auto f = hs::make_mumps_factorization<cplx>(options(to));
      f->set_pivot_order(from->pivot_order());
      f->analyze(pencil, 1.0, -s);
      ASSERT_TRUE(f->factorize(1.0, -s));
      EXPECT_EQ(f->inertia().neg, below(w, s));
      EXPECT_LE(backward_error(*f, pencil.assemble_full(1.0, -s), 2, 18), 1e-13);
      EXPECT_NEAR(static_cast<double>(f->stats().factor_entries) /
                      static_cast<double>(f->estimate().factor_entries),
                  1.0, 0.3);
      // The same elimination takes half the real numbers and real flops of the embedding, up to
      // terms of lower order in the front sizes: what FactorEstimate's units promise.
      if (from == h.get() && to == ComplexForm::RealEmbedding) {
        const auto half = h->estimate(), full = f->estimate();
        EXPECT_NEAR(
            static_cast<double>(half.factor_entries) / static_cast<double>(full.factor_entries),
            0.5, 0.05);
        EXPECT_NEAR(half.flops / full.flops, 0.5, 0.05);
      }
    }
  // Neither n nor 2n, or no permutation.
  auto bad = hs::make_mumps_factorization<cplx>(options(ComplexForm::Hermitian));
  bad->set_pivot_order(std::vector<int>(7, 1));
  EXPECT_THROW(bad->analyze(pencil, 1.0, 0.0), hs::Error);
  bad->set_pivot_order(std::vector<int>(static_cast<std::size_t>(2 * a.nrows), 1));
  EXPECT_THROW(bad->analyze(pencil, 1.0, 0.0), hs::Error);
}

// A Bloch cell: real couplings, and phases only across the cell's faces. The embedding is then two
// nearly separate copies of the cell, ordered independently of each other, and its pivot order has
// to keep its separators when it becomes one of order n.
TEST_F(HermitianForm, AnOrderOfTheEmbeddingKeepsItsSeparators) {
  const index_t m = 14, n = m * m * m;
  std::vector<index_t> r, c;
  std::vector<cplx> v;
  const auto add = [&](index_t i, index_t j, cplx x) {
    r.push_back(i), c.push_back(j), v.push_back(x);
    r.push_back(j), c.push_back(i), v.push_back(std::conj(x));
  };
  for (index_t z = 0; z < m; ++z)
    for (index_t y = 0; y < m; ++y)
      for (index_t x = 0; x < m; ++x) {
        const index_t i = x + m * (y + m * z);
        r.push_back(i), c.push_back(i), v.push_back(6.0);
        add(i, (x + 1) % m + m * (y + m * z), x + 1 < m ? -1.0 : -std::polar(1.0, 0.7));
        add(i, x + m * ((y + 1) % m + m * z), y + 1 < m ? -1.0 : -std::polar(1.0, -1.1));
        add(i, x + m * (y + m * ((z + 1) % m)), z + 1 < m ? -1.0 : -std::polar(1.0, 0.3));
      }
  const auto a = hs::csr_from_coo(n, n, r, c, v, false);
  const ShiftedPencil<cplx> pencil(a, nullptr);
  for (const int ordering : {0, 5, hs::kOrderingNestedDissection}) {
    auto e = hs::make_mumps_factorization<cplx>(options(ComplexForm::RealEmbedding, 2, ordering));
    e->analyze(pencil, 1.0, -2.5);
    auto h = hs::make_mumps_factorization<cplx>(options(ComplexForm::Hermitian));
    h->set_pivot_order(e->pivot_order());
    h->analyze(pencil, 1.0, -2.5);
    const double ratio = static_cast<double>(h->estimate().factor_entries) /
                         static_cast<double>(e->estimate().factor_entries);
    // Half, if both copies were ordered alike; 0.60 .. 0.81 here, and 1.0 .. 1.7 with each vertex
    // at the place of its first variable.
    EXPECT_LT(ratio, 0.9) << "ordering " << ordering;
    RecordProperty("entries_ratio_" + std::to_string(ordering), std::to_string(ratio));
  }
}

TEST_F(HermitianForm, CountsAgreeWhateverTheSource) {
  const auto a = grid_matrix(20, 18, 300, 3, 19);
  const auto w = hs::test::dense_eigenvalues<cplx>(a, nullptr);
  const ShiftedPencil<cplx> pencil(a, nullptr);
  auto with = [&](auto edit) {
    FactorOptions o = options(ComplexForm::Auto, 4);
    edit(o);
    auto f = hs::make_mumps_factorization<cplx>(o);
    f->analyze(pencil, 1.0, 0.0);
    return f;
  };
  const auto native = with([](FactorOptions&) {});
  const auto embedded = with([](FactorOptions& o) { o.complex_form = ComplexForm::RealEmbedding; });
  const auto single = with([](FactorOptions& o) { o.precision = FactorPrecision::Single; });
  const auto blr = with([](FactorOptions& o) { o.blr = true; });
  EXPECT_TRUE(native->has_inertia_only_count());
  for (const double s : gap_shifts(w, 4)) {
    EXPECT_EQ(native->count(1.0, -s).neg, below(w, s));
    EXPECT_EQ(hs::compute_inertia(pencil, 1.0, -s, options(ComplexForm::Auto)).neg, below(w, s));
    for (const auto* f : {native.get(), embedded.get(), single.get(), blr.get()}) {
      hs::InertiaCounter<cplx> counter(*f, options(ComplexForm::Auto, 4));
      const Inertia in = counter.count(1.0, -s);
      EXPECT_TRUE(in.valid);
      EXPECT_EQ(in.neg, below(w, s));
      // A double count of the Hermitian form costs half the entries of the embedding's.
      EXPECT_LT(
          static_cast<double>(counter.estimate().factor_entries),
          0.6 * static_cast<double>(counter.estimate(FactorPrecision::Single).factor_entries));
    }
  }
  // An inertia-only count leaves the object usable.
  const double s = gap_shifts(w, 1)[0];
  ASSERT_TRUE(native->factorize(1.0, -s));
  EXPECT_LE(backward_error(*native, pencil.assemble_full(1.0, -s), 2, 20), 1e-13);
}

// Entries whose squares overflow or vanish: the patch's modulus sqrt(re^2 + im^2) must not
// (ZMUMPS_CABS, ZMUMPS_ABSZ), in the scaling and with small entries in the pivot search. (Without
// scaling, entries above 1e154 overflow in MUMPS' 2x2 determinants, in every arithmetic.)
TEST_F(HermitianForm, ExtremeScales) {
  const auto a = grid_matrix(9, 8, 20, 3, 21);
  const auto w = hs::test::dense_eigenvalues<cplx>(a, nullptr);
  using Case = std::pair<double, int>;
  for (const auto& [factor, scaling] : {Case{1e-200, 0}, Case{1e-155, 0}, Case{1e-200, 7},
                                        Case{1e-155, 7}, Case{1e155, 7}, Case{1e200, 7}}) {
    SCOPED_TRACE("factor " + std::to_string(std::log10(factor)) + ", scaling " +
                 std::to_string(scaling));
    auto scaled = a;
    for (cplx& x : scaled.values) x *= factor;
    const ShiftedPencil<cplx> pencil(scaled, nullptr);
    FactorOptions o = options(ComplexForm::Auto);
    o.scaling = scaling;
    Hermitian f(o);
    f.analyze(pencil, 1.0, 0.0);
    ASSERT_TRUE(f.factorize(1.0, 0.0));
    EXPECT_EQ(f.inertia().neg, below(w, 0.0));
  }
}

// The deterministic mode is bitwise reproducible, as in the other arithmetics.
TEST_F(HermitianForm, DeterministicRunsAreBitwiseEqual) {
  const auto a = grid_matrix(20, 18, 200, 3, 22);
  const ShiftedPencil<cplx> pencil(a, nullptr);
  auto solution = [&] {
    FactorOptions o = options(ComplexForm::Hermitian, 4);
    o.deterministic = true;
    auto f = hs::make_mumps_factorization<cplx>(o);
    f->analyze(pencil, 1.0, 0.0);
    EXPECT_TRUE(f->factorize(1.0, 0.0));
    std::vector<cplx> x(static_cast<std::size_t>(a.nrows), cplx(1.0, 0.5));
    f->solve(x.data(), 1, a.nrows);
    return x;
  };
  EXPECT_EQ(solution(), solution());
}

}  // namespace
