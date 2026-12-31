// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// SolverConfig::export_certificate (docs/FORMATS.md section 6): what hs::solve writes is read back
// by an independent reader and compared with the caller's matrices, for every way a window end can
// come about: counts of the certificate, reruns, zero bands (one window or two), one-ended targets,
// partial clusters, ends on eigenvalues, factors that are single precision, low rank or out of
// core. Then the refusals, and failures of the file system, which must not touch the solution.
#include <gtest/gtest.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <csignal>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <nlohmann/json.hpp>
#include <string>
#include <utility>
#include <vector>

#include "driver/claim_export.hpp"
#include "driver/internal.hpp"
#include "hsolve/error.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/io.hpp"
#include "hsolve/solver.hpp"
#include "hsolve/util.hpp"
#include "support/fixtures.hpp"
#include "support/ldl_reader.hpp"
#include "support/needs_factor_view.hpp"
#include "util/parallel_file.hpp"

namespace {

namespace fs = std::filesystem;
using hs::cplx;
using hs::CsrMatrix;
using hs::index_t;
using hs::test::LdlFile;
using hs::test::TempDir;

constexpr double kInf = std::numeric_limits<double>::infinity();

struct Claim {
  double lower = -kInf, upper = kInf;
  index_t count = 0;
  std::vector<double> values;
};

/// Reads the claim in `dir` with every check of the format, and compares it with the matrices.
template <class T>
Claim read_claim(const fs::path& dir, const CsrMatrix<T>& a, const CsrMatrix<T>* b) {
  std::ifstream in(dir / "claim.json");
  const nlohmann::json j = nlohmann::json::parse(in);
  EXPECT_EQ(j.size(), 9u);
  EXPECT_EQ(j.at("format"), "hsolve-claim");
  EXPECT_EQ(j.at("version"), 1);
  EXPECT_EQ(j.at("n"), a.nrows);
  EXPECT_EQ(j.at("complex"), hs::is_complex_v<T>);
  Claim c;
  c.count = j.at("count");
  const hs::ShiftedPencil<T> pencil(a, b);
  const auto below = [&](const char* name, double& s, index_t open) {
    const nlohmann::json& end = j.at(name);
    if (end.at("shift").is_null()) {
      EXPECT_EQ(end.size(), 1u);
      EXPECT_FALSE(fs::exists(dir / (std::string(name) + ".ldl")));
      return open;
    }
    s = end.at("shift");
    const LdlFile f((dir / end.at("file").get<std::string>()).string());
    EXPECT_EQ(f.shift, s);
    EXPECT_EQ(f.negatives, end.at("negatives").get<std::int64_t>());
    EXPECT_EQ(f.negatives_of_d(), f.negatives);
    EXPECT_LT(hs::test::defect(f, pencil.assemble_full(1.0, -s)), 1e-11) << name << " end " << s;
    return static_cast<index_t>(f.negatives) / (f.variables == 1 ? 2 : 1);
  };
  const index_t lower = below("lower", c.lower, 0);
  EXPECT_EQ(below("upper", c.upper, a.nrows) - lower, c.count);
  c.values = hs::npy_to_vector<double>(hs::read_npy(dir / j.at("eigenvalues").get<std::string>()));
  const hs::NpyArray x = hs::read_npy(dir / j.at("eigenvectors").get<std::string>());
  EXPECT_EQ(x.shape,
            (std::vector<std::size_t>{static_cast<std::size_t>(a.nrows), c.values.size()}));
  EXPECT_EQ(std::count_if(c.values.begin(), c.values.end(),
                          [&](double v) { return v > c.lower && v < c.upper; }),
            c.count);
  return c;
}

std::vector<std::string> names_in(const fs::path& dir) {
  std::vector<std::string> names;
  for (const auto& e : fs::directory_iterator(dir)) names.push_back(e.path().filename().string());
  std::sort(names.begin(), names.end());
  return names;
}

hs::SolverConfig config(const fs::path& dir) {
  hs::SolverConfig cfg;
  cfg.tol = 1e-10;
  cfg.threads = 2;
  cfg.memory_budget_gb = 4.0;
  cfg.export_certificate = dir.string();
  return cfg;
}

hs::SolverConfig nearest(const fs::path& dir, double sigma, index_t k) {
  hs::SolverConfig cfg = config(dir);
  cfg.target.sigma = sigma;
  cfg.target.k = k;
  return cfg;
}

hs::SolverConfig one_end(const fs::path& dir, hs::TargetMode mode, index_t k) {
  hs::SolverConfig cfg = config(dir);
  cfg.target.mode = mode;
  cfg.target.k = k;
  return cfg;
}

hs::SolverConfig interval(const fs::path& dir, double lo, double hi) {
  hs::SolverConfig cfg = config(dir);
  cfg.target.mode = hs::TargetMode::Interval;
  cfg.target.lower = lo;
  cfg.target.upper = hi;
  return cfg;
}

/// Solves, expects a complete directory with one window, and reads it. The first pairs are the
/// solution's.
template <class T>
Claim export_one(const CsrMatrix<T>& a, const CsrMatrix<T>* b, const hs::SolverConfig& cfg,
                 hs::Solution<T>* solution = nullptr) {
  const fs::path dir = cfg.export_certificate;
  hs::Solution<T> sol = hs::solve(a, b, cfg);
  EXPECT_TRUE(sol.report.success);
  const auto& e = sol.report.certificate_export;
  EXPECT_TRUE(e.requested);
  EXPECT_TRUE(e.written) << e.note;
  Claim c;
  if (!e.written) return c;
  c = read_claim(dir, a, b);
  EXPECT_EQ(e.windows.size(), 1u);
  EXPECT_EQ(e.windows[0].lower, c.lower);
  EXPECT_EQ(e.windows[0].upper, c.upper);
  EXPECT_EQ(e.windows[0].count, c.count);
  EXPECT_EQ(e.returned, static_cast<index_t>(sol.eigenvalues.size()));
  EXPECT_EQ(e.returned + e.unreturned, static_cast<index_t>(c.values.size()));
  EXPECT_TRUE(std::equal(sol.eigenvalues.begin(), sol.eigenvalues.end(), c.values.begin()));
  std::vector<std::string> want = {"claim.json", "eigenvalues.npy", "eigenvectors.npy"};
  if (std::isfinite(c.lower)) want.emplace_back("lower.ldl");
  if (std::isfinite(c.upper)) want.emplace_back("upper.ldl");
  EXPECT_EQ(names_in(dir), want);
  if (solution) *solution = std::move(sol);
  return c;
}

/// n eigenvalues lo, lo + step, ...
std::vector<double> ladder(double lo, double step, int n) {
  std::vector<double> v;
  for (int i = 0; i < n; ++i) v.push_back(lo + step * i);
  return v;
}

template <class T>
class CertificateExport : public hs::test::NeedsFactorView {
 protected:
  TempDir dir;
};
using Scalars = testing::Types<double, cplx>;
TYPED_TEST_SUITE(CertificateExport, Scalars);
using CertificateExportRefusals = hs::test::NeedsFactorView;
using CertificateExportFailures = hs::test::NeedsFactorView;

TYPED_TEST(CertificateExport, NearestStandardAndGeneralized) {
  using T = TypeParam;
  const CsrMatrix<T> a = hs::test::random_hermitian<T>(600, 0.01, 1);
  const CsrMatrix<T> b = hs::test::random_hpd<T>(600, 0.01, 2);
  hs::Solution<T> sol;
  Claim c = export_one<T>(a, nullptr, nearest(this->dir.path() / "a", 0.1, 7), &sol);
  EXPECT_EQ(c.count, 7);
  EXPECT_EQ(sol.report.certificate.lower, c.lower);
  EXPECT_EQ(sol.report.certificate.upper, c.upper);
  EXPECT_EQ(sol.report.certificate_export.factorizations, 0);  // those of the counts serve
  c = export_one<T>(a, &b, nearest(this->dir.path() / "b", 0.1, 7), &sol);
  EXPECT_EQ(c.count, 7);
  EXPECT_EQ(sol.report.certificate_export.factorizations, 0);
}

// The option changes nothing of the solution but the way the counts are made.
TYPED_TEST(CertificateExport, TheSolutionIsTheSame) {
  using T = TypeParam;
  const CsrMatrix<T> a = hs::test::random_hermitian<T>(600, 0.01, 1);
  hs::SolverConfig cfg = nearest(this->dir.path() / "a", 0.1, 7);
  cfg.deterministic = true;
  cfg.threads = 1;
  const auto with = hs::solve<T>(a, nullptr, cfg);
  cfg.export_certificate.clear();
  const auto without = hs::solve<T>(a, nullptr, cfg);
  EXPECT_EQ(with.eigenvalues, without.eigenvalues);
  EXPECT_FALSE(without.report.certificate_export.requested);
  EXPECT_EQ(nlohmann::json::parse(without.report.to_json()).count("certificate_export"), 0u);
  const auto j = nlohmann::json::parse(with.report.to_json()).at("certificate_export");
  EXPECT_EQ(j.at("written"), true);
  EXPECT_EQ(j.at("windows").size(), 1u);
  EXPECT_EQ(j.at("returned"), 7);
}

// k cuts a multiple eigenvalue: the window holds copies that the target does not return.
TYPED_TEST(CertificateExport, CopiesBeyondK) {
  using T = TypeParam;
  std::vector<double> lam = ladder(2.0, 0.1, 200);
  lam.insert(lam.end(), 6, 1.0);
  const CsrMatrix<T> a = hs::test::prescribed_spectrum<T>(lam, 4, 5);
  hs::Solution<T> sol;
  const Claim c = export_one<T>(a, nullptr, nearest(this->dir.path() / "a", 1.05, 4), &sol);
  EXPECT_EQ(c.count, 6);
  EXPECT_EQ(sol.report.certificate_export.returned, 4);
  EXPECT_EQ(sol.report.certificate_export.unreturned, 2);
}

// The certificate finds pairs missing: the files are those of the last round's window.
TYPED_TEST(CertificateExport, AfterARerun) {
  using T = TypeParam;
  const CsrMatrix<T> a = hs::test::random_hermitian<T>(600, 0.01, 1);
  hs::SolverConfig cfg = nearest(this->dir.path() / "a", 0.1, 7);
  cfg.certificate_fault_drop = 2;
  hs::Solution<T> sol;
  const Claim c = export_one<T>(a, nullptr, cfg, &sol);
  EXPECT_EQ(sol.report.certificate.lower, c.lower);
  EXPECT_EQ(sol.report.certificate.upper, c.upper);
}

TYPED_TEST(CertificateExport, IntervalWithSlices) {
  using T = TypeParam;
  const CsrMatrix<T> a = hs::test::prescribed_spectrum<T>(ladder(-3.0, 0.02, 300), 4, 23);
  hs::SolverConfig cfg = interval(this->dir.path() / "a", -1.005, 0.995);
  cfg.slice_size = 30;
  hs::Solution<T> sol;
  const Claim c = export_one<T>(a, nullptr, cfg, &sol);
  EXPECT_GT(sol.report.slices.size(), 1u);
  EXPECT_EQ(c.count, 100);
  EXPECT_EQ(sol.report.certificate_export.factorizations, 0);
}

// Counted without null-pivot detection next to an eigenvalue: the end moves outward for the export.
TYPED_TEST(CertificateExport, IntervalEndsOnEigenvalues) {
  using T = TypeParam;
  const CsrMatrix<T> a = hs::test::laplacian_2d<T>(20, 20);
  const std::vector<double> w = hs::test::laplacian_2d_eigenvalues(20, 20);
  const double lo = w[100], hi = w[200];
  const Claim c = export_one<T>(a, nullptr, interval(this->dir.path() / "a", lo, hi));
  EXPECT_LT(c.lower, lo);
  EXPECT_GT(c.upper, hi);
  EXPECT_NEAR(c.lower, lo, 1e-3);
  EXPECT_NEAR(c.upper, hi, 1e-3);
  EXPECT_EQ(c.count, std::count_if(w.begin(), w.end(),
                                   [&](double v) { return v > c.lower && v < c.upper; }));
}

// So close to an end that rounding decides on which side a pair is computed: the claim's window
// leaves room, whether the certificate's factorization there shows null pivots or could be used.
TYPED_TEST(CertificateExport, IntervalEndBesideAnEigenvalue) {
  using T = TypeParam;
  const CsrMatrix<T> a = hs::test::laplacian_2d<T>(20, 20);
  const std::vector<double> w = hs::test::laplacian_2d_eigenvalues(20, 20);
  for (const double beside : {1e-10, 4e-9}) {
    const double lo = w[100] - beside, hi = w[200] + beside;
    const Claim c = export_one<T>(
        a, nullptr, interval(this->dir.path() / std::to_string(1e12 * beside), lo, hi));
    EXPECT_LT(c.lower, lo - 1e-8);
    EXPECT_GT(c.upper, hi + 1e-8);
    EXPECT_EQ(c.count, std::count_if(w.begin(), w.end(),
                                     [&](double v) { return v > c.lower && v < c.upper; }));
  }
}

TYPED_TEST(CertificateExport, EmptyInterval) {
  using T = TypeParam;
  const CsrMatrix<T> a = hs::test::laplacian_1d<T>(200);
  const Claim c = export_one<T>(a, nullptr, interval(this->dir.path() / "a", 10.0, 11.0));
  EXPECT_EQ(c.count, 0);
  EXPECT_TRUE(c.values.empty());
}

// One-ended targets claim an open window.
TYPED_TEST(CertificateExport, SmallestAndLargest) {
  using T = TypeParam;
  const CsrMatrix<T> a = hs::test::random_hermitian<T>(600, 0.01, 1);
  const CsrMatrix<T> b = hs::test::random_hpd<T>(600, 0.01, 2);
  Claim c = export_one<T>(a, &b, one_end(this->dir.path() / "s", hs::TargetMode::Smallest, 6));
  EXPECT_EQ(c.lower, -kInf);
  EXPECT_TRUE(std::isfinite(c.upper));
  EXPECT_GE(c.count, 6);
  c = export_one<T>(a, &b, one_end(this->dir.path() / "l", hs::TargetMode::Largest, 6));
  EXPECT_EQ(c.upper, kInf);
  EXPECT_TRUE(std::isfinite(c.lower));
  EXPECT_GE(c.count, 6);
}

// The nearest target beside an end of the spectrum: the end that was not counted is open.
TYPED_TEST(CertificateExport, NearestAtAnEndOfTheSpectrum) {
  using T = TypeParam;
  const std::vector<double> lam = ladder(1.0, 0.1, 300);
  const CsrMatrix<T> a = hs::test::prescribed_spectrum<T>(lam, 4, 29);
  hs::Solution<T> sol;
  Claim c = export_one<T>(a, nullptr, nearest(this->dir.path() / "l", 1.23, 6), &sol);
  EXPECT_EQ(c.lower, -kInf);
  EXPECT_TRUE(std::isfinite(c.upper));
  EXPECT_EQ(c.count, std::count_if(lam.begin(), lam.end(), [&](double l) { return l < c.upper; }));
  EXPECT_EQ(sol.report.certificate_export.factorizations, 0);
  c = export_one<T>(a, nullptr, nearest(this->dir.path() / "u", 35.0, 6), &sol);
  EXPECT_EQ(c.upper, kInf);
  EXPECT_TRUE(std::isfinite(c.lower));
  EXPECT_EQ(c.count, std::count_if(lam.begin(), lam.end(), [&](double l) { return l > c.lower; }));
  EXPECT_EQ(sol.report.certificate_export.factorizations, 0);
}

// All eigenvalues: no end is left to factorize.
TYPED_TEST(CertificateExport, OrdersOneAndTwo) {
  using T = TypeParam;
  for (const index_t n : {1, 2}) {
    const CsrMatrix<T> a = hs::test::laplacian_1d<T>(n);
    Claim c =
        export_one<T>(a, nullptr, nearest(this->dir.path() / ("n" + std::to_string(n)), 0.5, 1));
    EXPECT_EQ(c.count, 1);
    c = export_one<T>(a, nullptr,
                      interval(this->dir.path() / ("i" + std::to_string(n)), -1.0, 5.0));
    EXPECT_EQ(c.count, n);
    c = export_one<T>(
        a, nullptr,
        one_end(this->dir.path() / ("s" + std::to_string(n)), hs::TargetMode::Smallest, n));
    EXPECT_EQ(c.count, n);
  }
}

// Factors that cannot be written are replaced by double-precision ones in core.
TYPED_TEST(CertificateExport, InexactAndOutOfCoreFactors) {
  using T = TypeParam;
  const CsrMatrix<T> a = hs::test::laplacian_2d<T>(30, 31);
  const auto run = [&](const char* name, const std::function<void(hs::SolverConfig&)>& change) {
    hs::SolverConfig cfg = nearest(this->dir.path() / name, 1.0, 5);
    change(cfg);
    hs::Solution<T> sol;
    EXPECT_EQ(export_one<T>(a, nullptr, cfg, &sol).count, sol.report.certificate.count_inertia)
        << name;
    EXPECT_FALSE(sol.report.precision.fallback) << name;
    EXPECT_EQ(sol.report.certificate_export.factorizations, 2) << name;
  };
  run("single", [](hs::SolverConfig& c) { c.factor_precision = hs::FactorPrecision::Single; });
  run("blr", [](hs::SolverConfig& c) { c.blr = hs::Toggle::On; });
  run("ooc", [](hs::SolverConfig& c) { c.out_of_core = hs::Toggle::On; });
  run("counter", [](hs::SolverConfig& c) { c.inertia_counter = hs::Toggle::On; });
  run("fallback",
      [](hs::SolverConfig& c) { c.certificate_fault_count = 2; });  // the counter stands in
}

TYPED_TEST(CertificateExport, ZeroBand) {
  using T = TypeParam;
  // A null space inside the interval: one claim on each side of the band.
  std::vector<double> lam(40, 0.0);
  for (int i = 1; i <= 100; ++i) lam.insert(lam.end(), {0.01 * i, -0.013 * i});
  const CsrMatrix<T> a = hs::test::prescribed_spectrum<T>(lam, 5, 22);
  hs::SolverConfig cfg = interval(this->dir.path() / "two", -0.5, 0.505);
  cfg.zero_filter_tol = 1e-6;
  const auto sol = hs::solve<T>(a, nullptr, cfg);
  ASSERT_TRUE(sol.report.certificate_export.written) << sol.report.certificate_export.note;
  ASSERT_EQ(sol.report.certificate_export.windows.size(), 2u);
  EXPECT_EQ(
      names_in(cfg.export_certificate),
      (std::vector<std::string>{"eigenvalues.npy", "eigenvectors.npy", "window1", "window2"}));
  const Claim below = read_claim<T>(fs::path(cfg.export_certificate) / "window1", a, nullptr);
  const Claim above = read_claim<T>(fs::path(cfg.export_certificate) / "window2", a, nullptr);
  EXPECT_EQ(below.count, 38);
  EXPECT_EQ(above.count, 50);
  EXPECT_LT(below.upper, 0.0);
  EXPECT_GT(above.lower, 0.0);
  // The band holds nothing: one window again.
  cfg = interval(this->dir.path() / "one", -0.51, 0.51);
  cfg.zero_filter_tol = 1e-9;
  export_one<T>(hs::test::prescribed_spectrum<T>(ladder(-3.01, 0.02, 280), 4, 23), nullptr, cfg);
  // The smallest outside a null space, and the nearest next to it.
  std::vector<double> psd(60, 0.0);
  for (const double v : ladder(0.5, 0.01, 200)) psd.push_back(v);
  const CsrMatrix<T> p = hs::test::prescribed_spectrum<T>(psd, 4, 35);
  cfg = one_end(this->dir.path() / "smallest", hs::TargetMode::Smallest, 5);
  cfg.zero_filter_tol = 1e-8;
  Claim c = export_one<T>(p, nullptr, cfg);
  EXPECT_GT(c.lower, 0.0);
  EXPECT_GE(c.count, 5);
  cfg = nearest(this->dir.path() / "nearest", 0.01, 5);
  cfg.zero_filter_tol = 1e-6;
  hs::Solution<T> found = hs::solve<T>(p, nullptr, cfg);
  EXPECT_TRUE(found.report.success);
  EXPECT_TRUE(found.report.certificate_export.written) << found.report.certificate_export.note;
}

// Beside a zero band the ends of a nearest target's window can be inferred from equal counts around
// them. The claim says no more than what was counted: such an end is open when nothing lies beyond
// it, and has a factorization of its own otherwise.
TYPED_TEST(CertificateExport, InferredEnds) {
  using T = TypeParam;
  std::vector<double> lam(200, 0.0);
  for (const double v : ladder(10.5, 0.5, 400)) lam.push_back(v);
  const auto run = [&](const std::string& name, const std::vector<double>& spectrum,
                       hs::Toggle counter) {
    const CsrMatrix<T> a = hs::test::prescribed_spectrum<T>(spectrum, 4, 73);
    hs::SolverConfig cfg = nearest(this->dir.path() / name, 0.0, 10);
    cfg.zero_filter_tol = 1e-9;
    cfg.inertia_counter = counter;
    const auto sol = hs::solve<T>(a, nullptr, cfg);
    EXPECT_TRUE(sol.report.success) << name;
    const auto& e = sol.report.certificate_export;
    EXPECT_TRUE(e.written) << name << ": " << e.note;
    EXPECT_EQ(e.windows.size(), 2u) << name;  // the null space is not claimed
    index_t claimed = 0;
    for (std::size_t w = 0; w < e.windows.size(); ++w) {
      const Claim c = read_claim<T>(
          fs::path(cfg.export_certificate) / ("window" + std::to_string(w + 1)), a, nullptr);
      EXPECT_EQ(c.count, std::count_if(spectrum.begin(), spectrum.end(),
                                       [&](double v) { return v > c.lower && v < c.upper; }))
          << name;
      EXPECT_EQ(c.lower, e.windows[w].lower) << name;
      EXPECT_EQ(c.upper, e.windows[w].upper) << name;
      claimed += c.count;
    }
    EXPECT_EQ(claimed, sol.report.certificate.count_inertia) << name;
    return sol.report;
  };
  // Semidefinite: nothing lies below the band.
  auto report = run("semidefinite", lam, hs::Toggle::Auto);
  EXPECT_NE(report.certificate.note.find("= 0 follows from equal counts"), std::string::npos)
      << report.certificate.note;
  EXPECT_EQ(report.certificate_export.windows[0].lower, -kInf);
  EXPECT_EQ(report.certificate_export.factorizations, 0);
  // One eigenvalue lies far below the window. Without Ritz values from the band's edges (counts on
  // an InertiaCounter) and with many eigenvalues above it the search tries several radii.
  lam.assign(200, 0.0);
  for (const double v : ladder(10.5, 0.1, 2000)) lam.push_back(v);
  lam.insert(lam.end(), {-1e-3, -2e-3, -300.0});
  report = run("indefinite", lam, hs::Toggle::On);
  EXPECT_NE(report.certificate.note.find("= 1 follows from equal counts"), std::string::npos)
      << report.certificate.note;
  EXPECT_TRUE(std::isfinite(report.certificate_export.windows[0].lower));
}

// k ends inside a large cluster of which only k copies are computed: the claim ends before it.
TYPED_TEST(CertificateExport, PartialCluster) {
  using T = TypeParam;
  std::vector<double> lam(600, 0.0);
  for (const double v : ladder(0.3, 0.01, 200)) lam.push_back(v);
  const CsrMatrix<T> a = hs::test::prescribed_spectrum<T>(lam, 4, 40);
  hs::Solution<T> sol;
  Claim c = export_one<T>(a, nullptr,
                          one_end(this->dir.path() / "zeros", hs::TargetMode::Smallest, 5), &sol);
  EXPECT_EQ(c.count, 0);
  EXPECT_EQ(c.lower, -kInf);
  EXPECT_LT(c.upper, 0.0);
  EXPECT_EQ(c.values.size(), 5u);
  EXPECT_NE(sol.report.certificate_export.note.find("cluster"), std::string::npos);
  for (double& v : lam) v = -v;
  const CsrMatrix<T> mirror = hs::test::prescribed_spectrum<T>(lam, 4, 42);
  c = export_one<T>(mirror, nullptr,
                    one_end(this->dir.path() / "largest", hs::TargetMode::Largest, 5));
  EXPECT_EQ(c.count, 0);
  EXPECT_EQ(c.upper, kInf);
  EXPECT_GT(c.lower, 0.0);
  // Three eigenvalues before the cluster: they are the window.
  for (double& v : lam) v = v == 0.0 ? 0.0 : -v;
  lam.insert(lam.end(), {-1.0, -0.7, -0.4});
  const CsrMatrix<T> before = hs::test::prescribed_spectrum<T>(lam, 4, 43);
  c = export_one<T>(before, nullptr,
                    one_end(this->dir.path() / "before", hs::TargetMode::Smallest, 5));
  EXPECT_EQ(c.count, 3);
  EXPECT_EQ(c.values.size(), 5u);
}

// A few huge eigenvalues raise the scale, and every count between the band and the others is seen
// as near an eigenvalue. The cluster that k ends in then begins at the band itself: the claim is
// the interval between them, which the counts around the cluster have shown to be empty.
TYPED_TEST(CertificateExport, PartialClusterAtTheZeroBand) {
  using T = TypeParam;
  std::vector<double> lam(60, 0.0);
  lam.insert(lam.end(), 180, 11.25);
  lam.insert(lam.end(), {1e12, 1.7e12, 3e12});
  const auto run = [&](const std::string& name, hs::TargetMode mode, double sign,
                       const std::vector<double>& more) {
    std::vector<double> spectrum = lam;
    spectrum.insert(spectrum.end(), more.begin(), more.end());
    for (double& v : spectrum) v *= sign;
    const CsrMatrix<T> a = hs::test::prescribed_spectrum<T>(spectrum, 1, 36);
    hs::SolverConfig cfg = one_end(this->dir.path() / name, mode, 40);
    cfg.zero_filter_tol = 1e-15;
    const auto sol = hs::solve<T>(a, nullptr, cfg);
    EXPECT_TRUE(sol.report.success) << name;
    const auto& e = sol.report.certificate_export;
    EXPECT_TRUE(e.written) << name << ": " << e.note;
    EXPECT_EQ(e.windows.size(), more.empty() ? 1u : 2u) << name;
    std::vector<Claim> claims;
    for (std::size_t w = 0; w < e.windows.size(); ++w)
      claims.push_back(read_claim<T>(
          fs::path(cfg.export_certificate) / (more.empty() ? "" : "window" + std::to_string(w + 1)),
          a, nullptr));
    return claims;
  };
  const std::vector<Claim> smallest = run("smallest", hs::TargetMode::Smallest, 1.0, {});
  ASSERT_EQ(smallest.size(), 1u);
  EXPECT_EQ(smallest[0].count, 0);
  EXPECT_GT(smallest[0].lower, 0.0);
  EXPECT_GT(smallest[0].upper, 1.0);
  EXPECT_LT(smallest[0].upper, 11.25);
  const std::vector<Claim> largest = run("largest", hs::TargetMode::Largest, -1.0, {});
  ASSERT_EQ(largest.size(), 1u);
  EXPECT_EQ(largest[0].count, 0);
  EXPECT_LT(largest[0].upper, 0.0);
  EXPECT_LT(largest[0].lower, -1.0);
  EXPECT_GT(largest[0].lower, -11.25);
  // Three eigenvalues on the other side of the band are a claim of their own.
  const std::vector<Claim> both = run("both", hs::TargetMode::Smallest, 1.0, {-5.0, -6.0, -7.5});
  ASSERT_EQ(both.size(), 2u);
  EXPECT_EQ(both[0].count, 3);
  EXPECT_EQ(both[1].count, 0);
}

// Targets that end inside a group of close eigenvalues which is cut (DESIGN 3.6-8b): the slices
// cut from it, and the part before it, are one claim.
TYPED_TEST(CertificateExport, GradedSpectrum) {
  using T = TypeParam;
  std::vector<double> lam(80, 0.0);
  for (const double v : ladder(0.31, 0.01, 300)) lam.push_back(v);
  lam.insert(lam.end(), {1e9, 1.7e9, 2.2e9, 3e9});
  for (const int block : {1, 4}) {
    const CsrMatrix<T> a = hs::test::prescribed_spectrum<T>(lam, block, 44);
    hs::SolverConfig cfg = one_end(this->dir.path() / ("smallest" + std::to_string(block)),
                                   hs::TargetMode::Smallest, 5);
    cfg.zero_filter_tol = 1e-13;
    hs::Solution<T> sol;
    const Claim c = export_one<T>(a, nullptr, cfg, &sol);
    ASSERT_EQ(sol.eigenvalues.size(), 5u);
    EXPECT_NEAR(sol.eigenvalues[4], 0.35, 1e-8);
    EXPECT_EQ(c.count, sol.report.certificate.count_inertia);
    EXPECT_GT(c.lower, 0.0);
    EXPECT_LT(c.upper, 0.6);
  }
  // The band covers the interval: the certificate passes, and there is nothing to claim.
  const CsrMatrix<T> a = hs::test::prescribed_spectrum<T>(lam, 1, 45);
  hs::SolverConfig cfg = interval(this->dir.path() / "band", 0.3, 0.6);
  cfg.zero_filter_tol = 1e-9;
  const auto sol = hs::solve<T>(a, nullptr, cfg);
  EXPECT_TRUE(sol.report.success);
  EXPECT_FALSE(sol.report.certificate_export.written);
  EXPECT_NE(sol.report.certificate_export.note.find("zero band"), std::string::npos)
      << sol.report.certificate_export.note;
}

// The verdict accepts more than the search did: its own window is not covered there by counts that
// are certain (every end lies in the rounding of the count), and the certificate states a range
// around the returned pairs that is. That range is exported, with the pairs outside it beside it.
TYPED_TEST(CertificateExport, TheCertifiedRangeAndNotTheWindowOfTheSearch) {
  using T = TypeParam;
  // Linear elements in a row, fixed at one end, of sizes 1 to 6e-8.
  const std::vector<double> spring = {1,    4,     8,     32,     128,    512,     1024,    4096,
                                      16384, 32768, 131072, 524288, 2097152, 4194304, 16777216};
  const index_t n = static_cast<index_t>(spring.size());
  std::vector<index_t> rows, cols;
  std::vector<T> stiff, mass;
  for (index_t i = 0; i < n; ++i) {
    const double here = spring[static_cast<std::size_t>(i)],
                 next = i + 1 < n ? spring[static_cast<std::size_t>(i) + 1] : 0.0;
    rows.push_back(i);
    cols.push_back(i);
    stiff.push_back(T(here + next));
    mass.push_back(T((1.0 / here + (next > 0.0 ? 1.0 / next : 0.0)) / 3.0));
    if (next == 0.0) continue;
    rows.insert(rows.end(), {i, i + 1});
    cols.insert(cols.end(), {i + 1, i});
    stiff.insert(stiff.end(), 2, T(-next));
    mass.insert(mass.end(), 2, T(1.0 / next / 6.0));
  }
  const auto a = hs::csr_from_coo<T>(n, n, rows, cols, stiff);
  const auto b = hs::csr_from_coo<T>(n, n, rows, cols, mass);
  for (const auto& [sigma, k] : {std::pair(6e14, 11), std::pair(7e14, 12)}) {
    hs::Solution<T> sol;
    const Claim c = export_one<T>(
        a, &b, nearest(this->dir.path() / ("k" + std::to_string(k)), sigma, k), &sol);
    const auto& cert = sol.report.certificate;
    EXPECT_TRUE(cert.passed);
    EXPECT_EQ(c.count, cert.count_found);
    EXPECT_LE(c.lower, cert.lower);  // the point that was counted, and what its error leaves
    EXPECT_GE(c.upper, cert.upper);
    const auto outside = std::count_if(sol.eigenvalues.begin(), sol.eigenvalues.end(),
                                       [&](double v) { return v < c.lower || v > c.upper; });
    EXPECT_EQ(sol.report.certificate_export.note.find("outside") != std::string::npos, outside > 0)
        << sol.report.certificate_export.note;
  }
}

// Two huge eigenvalues: the counts have an error of 0.2, which makes the zero band wider in the
// certificate. The search lost three pairs, which were found again afterwards. What is exported are
// the points that were counted and every pair between them, that at 0.11 as well.
TYPED_TEST(CertificateExport, BesideAZeroBandWithinTheErrorOfTheCounts) {
  using T = TypeParam;
  std::vector<double> lam = {0.11, 1.08, 1.88, 4.86, 9.06, 26, 48, 87, 171, 309, 2e10, 6e10};
  for (const double v : ladder(400.0, 10.0, 60)) lam.push_back(v);
  const CsrMatrix<T> a = hs::test::prescribed_spectrum<T>(lam, 1, 3);
  for (const double filter : {1e-14, 1e-13, 0.0})
    for (const bool interval_target : {false, true}) {
      const fs::path dir = this->dir.path() / (std::to_string(filter * 1e14) +
                                               (interval_target ? "interval" : "smallest"));
      hs::SolverConfig cfg = interval_target ? interval(dir, -1.0, 5.0)
                                             : one_end(dir, hs::TargetMode::Smallest, 4);
      cfg.zero_filter_tol = filter;
      cfg.certificate_fault_drop = 3;
      const auto sol = hs::solve<T>(a, nullptr, cfg);
      EXPECT_TRUE(sol.report.success) << sol.report.verdict.statement;
      EXPECT_EQ(sol.eigenvalues.size(), 4u);
      const auto& e = sol.report.certificate_export;
      EXPECT_TRUE(e.written) << dir << ": " << e.note;
      for (std::size_t w = 0; w < e.windows.size(); ++w) {
        const Claim c = read_claim<T>(
            e.windows.size() == 1 ? dir : dir / ("window" + std::to_string(w + 1)), a, nullptr);
        EXPECT_EQ(c.count, std::count_if(lam.begin(), lam.end(),
                                         [&](double v) { return v > c.lower && v < c.upper; }))
            << dir << " " << w;
      }
    }
}

// ------------------------------------------------------------------ refusals and failures

hs::Error::Code code_of(const std::function<void()>& f, const std::string& says) {
  try {
    f();
  } catch (const hs::Error& e) {
    EXPECT_NE(std::string(e.what()).find(says), std::string::npos) << e.what();
    return e.code();
  }
  ADD_FAILURE() << "no error; expected one that says " << says;
  return hs::Error::Code::Internal;
}

TEST_F(CertificateExportRefusals, BeforeTheSolve) {
  using Code = hs::Error::Code;
  const TempDir dir;
  const fs::path out = dir.path() / "claim";
  const CsrMatrix<double> a = hs::test::laplacian_2d<double>(20, 20);
  const auto refused = [&](const CsrMatrix<double>& m, const CsrMatrix<double>* b,
                           const hs::SolverConfig& cfg, const std::string& says) {
    const Code code = code_of([&] { hs::solve(m, b, cfg); }, says);
    EXPECT_FALSE(fs::exists(out)) << says;  // nothing is left behind
    return code;
  };
  hs::SolverConfig cfg = nearest(out, 1.0, 5);
  cfg.certificate = hs::CertificateMode::Off;
  EXPECT_EQ(refused(a, nullptr, cfg, "switched off"), Code::InvalidInput);

  CsrMatrix<double> skew = a;  // Hermitian within hermitian_tol: hsolve solves its Hermitian part
  skew.values[1] *= 1 + 0x1p-50;
  EXPECT_EQ(refused(skew, nullptr, nearest(out, 1.0, 5), "not Hermitian"), Code::NotHermitian);

  CsrMatrix<double> indefinite = hs::test::random_hpd<double>(400, 0.01, 2);
  for (index_t p = indefinite.rowptr[7]; p < indefinite.rowptr[8]; ++p)
    if (indefinite.colind[p] == 7) indefinite.values[p] = -1.0;
  EXPECT_EQ(refused(a, &indefinite, nearest(out, 1.0, 5), "positive definite"), Code::Unsupported);
  cfg = nearest(out, 1.0, 5);
  cfg.method = hs::Method::ShiftInvertKrylovSchur;
  EXPECT_EQ(refused(a, nullptr, cfg, "positive definite"), Code::Unsupported);

  // Double factors in core do not fit the budget: said before the first factorization.
  const CsrMatrix<double> big = hs::test::laplacian_2d<double>(400, 400);
  cfg = nearest(out, 1.0, 2);
  cfg.memory_budget_gb = static_cast<double>(hs::current_rss_bytes()) / 1073741824.0 + 0.09;
  EXPECT_EQ(refused(big, nullptr, cfg, "exceed"), Code::OutOfMemoryBudget);
}

// Files on a tmpfs are memory: a budget that is just enough elsewhere is not enough there.
TEST_F(CertificateExportRefusals, FilesInMemoryCount) {
  const TempDir disk, memory("/dev/shm");
  if (!hs::util::on_tmpfs(memory.path().string()) || hs::util::on_tmpfs(disk.path().string()))
    GTEST_SKIP() << "needs a tmpfs at /dev/shm and a temporary directory on a disk";
  const CsrMatrix<double> a = hs::test::laplacian_2d<double>(300, 300);
  const auto solve_with = [&](const TempDir& dir, double gib) {
    hs::SolverConfig cfg = nearest(dir.path() / "claim", 1.0, 2);
    cfg.memory_budget_gb = static_cast<double>(hs::current_rss_bytes()) / 1073741824.0 + gib;
    return hs::solve(a, nullptr, cfg).report.certificate_export.written;
  };
  for (double gib = 0.05;; gib += 0.02) {
    ASSERT_LT(gib, 1.0);
    try {
      EXPECT_TRUE(solve_with(disk, gib));
    } catch (const hs::Error& e) {
      ASSERT_EQ(e.code(), hs::Error::Code::OutOfMemoryBudget) << e.what();
      continue;
    }
    EXPECT_EQ(code_of([&] { solve_with(memory, gib); }, "tmpfs"),
              hs::Error::Code::OutOfMemoryBudget);
    break;
  }
  EXPECT_TRUE(solve_with(memory, 2.0));
}

TEST_F(CertificateExportRefusals, DirectoriesInUse) {
  using Code = hs::Error::Code;
  const TempDir dir;
  const CsrMatrix<double> a = hs::test::laplacian_2d<double>(20, 20);
  const fs::path used = dir.path() / "used";
  fs::create_directory(used);
  export_one<double>(a, nullptr, nearest(used, 1.0, 5));  // an empty directory is fine
  const auto before = names_in(used);
  const auto stamp = fs::last_write_time(used / "claim.json");
  EXPECT_EQ(code_of([&] { hs::solve<double>(a, nullptr, nearest(used, 1.0, 5)); },
                    "not an empty directory"),
            Code::Io);
  EXPECT_EQ(names_in(used), before);
  EXPECT_EQ(fs::last_write_time(used / "claim.json"), stamp);
  std::ofstream(dir.path() / "file") << "x";
  EXPECT_EQ(code_of([&] { hs::solve<double>(a, nullptr, nearest(dir.path() / "file", 1.0, 5)); },
                    "not an empty"),
            Code::Io);
  EXPECT_EQ(
      code_of([&] { hs::solve<double>(a, nullptr, nearest(dir.path() / "file" / "x", 1.0, 5)); },
              "cannot create"),
      Code::Io);
  if (::geteuid() != 0) {
    const fs::path locked = dir.path() / "locked";
    fs::create_directory(locked);
    ::chmod(locked.c_str(), 0500);
    EXPECT_EQ(
        code_of([&] { hs::solve<double>(a, nullptr, nearest(locked, 1.0, 5)); }, "cannot write"),
        Code::Io);
    ::chmod(locked.c_str(), 0700);
  }
}

// A file size limit stands in for a full disk: the solution is returned, the report says why there
// is no claim, and no part of one is left.
TEST_F(CertificateExportFailures, FullDiskKeepsTheSolution) {
  const TempDir dir;
  const CsrMatrix<double> a = hs::test::laplacian_2d<double>(40, 41);
  for (const bool secure : {false, true}) {
    hs::SolverConfig cfg = nearest(dir.path() / "claim", 1.0, 5);
    cfg.secure = secure;
    const auto before = ::signal(SIGXFSZ, SIG_IGN);
    rlimit old{};
    ASSERT_EQ(::getrlimit(RLIMIT_FSIZE, &old), 0);
    rlimit small = old;
    small.rlim_cur = 100000;
    ASSERT_EQ(::setrlimit(RLIMIT_FSIZE, &small), 0);
    const auto sol = hs::solve<double>(a, nullptr, cfg);
    ASSERT_EQ(::setrlimit(RLIMIT_FSIZE, &old), 0);
    ::signal(SIGXFSZ, before);
    EXPECT_TRUE(sol.report.success);
    EXPECT_EQ(sol.eigenvalues.size(), 5u);
    const auto& e = sol.report.certificate_export;
    EXPECT_FALSE(e.written);
    EXPECT_NE(e.note.find("not written"), std::string::npos) << e.note;
    EXPECT_EQ(e.note.find('/') != std::string::npos, !secure) << e.note;  // secure: no paths
    EXPECT_FALSE(fs::exists(dir.path() / "claim"));
  }
}

// The certificate does not pass (its counts are made to fail): no claim.
TEST_F(CertificateExportFailures, NoClaimWithoutAPassedCertificate) {
  const TempDir dir;
  const CsrMatrix<double> a = hs::test::laplacian_2d<double>(20, 21);
  hs::SolverConfig cfg = nearest(dir.path() / "claim", 1.0, 5);
  cfg.certificate_fault_count = 1 + 2 + 16;  // both sources of counts
  const auto sol = hs::solve<double>(a, nullptr, cfg);
  EXPECT_FALSE(sol.report.certificate.passed);
  EXPECT_FALSE(sol.report.certificate_export.written);
  EXPECT_NE(sol.report.certificate_export.note.find("did not pass"), std::string::npos);
  EXPECT_FALSE(fs::exists(dir.path() / "claim"));
}

// The slices lost one pair, or a pair misses the tolerance: the solve fails, and no claim covers
// what was asked for. What the certificate still states is another window, and right; the claim is
// that one.
TEST_F(CertificateExportFailures, NoClaimForAnIncompleteWindow) {
  const CsrMatrix<double> a = hs::test::laplacian_2d<double>(20, 21);
  for (const bool lost : {true, false}) {
    const TempDir dir;
    hs::SolverConfig cfg = nearest(dir.path() / "claim", 1.0, 5);
    cfg.target.mode = hs::TargetMode::Interval;
    cfg.target.lower = 0.9;
    cfg.target.upper = 1.4;
    if (lost) {  // and no factorization to find it again
      cfg.certificate_fault_drop = 1;
      cfg.certificate_fault_count = hs::driver::kFaultRefactorization;
    } else {
      cfg.tol = 1e-18;
    }
    const auto sol = hs::solve<double>(a, nullptr, cfg);
    EXPECT_FALSE(sol.report.success);
    const auto& cert = sol.report.certificate;
    EXPECT_EQ(sol.report.certificate_export.written, cert.passed)
        << sol.report.certificate_export.note;
    EXPECT_EQ(fs::exists(dir.path() / "claim"), cert.passed);
    if (cert.passed) {
      const Claim c = read_claim<double>(dir.path() / "claim", a, nullptr);
      EXPECT_EQ(c.count, cert.count_found);
      EXPECT_FALSE(c.lower <= cfg.target.lower && c.upper >= cfg.target.upper);
      const auto all = hs::test::laplacian_2d_eigenvalues(20, 21);
      EXPECT_EQ(cert.count_found, std::count_if(all.begin(), all.end(), [&](double l) {
                  return l > cert.lower && l < cert.upper;
                }));
      EXPECT_FALSE(cert.lower <= cfg.target.lower && cert.upper >= cfg.target.upper);
    }
  }
}

// The solution handed to the export lost a pair, which the certificate cannot know: no claim.
TEST_F(CertificateExportFailures, NoClaimForPairsThatAreNotThere) {
  const CsrMatrix<double> a = hs::test::laplacian_2d<double>(20, 21);
  const hs::ShiftedPencil<double> pencil(a, nullptr);
  for (const index_t lost : {0, 1}) {
    const TempDir dir;
    hs::SolverConfig cfg = nearest(dir.path() / "claim", 1.0, 5);
    hs::driver::ClaimExport claim(cfg, /*helpers=*/false);
    const std::string kept = std::exchange(cfg.export_certificate, "");
    hs::Solution<double> sol = hs::solve<double>(a, nullptr, cfg);
    ASSERT_TRUE(sol.report.success);
    const auto cert = sol.report.certificate;
    cfg.export_certificate = kept;
    sol.eigenvalues.resize(5 - static_cast<std::size_t>(lost));
    hs::DenseMatrix<double> x(a.nrows, 5 - lost);
    for (index_t j = 0; j < x.cols(); ++j) std::copy_n(sol.eigenvectors.col(j), a.nrows, x.col(j));
    sol.eigenvectors = std::move(x);
    hs::SolveReport rep;
    rep.scale = sol.report.scale;
    hs::driver::PhaseClock clock;
    hs::driver::Ctx c{cfg, nullptr, rep, clock};
    auto fac = hs::make_mumps_factorization<double>(hs::driver::factor_options_from(cfg, 1000.0));
    fac->analyze(pencil, 1.0, -cert.lower);
    const auto below = [&](double s) {
      EXPECT_TRUE(fac->factorize(1.0, -s));
      return fac->inertia().neg;
    };
    const index_t lower = below(cert.lower), upper = below(cert.upper);
    ASSERT_EQ(upper - lower, 5);
    claim.set_windows({{{cert.lower, lower}, {cert.upper, upper}}}, 5 - lost);
    claim.finish(c, pencil, fac, sol);
    EXPECT_EQ(rep.certificate_export.written, lost == 0) << rep.certificate_export.note;
    if (lost > 0) {
      EXPECT_NE(rep.certificate_export.note.find("lie in it"), std::string::npos);
    }
  }
}

// The environment's MUMPS cannot give its factors: said before the solve, nothing is left behind.
TEST(CertificateExportConfig, RefusedWithoutThePatchedMumps) {
  const std::string why = hs::test::factor_view_obstacle();
  if (why.empty()) GTEST_SKIP() << "this MUMPS can give its factors";
  const TempDir dir;
  const CsrMatrix<double> a = hs::test::laplacian_2d<double>(20, 20);
  EXPECT_EQ(code_of([&] { hs::solve(a, nullptr, nearest(dir.path() / "claim", 1.0, 5)); }, why),
            hs::Error::Code::Unsupported);
  EXPECT_FALSE(fs::exists(dir.path() / "claim"));
}

TEST(CertificateExportConfig, RoundTrip) {
  EXPECT_EQ(hs::SolverConfig{}.export_certificate, "");
  const hs::SolverConfig cfg = hs::parse_config(R"({"export_certificate": "out/claim"})");
  EXPECT_EQ(cfg.export_certificate, "out/claim");
  EXPECT_EQ(hs::parse_config(hs::config_to_json(cfg)).export_certificate, "out/claim");
  EXPECT_THROW(hs::parse_config(R"({"export_certificate": true})"), hs::Error);
}

}  // namespace
