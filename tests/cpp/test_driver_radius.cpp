// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Nearest target beside a zero band: the search for the radius of the solved disk (radius_search,
// DESIGN §3.6-9). The factorizations are counted, so a search that wastes them fails here without
// any timing; every solve also has to return the exact eigenvalues and pass its certificate.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <nlohmann/json.hpp>
#include <set>
#include <string>
#include <vector>

#include "driver/radius_search.hpp"
#include "hsolve/log.hpp"
#include "hsolve/solver.hpp"
#include "support/fixtures.hpp"
#include "support/temp_path.hpp"

namespace {

using hs::cplx;
using hs::index_t;
using hs::driver::RadiusChoice;
using hs::driver::RadiusProblem;

// ------------------------------------------------------------ the rule on made-up spectra

// Runs the search on the distances d (any order) and checks what holds for every spectrum and all
// hints, however wrong: distinct radii >= least, and a disk that holds min(k, total) eigenvalues.
RadiusChoice search(RadiusProblem p, std::vector<double> d) {
  std::sort(d.begin(), d.end());
  p.total = static_cast<index_t>(d.size());
  std::set<double> seen;
  auto inside = [&](double r) {
    EXPECT_GE(r, p.least);
    EXPECT_TRUE(seen.insert(r).second) << "radius " << r << " counted twice";
    return static_cast<index_t>(std::upper_bound(d.begin(), d.end(), r) - d.begin());
  };
  const RadiusChoice c = hs::driver::search_radius(p, inside);
  EXPECT_EQ(c.radii, static_cast<int>(seen.size()));
  EXPECT_EQ(c.inside, static_cast<index_t>(std::upper_bound(d.begin(), d.end(), c.r) - d.begin()));
  EXPECT_GE(c.inside, std::min(p.k, p.total));
  return c;
}

// Radii that doubling from r0 needs until the disk holds k eigenvalues (the rule of hsolve 1.1.0).
int doubling(double r0, double dk) {
  return dk <= r0 ? 1 : 1 + static_cast<int>(std::ceil(std::log2(dk / r0)));
}

std::vector<double> weyl(double first, int n) {  // spacing of a 3-D operator: count(r) ~ r^1.5
  std::vector<double> d;
  for (int i = 1; i <= n; ++i) d.push_back(first * std::pow(i, 2.0 / 3.0));
  return d;
}

RadiusProblem problem(index_t k, double least, double reach, double slack = 4.0) {
  RadiusProblem p;
  p.k = k;
  p.least = least;
  p.reach = reach;
  p.slack = slack;
  return p;
}

TEST(RadiusSearch, GoodHintsNeedOneRadius) {
  const auto d = weyl(50.0, 5000);
  for (index_t k : {1, 3, 10, 100}) {
    auto p = problem(k, 1e-6, 2e4);
    p.hints.assign(d.begin(), d.begin() + std::min<index_t>(2 * k, 5000));
    auto c = search(p, d);
    EXPECT_EQ(c.radii, 1) << k;
    EXPECT_LE(c.inside, k + std::max<index_t>(2, k / 5)) << k;
    for (auto& h : p.hints) h *= 1.02;  // rough Ritz values: a little too far
    c = search(p, d);
    EXPECT_EQ(c.radii, 1) << k;
    EXPECT_LE(c.inside, k + std::max<index_t>(2, k / 5)) << k;
  }
}

TEST(RadiusSearch, WithoutHintsNeverMoreRadiiThanDoubling) {
  // The k-th eigenvalue 0 to 12 decades beyond the smallest radius; the end of the spectrum known
  // or badly underestimated.
  for (int decade = 0; decade <= 12; ++decade)
    for (index_t k : {1, 10, 40})
      for (double reach_factor : {400.0, 1e-3}) {
        const double first = 5e-6 * std::pow(10.0, decade);
        const auto d = weyl(first, 3000);
        const auto p = problem(k, 4e-6, first * reach_factor);
        const auto c = search(p, d);
        const double dk = d[static_cast<std::size_t>(k - 1)];
        EXPECT_LE(c.radii, std::max(4, doubling(p.least, dk))) << "10^" << decade << ", k = " << k;
        EXPECT_LE(c.radii, 14) << "10^" << decade << ", k = " << k;
        EXPECT_LE(c.inside, k + 80) << "10^" << decade << ", k = " << k;
      }
}

TEST(RadiusSearch, WrongHintsCostRadiiOnly) {
  const auto d = weyl(50.0, 5000);
  for (double factor : {1e-6, 1e-2, 0.5, 3.0, 30.0, 1e3, 1e9}) {
    auto p = problem(10, 1e-6, 2e4);
    for (int i = 0; i < 10; ++i) p.hints.push_back(factor * d[static_cast<std::size_t>(i)]);
    const auto c = search(p, d);  // checks that k eigenvalues are inside
    EXPECT_LE(c.radii, 12) << factor;
    EXPECT_LE(c.inside, 60) << factor;
  }
}

TEST(RadiusSearch, GradedSpectra) {
  // A few tiny eigenvalues just above the band and a few huge ones at the far end, around the bulk:
  // the k-th is a tiny one, one of the bulk, or a huge one.
  std::vector<double> d = {1e-5, 2e-4, 3e-2};
  for (double x : weyl(50.0, 2000)) d.push_back(x);
  for (int i = 1; i <= 5; ++i) d.push_back(1e9 * i);
  for (index_t k : {1, 3, 4, 10, 2000, 2004}) {
    const auto c = search(problem(k, 4e-6, 6e9), d);
    EXPECT_LE(c.radii, 14) << k;
    EXPECT_LE(c.inside, k + 80) << k;
  }
}

TEST(RadiusSearch, ClusterAtTheKthIsTakenWhole) {
  // 1000 eigenvalues within 1e-9 of each other: no radius splits them, and the search must notice.
  std::vector<double> d;
  for (int i = 0; i < 1000; ++i) d.push_back(100.0 * (1.0 + 1e-12 * i));
  for (int i = 1; i <= 50; ++i) d.push_back(1000.0 * i);
  const auto c = search(problem(10, 1e-6, 6e4), d);
  EXPECT_EQ(c.inside, 1000);
  EXPECT_LE(c.radii, 30);  // far cheaper than the 990 pairs that a split would have saved
}

TEST(RadiusSearch, KthJustBeforeACluster) {
  // The k-th eigenvalue closer to a cluster of 1500 than the first radius resolves in the hints
  // (rough Ritz values pull copies of one eigenvalue that far apart). Accurate hints still end the
  // disk between the two, as the rule of hsolve 1.1.0 did; rough ones may not, and only cost radii.
  for (double gap : {1e-5, 1e-4, 1e-3}) {
    std::vector<double> d;
    for (int i = 1; i <= 10; ++i) d.push_back(10.0 * i);
    for (int i = 0; i < 1500; ++i) d.push_back(100.0 * (1.0 + gap) * (1.0 + 1e-9 * i));
    auto p = problem(10, 1e-6, 6e4);
    p.hints.assign(d.begin(), d.begin() + 15);
    auto c = search(p, d);
    EXPECT_EQ(c.inside, 10) << gap;
    EXPECT_LE(c.radii, 2) << gap;
    for (auto& h : p.hints) h *= 1.01;
    EXPECT_LE(search(p, d).radii, 20) << gap;
  }
}

TEST(RadiusSearch, FewerThanK) {
  const auto c = search(problem(10, 1e-6, 100.0), {1.0, 2.0, 3.0});
  EXPECT_EQ(c.inside, 3);
  EXPECT_LE(c.radii, 8);
  const auto none = search(problem(10, 1e-6, 100.0), {});
  EXPECT_EQ(none.inside, 0);
  EXPECT_EQ(none.radii, 1);
}

TEST(RadiusSearch, ContradictoryCountsEnd) {
  auto p = problem(10, 1e-6, 100.0);
  p.total = 50;
  const auto c = hs::driver::search_radius(p, [](double) { return index_t{0}; });
  EXPECT_LE(c.radii, hs::driver::kMaxRadii);
  EXPECT_EQ(c.inside, 0);
}

// ------------------------------------------------------------------------------- the solver

struct Counts {
  int counted = 0, inferred = 0;
  int probes = 0, probes_in_band = 0;  // rough runs beside the band; those that met a null space
  int handed_over = 0;                 // windowed solves
  index_t op_applies = 0;
  int after_refusal = 0;  // factorizations for what the verdict asked for
};

// hs::solve with a log, and what the events of that log count.
template <class T>
hs::Solution<T> solve_logged(const hs::CsrMatrix<T>& a, const hs::SolverConfig& cfg,
                             Counts& counts) {
  const std::string path = hs::test::temp_dir() + "/hs_radius_" +
                           ::testing::UnitTest::GetInstance()->current_test_info()->name() +
                           ".jsonl";
  hs::Solution<T> sol;
  {
    hs::Logger log(0, path);
    sol = hs::solve(a, static_cast<const hs::CsrMatrix<T>*>(nullptr), cfg, &log);
  }
  std::ifstream in(path);
  for (std::string line; std::getline(in, line);) {
    const auto e = nlohmann::json::parse(line);
    if (e.value("event", "") == "count") ++counts.counted;
    if (e.value("event", "") == "count_inferred") ++counts.inferred;
    if (e.value("event", "") == "radius_search") ++counts.handed_over;
    if (e.value("event", "") == "settle") counts.after_refusal = e.at("factorizations").get<int>();
    if (e.value("event", "") == "null_space_probe") {
      ++counts.probes;
      counts.probes_in_band += e.at("in_band").get<bool>() ? 1 : 0;
    }
  }
  counts.op_applies = sol.report.op_applies;
  return sol;
}

hs::SolverConfig near_band(double sigma, index_t k, double zero_filter_tol) {
  hs::SolverConfig cfg;
  cfg.tol = 1e-10;
  cfg.threads = 2;
  cfg.memory_budget_gb = 4.0;
  cfg.target.sigma = sigma;
  cfg.target.k = k;
  cfg.zero_filter_tol = zero_filter_tol;
  return cfg;
}

std::vector<double> nearest(std::vector<double> lam, double sigma, index_t k, double band) {
  lam.erase(std::remove_if(lam.begin(), lam.end(), [&](double l) { return std::abs(l) <= band; }),
            lam.end());
  std::stable_sort(lam.begin(), lam.end(),
                   [&](double x, double y) { return std::abs(x - sigma) < std::abs(y - sigma); });
  lam.resize(std::min(lam.size(), static_cast<std::size_t>(k)));
  return lam;
}

// Solves and checks eigenvalues, certificate and window; returns the counts.
template <class T>
Counts check_solve(const std::vector<double>& lam, double sigma, index_t k, double zft,
                   double scale, const std::string& what) {
  // Blocks of 4 consecutive eigenvalues: magnitudes that differ widely are kept in blocks of their
  // own, or the huge ones would drown the small ones in rounding.
  const auto a = hs::test::prescribed_spectrum<T>(lam, 4, 71);
  Counts counts;
  const auto sol = solve_logged(a, near_band(sigma, k, zft), counts);
  const auto& r = sol.report;
  EXPECT_TRUE(r.success) << what;
  EXPECT_TRUE(r.certificate.performed && r.certificate.passed && r.certificate.rigorous) << what;
  EXPECT_EQ(r.certificate.count_inertia, r.certificate.count_found) << what;
  auto want = nearest(lam, sigma, k, zft * scale);
  auto got = sol.eigenvalues;
  std::sort(want.begin(), want.end());
  std::sort(got.begin(), got.end());
  EXPECT_EQ(got.size(), want.size()) << what;
  for (std::size_t i = 0; i < std::min(got.size(), want.size()); ++i)
    EXPECT_NEAR(got[i], want[i], 1e-9 * std::max(1.0, std::abs(want[i]))) << what << ", pair " << i;
  // The certified window holds every returned pair, and its count is the true one.
  index_t inside = 0;
  for (double l : lam)
    inside +=
        l > r.certificate.lower && l < r.certificate.upper && std::abs(l) > zft * scale ? 1 : 0;
  EXPECT_EQ(r.certificate.count_inertia, inside) << what;
  EXPECT_LE(inside, k + std::max<index_t>(12, k / 2)) << what << ": eigenvalues computed in excess";
  EXPECT_LE(r.factor_stats.factorizations, counts.counted + 3 + counts.after_refusal) << what;
  return counts;
}

std::vector<double> bulk_with_null_space(int zeros) {
  std::vector<double> lam(static_cast<std::size_t>(zeros), 0.0);
  for (int i = 1; i <= 400; ++i) lam.push_back(10.0 + 0.5 * i);  // 10.5 .. 210
  return lam;
}

TEST(NearestBesideZeroBand, CountsDoNotGrowWithTheGap) {
  // The k-th eigenvalue lies 1e8 half-widths of the band away. Doubling the radius from the band's
  // width took about 30 radii of two counts each; a semidefinite A needs none below the band.
  const auto lam = bulk_with_null_space(200);
  const double band = 1e-9 * 210.0;
  for (double sigma : {0.0, 0.5 * band, -0.5 * band, 1.5 * band, -4.0 * band})
    for (index_t k : {1, 3, 10, 40}) {
      const std::string what =
          "sigma " + std::to_string(sigma / band) + " bands, k = " + std::to_string(k);
      const Counts c = check_solve<double>(lam, sigma, k, 1e-9, 210.0, what);
      EXPECT_LE(c.counted, k <= 10 ? 4 : 8) << what;  // both edges of the band, and the radius
      EXPECT_GE(c.inferred, 1) << what;
    }
}

TEST(NearestBesideZeroBand, NoPlainRunNextToANullSpace) {
  // Within kNearBand half-widths a rough run for one eigenvalue finds the null space, and the plain
  // run, which would collect k copies of it, is not made. In the band not even that is needed.
  const auto lam = bulk_with_null_space(200);
  const double band = 1e-9 * 210.0;
  for (double sigma : {0.9 * band, 1.1 * band, -30.0 * band}) {
    const std::string what = "sigma " + std::to_string(sigma / band) + " bands";
    const Counts c = check_solve<double>(lam, sigma, 10, 1e-9, 210.0, what);
    EXPECT_EQ(c.probes, std::abs(sigma) > band ? 1 : 0) << what;
    EXPECT_EQ(c.probes_in_band, c.probes) << what;
    EXPECT_EQ(c.handed_over, 1) << what;
    EXPECT_LE(c.op_applies, 400) << what;
  }
  // Nothing in the band, or an eigenvalue nearer to sigma beside it: the rough run must not hand
  // over. (That the certificate window then reaches the band is a matter for the plain run.)
  auto beside = bulk_with_null_space(0);
  beside.insert(beside.end(), {0.0, 0.0, 0.0, 0.0, 20.5 * band, 5.0, 6.0, 7.0});
  Counts c = check_solve<double>(beside, 20.0 * band, 1, 1e-9, 210.0, "an eigenvalue beside sigma");
  EXPECT_EQ(c.probes, 1);
  EXPECT_EQ(c.probes_in_band, 0);
  c = check_solve<double>(bulk_with_null_space(0), 20.0 * band, 10, 1e-9, 210.0, "no null space");
  EXPECT_EQ(c.probes, 1);
  EXPECT_EQ(c.probes_in_band, 0);
}

TEST(NearestBesideZeroBand, SigmaFurtherOut) {
  // Beyond kNearBand half-widths the plain run comes first and is handed over.
  const auto lam = bulk_with_null_space(200);
  for (double sigma : {1e-4, 1e-2, 1.0, -1.0}) {
    const Counts c =
        check_solve<double>(lam, sigma, 10, 1e-9, 210.0, "sigma " + std::to_string(sigma));
    EXPECT_LE(c.counted, 6) << sigma;
    EXPECT_EQ(c.probes, 0) << sigma;
    EXPECT_EQ(c.handed_over, 1) << sigma;
  }
}

TEST(NearestBesideZeroBand, GradedSpectra) {
  const auto bulk = bulk_with_null_space(200);
  const std::vector<double> tiny = {1e-4, 3e-3, 5e-2, 0.7}, huge = {1e8, 1.5e8, 2e8, 3e8};
  auto join = [](std::vector<double> a, const std::vector<double>& b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
  };
  for (index_t k : {2, 10}) {
    const std::string kk = ", k = " + std::to_string(k);
    EXPECT_LE(check_solve<double>(join(bulk, tiny), 0.0, k, 1e-8, 210.0, "tiny" + kk).counted, 6)
        << k;
    EXPECT_LE(check_solve<double>(join(bulk, huge), 0.0, k, 1e-13, 3e8, "huge" + kk).counted, 6)
        << k;
    EXPECT_LE(
        check_solve<double>(join(join(bulk, tiny), huge), 0.0, k, 1e-13, 3e8, "both" + kk).counted,
        6)
        << k;
  }
}

TEST(NearestBesideZeroBand, IndefiniteNeedsBothSides) {
  // Eigenvalues on both sides of the band: nothing may be inferred to be empty.
  auto lam = bulk_with_null_space(200);
  for (int i = 1; i <= 100; ++i) lam.push_back(-11.2 - 0.7 * i);
  for (double sigma : {0.0, 5.0, -5.0}) {
    const Counts c =
        check_solve<double>(lam, sigma, 10, 1e-9, 210.0, "sigma " + std::to_string(sigma));
    EXPECT_LE(c.counted, 10) << sigma;
  }
}

TEST(NearestBesideZeroBand, ComplexAndNoNullSpace) {
  const auto lam = bulk_with_null_space(200);
  EXPECT_LE(check_solve<cplx>(lam, 0.0, 10, 1e-9, 210.0, "complex").counted, 5);
  const auto regular = bulk_with_null_space(0);
  EXPECT_LE(check_solve<double>(regular, 0.0, 10, 1e-9, 210.0, "no null space").counted, 5);
  EXPECT_LE(check_solve<cplx>(regular, 0.0, 10, 1e-9, 210.0, "complex, no null space").counted, 5);
  EXPECT_LE(check_solve<double>(regular, 0.0, 10, 0.0, 210.0, "band {0}, no null space").counted,
            5);
}

TEST(NearestBesideZeroBand, FewerThanKOutsideTheBand) {
  std::vector<double> lam(300, 0.0);
  for (double l : {0.5, 0.7, 1.1, 1.9, 2.0, 2.0, 3.0, 9.0}) lam.push_back(l);
  const auto a = hs::test::prescribed_spectrum<double>(lam, 4, 72);
  Counts counts;
  const auto sol = solve_logged(a, near_band(0.0, 10, 1e-8), counts);
  EXPECT_FALSE(sol.report.success);
  EXPECT_TRUE(sol.report.certificate.passed);
  EXPECT_EQ(sol.eigenvalues.size(), 8u);
  EXPECT_LE(counts.counted, 4);
}

TEST(NearestBesideZeroBand, InferredWindowEndIsNamedInTheCertificate) {
  Counts counts;
  const auto a = hs::test::prescribed_spectrum<double>(bulk_with_null_space(200), 4, 73);
  const auto sol = solve_logged(a, near_band(0.0, 10, 1e-9), counts);
  const auto& cert = sol.report.certificate;
  EXPECT_NE(cert.note.find("follows from equal counts around it"), std::string::npos) << cert.note;
  EXPECT_LT(cert.lower, 0.0);
  EXPECT_NEAR(cert.lower, -cert.upper, 1e-9 * cert.upper);
}

// The shift on a multiple eigenvalue beside the band, where factors are made without null-pivot
// detection, and one pair that the first run misses: the band's probe and hand-over and the
// deflated rerun meet in one solve.
template <class T>
void rerun_at_a_multiple_eigenvalue() {
  const double band = 1e-9 * 210.0;
  for (const double sigma : {3.0 * band, 50.0 * band, 1e-3, 2.0, -1.0, 30.0})
    for (const int copies : {2, 9}) {
      SCOPED_TRACE("sigma " + std::to_string(sigma / band) + " bands, " + std::to_string(copies) +
                   " copies");
      std::vector<double> lam = bulk_with_null_space(200);
      lam.erase(std::remove(lam.begin(), lam.end(), sigma), lam.end());
      lam.insert(lam.end(), static_cast<std::size_t>(copies), sigma);
      const auto a = hs::test::prescribed_spectrum<T>(lam, 4, 75);
      auto cfg = near_band(sigma, static_cast<index_t>(copies) + 2, 1e-9);
      cfg.certificate_fault_drop = 1;
      Counts counts;
      const auto sol = solve_logged(a, cfg, counts);
      const auto& cert = sol.report.certificate;
      EXPECT_TRUE(sol.report.success);
      EXPECT_TRUE(cert.passed && cert.rigorous);
      EXPECT_EQ(cert.count_inertia, cert.count_found);
      auto want = nearest(lam, sigma, cfg.target.k, band);
      auto got = sol.eigenvalues;
      std::sort(want.begin(), want.end());
      std::sort(got.begin(), got.end());
      ASSERT_EQ(got.size(), want.size());
      for (std::size_t i = 0; i < got.size(); ++i) EXPECT_NEAR(got[i], want[i], 1e-9 * 210.0);
    }
}

TEST(NearestBesideZeroBand, RerunAtAMultipleEigenvalue) {
  rerun_at_a_multiple_eigenvalue<double>();
  rerun_at_a_multiple_eigenvalue<cplx>();
}

TEST(NearestBesideZeroBand, CountsOnAnInertiaCounter) {
  // The counts leave no factorization at the band's edges: no Ritz values, the radius grows alone.
  auto cfg = near_band(0.0, 10, 1e-9);
  cfg.inertia_counter = hs::Toggle::On;
  Counts counts;
  const auto a = hs::test::prescribed_spectrum<double>(bulk_with_null_space(200), 4, 74);
  const auto sol = solve_logged(a, cfg, counts);
  EXPECT_TRUE(sol.report.success);
  EXPECT_TRUE(sol.report.certificate.passed);
  EXPECT_LE(counts.counted, 12);  // 1.1.0: 60
}

}  // namespace
