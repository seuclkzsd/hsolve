// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// See radius_search.hpp.
#include "driver/radius_search.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include "hsolve/error.hpp"

namespace hs::driver {

namespace {

/// Eigenvalues within r of the low end of a second-order operator's spectrum in 3-D grow like r^1.5
/// (Weyl); 1 in 2-D, 0.5 in 1-D. Exponents fitted to hints are kept within [0.5, 3].
constexpr double kPower = 1.5;
constexpr double kPowerMin = 0.5, kPowerMax = 3.0;
/// The first radius stays within this factor of the k-th hint.
constexpr double kBeyondHint = 1.1;
/// Hints closer than this (relative) to the k-th one are taken for copies of the same eigenvalue,
/// which rough Ritz values pull apart: the disk does not end between them.
constexpr double kHintGap = 2e-3;
/// When all the same the disk holds far too many eigenvalues, a gap this wide behind the k-th hint
/// is tried first: accurate hints then end the disk in front of a cluster at once.
constexpr double kHintGapLeast = 1e-6;
/// Shrinking goes on while the eigenvalues in excess cost more than this multiple of the counts
/// spent on shrinking, the next one included: all of them together then cost at most half of what
/// computing the excess at once would have.
constexpr double kShrinkGain = 2.0;
/// Interpolated radii keep this fraction of the bracket (in log r) away from its ends.
constexpr double kInset = 0.1;
/// A bracket narrower than this (in log r) is not split: its eigenvalues are a cluster, and an end
/// between them would be a poor shift.
constexpr double kClusterWidth = 1e-3;

/// The hints that can be distances, ascending.
std::vector<double> sorted_hints(const RadiusProblem& p) {
  std::vector<double> d;
  for (double h : p.hints)
    if (std::isfinite(h) && h > 0) d.push_back(h);
  std::sort(d.begin(), d.end());
  return d;
}

/// Mid-way between the want-th of the hints d and the next one more than `gap` (relative) farther;
/// 0 without such a pair.
double behind_hint(const std::vector<double>& d, index_t want, double gap) {
  if (want < 1) return 0.0;
  for (auto j = static_cast<std::size_t>(want); j < d.size(); ++j) {
    const double dk = d[static_cast<std::size_t>(want - 1)];
    if (d[j] > dk * (1.0 + gap)) return 0.5 * (dk + d[j]);
  }
  return 0.0;
}

double fitted_power(double r1, double n1, double r2, double n2) {
  if (!(n1 > 0 && n2 > n1 && r2 > r1)) return kPower;
  return std::clamp(std::log(n2 / n1) / std::log(r2 / r1), kPowerMin, kPowerMax);
}

}  // namespace

double first_radius(const RadiusProblem& p) {
  const std::vector<double> d = sorted_hints(p);
  const index_t want = std::min(p.k, p.total);
  const auto m = static_cast<index_t>(d.size());
  double r = p.least;
  if (want < 1) return r;
  if (m >= want) {
    r = kBeyondHint * d[static_cast<std::size_t>(want - 1)];
    if (const double gap = behind_hint(d, want, kHintGap); gap > 0) r = std::min(r, gap);
  } else if (m > 0) {
    const index_t half = (m + 1) / 2;
    const double power = fitted_power(d[static_cast<std::size_t>(half - 1)],
                                      static_cast<double>(half), d.back(), static_cast<double>(m));
    r = kBeyondHint * d.back() *
        std::pow(static_cast<double>(want) / static_cast<double>(m), 1.0 / power);
    if (p.reach > d.back()) r = std::min(r, p.reach);
  }
  return std::max(r, p.least);
}

RadiusChoice search_radius(const RadiusProblem& p, const std::function<index_t(double)>& inside) {
  if (!(p.least > 0) || !(p.slack > 0))
    HS_THROW(Internal, "search_radius: least and slack must be positive");
  struct Point {
    double r;
    double n;
  };
  const auto want = static_cast<double>(std::min(p.k, p.total));
  const double aim = want + 0.5 * p.slack;
  RadiusChoice c;
  Point in{0.5 * p.least, 0.0};  // too small; at first a radius that no search returns
  Point out{0.0, 0.0};           // suffices (r > 0: known)
  double same_out = 0.0;         // the largest radius counted with out's count
  double factor = 2.0;           // of the next growth
  int shrinks = 0, wasted = 0;   // counts made to shrink the disk; those that did not pay
  double gap = behind_hint(sorted_hints(p), std::min(p.k, p.total), kHintGapLeast);
  double r = first_radius(p);
  while (c.radii < kMaxRadii) {
    const auto n = static_cast<double>(inside(r));
    ++c.radii;
    if (n < want) {
      const Point before = in;
      in = {r, n};
      if (!(out.r > 0)) {
        double next = factor * r;
        if (factor == 2.0 && n > 0)
          next = std::max(kBeyondHint * r,
                          r * std::pow(aim / n, 1.0 / fitted_power(before.r, before.n, r, n)));
        if (n == 0 && factor == 4.0)  // nothing yet: a power law from the end of the spectrum
          next =
              std::max(next, p.reach * std::pow(want / static_cast<double>(p.total), 1.0 / kPower));
        if (r < p.reach) next = std::min(next, std::max(p.reach, kBeyondHint * r));
        factor = std::min(factor * factor, 65536.0);
        r = next;
        continue;
      }
      ++wasted;
    } else {
      if (out.r > 0 && out.n - n < p.slack) ++wasted;
      same_out = n == out.n ? std::max(same_out, out.r) : r;
      out = {r, n};
    }
    // The next shrinking count must pay, and be able to split the bracket.
    if (out.r <= p.least) break;
    const double excess = out.n - want;
    const double lo = std::log(in.r), hi = std::log(out.r), width = hi - lo;
    if (!(excess > kShrinkGain * p.slack * (wasted + 1))) break;
    if (gap > in.r && gap < out.r && gap >= p.least) {
      r = std::exchange(gap, 0.0);
      continue;
    }
    if (!(excess * width > kShrinkGain * p.slack)) break;
    if (width <= kClusterWidth) {
      if (same_out > out.r)
        out.r = std::sqrt(out.r * same_out);  // mid-way in the gap beside the cluster
      break;
    }
    double x = 0.5 * (lo + hi);
    if (shrinks % 2 == 0) {
      const double power = in.n > 0 ? std::log(out.n / in.n) / width : kPower;
      x = std::clamp(hi + std::log(aim / out.n) / power, lo + kInset * width, hi - kInset * width);
    }
    ++shrinks;
    r = std::max(std::exp(x), p.least);
  }
  c.r = out.r > 0 ? out.r : in.r;
  c.inside = static_cast<index_t>(out.r > 0 ? out.n : in.n);
  return c;
}

}  // namespace hs::driver
