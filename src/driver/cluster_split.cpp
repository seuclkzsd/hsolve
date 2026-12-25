// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// See cluster_split.hpp.
#include "driver/cluster_split.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "hsolve/error.hpp"

namespace hs::driver {

namespace {

/// Vectors that factor_resolution() solves for at most: one solve of one block.
constexpr std::size_t kResolutionVectors = 4;
/// Distances to the ends of a bracket that differ by more than this are halved in the logarithm.
constexpr double kGraded = 16.0;
/// Interpolated points keep this fraction of the bracket away from its ends.
constexpr double kInset = 0.1;

/// The next point to count in the bracket (lo, hi).
double next_point(const SplitPoint& lo, const SplitPoint& hi, const SplitProblem& p, bool halve) {
  double s = 0.0, best = kGraded;
  for (const double c : {p.centre, 0.0}) {
    // The bracket seen from c: the side that reaches farther, from `near` (at least the width that
    // is not split) to `far`.
    const bool up = hi.s - c >= c - lo.s;
    const double far = up ? hi.s - c : c - lo.s;
    const double near = std::max(up ? lo.s - c : c - hi.s, p.width);
    if (!(far > best * near)) continue;
    best = far / near;
    s = up ? c + std::sqrt(near) * std::sqrt(far) : c - std::sqrt(near) * std::sqrt(far);
  }
  if (best > kGraded && s > lo.s && s < hi.s) return s;
  double t = 0.5;
  if (!halve) {
    const double g = 0.5 * (static_cast<double>(p.g_lo) + static_cast<double>(p.g_hi));
    t = (g - static_cast<double>(lo.nu)) / static_cast<double>(hi.nu - lo.nu);
    t = std::clamp(t, kInset, 1.0 - kInset);
  }
  return lo.s + t * (hi.s - lo.s);
}

}  // namespace

SplitResult split_search(const SplitProblem& p,
                         const std::function<SplitPoint(double s, double room)>& count) {
  if (!(p.width > 0.0 && std::isfinite(p.lo.s) && std::isfinite(p.hi.s) && p.lo.s < p.hi.s &&
        p.g_lo <= p.g_hi && p.lo.nu <= p.g_hi && p.hi.nu >= p.g_lo &&
        (p.lo.nu < p.g_lo || p.hi.nu > p.g_hi)))
    HS_THROW(Internal, "split_search: the bracket does not enclose the counts wanted");
  SplitResult r;
  r.lo = p.lo;
  r.hi = p.hi;
  bool halve = false;
  while (r.hi.s - r.lo.s > p.width && r.counts < p.max_counts) {
    const double s = next_point(r.lo, r.hi, p, halve);
    if (!(s > r.lo.s && s < r.hi.s)) break;  // neighbours in double precision
    const SplitPoint q = count(s, 0.25 * std::min(s - r.lo.s, r.hi.s - s));
    ++r.counts;
    if (q.nu >= p.g_lo && q.nu <= p.g_hi) {
      r.split = true;
      r.cut = q;
      return r;
    }
    if (!(q.s > r.lo.s && q.s < r.hi.s)) break;  // no count is possible inside: K is singular there
    halve = q.nu == r.lo.nu || q.nu == r.hi.nu;
    (q.nu < p.g_lo ? r.lo : r.hi) = q;
  }
  return r;
}

template <class T>
double factor_resolution(const ShiftedPencil<T>& pencil, SparseFactorization<T>* fac, double s,
                         const DenseMatrix<T>& x, const std::vector<index_t>& cols) {
  constexpr double u = 0.5 * std::numeric_limits<double>::epsilon();
  const CsrMatrix<T>& a = pencil.a();
  const CsrMatrix<T>* b = pencil.b();
  const index_t n = pencil.order();
  const auto len = static_cast<std::size_t>(n);
  const std::size_t m = std::min(cols.size(), kResolutionVectors);
  if (m == 0) return 0.0;
  DenseMatrix<T> y(n, static_cast<index_t>(m));
  std::vector<double> diag(len, 1.0);  // diag(B)
  // y = B x, row by row
#pragma omp parallel for schedule(static)
  for (index_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < m; ++j) {
      const T* v = x.col(cols[j * cols.size() / m]);
      T sum = b ? T(0) : v[i];
      if (b)
        for (index_t q = b->rowptr[i]; q < b->rowptr[i + 1]; ++q)
          sum += b->values[q] * v[b->colind[q]];
      y(i, static_cast<index_t>(j)) = sum;
    }
    if (b)
      for (index_t q = b->rowptr[i]; q < b->rowptr[i + 1]; ++q)
        if (b->colind[q] == i) diag[static_cast<std::size_t>(i)] = std::real(b->values[q]);
  }
  DenseMatrix<T> rhs = y;
  if (fac) {
    fac->solve(y.data(), static_cast<index_t>(m), n);
  } else {
    for (std::size_t j = 0; j < m; ++j)
      std::copy(x.col(cols[j * cols.size() / m]), x.col(cols[j * cols.size() / m]) + n,
                y.col(static_cast<index_t>(j)));
  }
  double rho = 0.0;
  std::vector<double> res(len), rounding(len), energy(len);
  for (std::size_t j = 0; j < m; ++j) {
    const T* v = y.col(static_cast<index_t>(j));
    const T* f = rhs.col(static_cast<index_t>(j));
#pragma omp parallel for schedule(static)
    for (index_t i = 0; i < n; ++i) {
      T av(0), bv = b ? T(0) : v[i];
      double w = 0.0, wb = b ? 0.0 : std::abs(v[i]);
      for (index_t q = a.rowptr[i]; q < a.rowptr[i + 1]; ++q) {
        av += a.values[q] * v[a.colind[q]];
        w += std::abs(a.values[q]) * std::abs(v[a.colind[q]]);
      }
      if (b)
        for (index_t q = b->rowptr[i]; q < b->rowptr[i + 1]; ++q) {
          bv += b->values[q] * v[b->colind[q]];
          wb += std::abs(b->values[q]) * std::abs(v[b->colind[q]]);
        }
      const auto k = static_cast<std::size_t>(i);
      res[k] = fac ? std::abs(f[i] - (av - T(s) * bv)) : 0.0;
      rounding[k] = u * (w + std::abs(s) * wb);
      energy[k] = std::real(conj_if(v[i]) * bv);
    }
    double r2 = 0.0, w2 = 0.0, v2 = 0.0, vbv = 0.0, r_max = 0.0, w_max = 0.0, v_max = 0.0;
    for (std::size_t k = 0; k < len; ++k) {
      const double d = std::sqrt(diag[k]);
      const double rk = res[k] / d, wk = rounding[k] / d, vk = std::abs(v[k]) * d;
      r2 += rk * rk;
      w2 += wk * wk;
      v2 += vk * vk;
      vbv += energy[k];
      r_max = std::max(r_max, rk);
      w_max = std::max(w_max, wk);
      v_max = std::max(v_max, vk);
    }
    const double stretch = v2 / vbv;  // ||D^1/2 y||^2 / y^H B y
    const double in_2 = stretch * (std::sqrt(r2) + std::sqrt(w2)) / std::sqrt(v2);
    const double in_max = stretch * (r_max + w_max) / v_max;
    for (const double c : {in_2, in_max})
      if (std::isfinite(c)) rho = std::max(rho, c);
  }
  return rho;
}

#define HS_INSTANTIATE_RESOLUTION(T)                                                             \
  template double factor_resolution<T>(const ShiftedPencil<T>&, SparseFactorization<T>*, double, \
                                       const DenseMatrix<T>&, const std::vector<index_t>&);
HS_FOR_EACH_SCALAR(HS_INSTANTIATE_RESOLUTION)
#undef HS_INSTANTIATE_RESOLUTION

}  // namespace hs::driver
