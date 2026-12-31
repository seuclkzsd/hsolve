// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// See evidence.hpp. Compiled with -ffp-contract=off (double-double arithmetic).
#include "driver/evidence.hpp"

#include <omp.h>
#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <memory>
#include <new>
#include <nlohmann/json.hpp>
#include <numeric>

#include "driver/count_check.hpp"
#include "driver/norms.hpp"
#include "hsolve/factor.hpp"
#include "linalg/blas_lapack.hpp"

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define HS_EVIDENCE_X86 1
#endif

namespace hs::driver {

namespace {

constexpr double kUnit = 0.5 * std::numeric_limits<double>::epsilon();

/// The rounding unit of the real parts, for sums of products of T (Higham, Lemma 3.5).
template <class T>
constexpr double arithmetic_unit() {
  return is_complex_v<T> ? 2.8284271247461903 * kUnit : kUnit;
}

template <class T>
std::vector<double> diagonal_of(const CsrMatrix<T>& m) {
  std::vector<double> d(static_cast<std::size_t>(m.nrows), 0.0);
#pragma omp parallel for schedule(static)
  for (index_t i = 0; i < m.nrows; ++i)
    for (index_t p = m.rowptr[i]; p < m.rowptr[i + 1]; ++p)
      if (m.colind[p] == i) d[static_cast<std::size_t>(i)] += std::real(m.values[p]);
  return d;
}

template <class T>
bool diagonal_only(const CsrMatrix<T>& m) {
  bool only = true;
#pragma omp parallel for reduction(&& : only) schedule(static)
  for (index_t i = 0; i < m.nrows; ++i)
    for (index_t p = m.rowptr[i]; p < m.rowptr[i + 1]; ++p) only = only && m.colind[p] == i;
  return only;
}

/// The weights w_i <= theta b_ii of W (B >= W).
template <class T>
std::vector<double> weights(const CsrMatrix<T>* b, index_t n, double weight) {
  if (!b) return std::vector<double>(static_cast<std::size_t>(n), 1.0);
  std::vector<double> w = diagonal_of(*b);
  for (double& x : w) x *= weight * (1.0 - 4.0 * kUnit);
  return w;
}

// ------------------------------------------------------------------ residuals

/// The rows of A X - B X Lambda and B X for up to kBlock columns at once. A complex row of X is
/// stored as (-Im, Re, Im): the product with a number a is then Re(a) (Re, Im) + Im(a) (-Im, Re).
constexpr index_t kBlock = 16;

struct RowWork {
  const index_t *a_rows, *b_rows;  ///< b_rows == nullptr: B = I
  const std::int32_t *a_cols, *b_cols;
  const double *a_values, *b_values;
  int parts;  ///< 2 for complex numbers
  index_t p;  ///< columns
  const double* x;
  double lambda[2 * kBlock];
  const double* w;
  /// Per chunk of rows and column, sums of (|r| + noise)^2 / w, noise^2 / w, |r|^2, w |x|^2,
  /// (|B x| + noise)^2 / w, (noise of B x)^2 / w, |x|^2, |B x|^2.
  double* sums;
};
constexpr int kSums = 8;
constexpr index_t kChunkRows = 512;

#if defined(__GNUC__) || defined(__clang__)
#define HS_EVIDENCE_INLINE inline __attribute__((always_inline))
#else
#define HS_EVIDENCE_INLINE inline
#endif

/// (high + low) += a x, size += |a x|: the products and the sums of the high parts without error.
HS_EVIDENCE_INLINE void add_scaled(double a, const double* x, index_t m, double* high, double* low,
                                   double* size) {
#pragma omp simd
  for (index_t k = 0; k < m; ++k) {
    const double p = a * x[k], pe = std::fma(a, x[k], -p);
    const double s = high[k] + p, v = s - high[k];
    low[k] += ((high[k] - (s - v)) + (p - v)) + pe;
    size[k] += std::abs(p);
    high[k] = s;
  }
}

/// r_rows, bx_rows: the rows first, ..., last - 1, with p * parts numbers each.
HS_EVIDENCE_INLINE void residual_rows(const RowWork& k, index_t first, index_t last,
                                      double* r_rows, double* bx_rows, double* sums) {
  const index_t m = k.p * k.parts, stride = k.p * (k.parts == 2 ? 3 : 1);
  const index_t re = k.parts == 2 ? k.p : 0;
  alignas(64) double h1[2 * kBlock], l1[2 * kBlock], s1[2 * kBlock];
  alignas(64) double h2[2 * kBlock], l2[2 * kBlock], s2[2 * kBlock];
  alignas(64) double t[kSums][2 * kBlock];
  for (auto& row : t)
    for (double& value : row) value = 0.0;
  const auto product = [&](const index_t* rows, const std::int32_t* cols, const double* values,
                           index_t i, double* h, double* l, double* s)
#if defined(__GNUC__) || defined(__clang__)
                           __attribute__((always_inline))
#endif
  {
    for (index_t q = rows[i]; q < rows[i + 1]; ++q) {
      const double* x = k.x + static_cast<index_t>(cols[q]) * stride;
      add_scaled(values[q * k.parts], x + re, m, h, l, s);
      if (k.parts == 2) add_scaled(values[2 * q + 1], x, m, h, l, s);
    }
  };
  for (index_t i = first; i < last; ++i) {
    const double* x = k.x + i * stride + re;
    for (index_t j = 0; j < m; ++j) h1[j] = l1[j] = s1[j] = h2[j] = l2[j] = s2[j] = 0.0;
    product(k.a_rows, k.a_cols, k.a_values, i, h1, l1, s1);
    index_t terms = k.a_rows[i + 1] - k.a_rows[i];
    if (k.b_rows) {
      product(k.b_rows, k.b_cols, k.b_values, i, h2, l2, s2);
      terms = std::max(terms, k.b_rows[i + 1] - k.b_rows[i]);
    } else {
      for (index_t j = 0; j < m; ++j) h2[j] = x[j];
    }
    const double count = static_cast<double>(terms * k.parts + 2);
    const double g = 4.0 * count * count * kUnit * kUnit, w = k.w[i], inv = 1.0 / w;
    double *r = r_rows + (i - first) * m, *bx = bx_rows + (i - first) * m;
#pragma omp simd
    for (index_t j = 0; j < m; ++j) {
      const double lam = k.lambda[j];
      const double p = lam * h2[j], pe = std::fma(lam, h2[j], -p);
      const double s = h1[j] - p, v = s - h1[j];
      const double low = ((h1[j] - (s - v)) - (p + v)) - pe + (l1[j] - lam * l2[j]);
      const double value = s + low;
      const double noise = g * (s1[j] + std::abs(lam) * s2[j]) + 4.0 * kUnit * std::abs(value);
      const double by = h2[j] + l2[j], bnoise = g * s2[j];
      const double most = std::abs(value) + noise, bmost = std::abs(by) + bnoise;
      r[j] = value;
      bx[j] = by;
      t[0][j] += most * most * inv;
      t[1][j] += noise * noise * inv;
      t[2][j] += value * value;
      t[3][j] += x[j] * x[j] * w;
      t[4][j] += bmost * bmost * inv;
      t[5][j] += bnoise * bnoise * inv;
      t[6][j] += x[j] * x[j];
      t[7][j] += by * by;
    }
  }
  for (int q = 0; q < kSums; ++q)
    for (index_t j = 0; j < k.p; ++j)
      sums[q * k.p + j] = t[q][j] + (k.parts == 2 ? t[q][j + k.p] : 0.0);
}

void residual_rows_plain(const RowWork& k, index_t first, index_t last, double* r_rows,
                         double* bx_rows, double* sums) {
  residual_rows(k, first, last, r_rows, bx_rows, sums);
}

#ifdef HS_EVIDENCE_X86
/// The same operations in the same order (every product and sum rounded on its own): the same
/// numbers, eight times faster than with calls of fma().
__attribute__((target("avx2,fma"))) void residual_rows_fma(const RowWork& k, index_t first,
                                                           index_t last, double* r_rows,
                                                           double* bx_rows, double* sums) {
  residual_rows(k, first, last, r_rows, bx_rows, sums);
}
#endif

using RowsFunction = void (*)(const RowWork&, index_t, index_t, double*, double*, double*);
RowsFunction rows_function() {
#ifdef HS_EVIDENCE_X86
  if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) return residual_rows_fma;
#endif
  return residual_rows_plain;
}

/// One unit in the last place of a number, at most, in units of the number.
constexpr double kEntryUnit = 0x1p-52;

/// |x|^H |A| |x|.
template <class T>
double entry_sum(const CsrMatrix<T>& a, const T* x) {
  double sum = 0.0;
#pragma omp parallel for schedule(static) reduction(+ : sum)
  for (index_t i = 0; i < a.nrows; ++i) {
    const double xi = std::abs(x[i]);
    if (xi == 0.0) continue;
    double row = 0.0;
    for (auto q = a.rowptr[static_cast<std::size_t>(i)];
         q < a.rowptr[static_cast<std::size_t>(i) + 1]; ++q)
      row += std::abs(a.values[static_cast<std::size_t>(q)]) *
             std::abs(x[a.colind[static_cast<std::size_t>(q)]]);
    sum += xi * row;
  }
  return sum;
}

}  // namespace

template <class T>
PairBounds bound_pairs(const CsrMatrix<T>& a, const CsrMatrix<T>* b, double weight,
                       const std::vector<double>& lambda,
                       const std::vector<const DenseMatrix<T>*>& x, double norm2_a, double norm2_b,
                       bool at_quotients) {
  using lapack::fint;
  constexpr int kParts = is_complex_v<T> ? 2 : 1;
  const index_t n = a.nrows, m = static_cast<index_t>(lambda.size());
  const auto um = static_cast<std::size_t>(m);
  PairBounds out;
  if (m == 0) return out;
  std::vector<const T*> column;
  for (const DenseMatrix<T>* part : x)
    for (index_t j = 0; j < part->cols(); ++j) column.push_back(part->col(j));
  HS_ASSERT(column.size() == um, "a value for every vector");
  const std::vector<double> w = weights(b, n, weight);
  // n-term sums, taken by gemm in any order, and the products in them.
  const double gamma = arithmetic_unit<T>() * (static_cast<double>(n) + 8.0) * 1.01;
  const double sums_up = 1.0 + 2.0 * kUnit * (static_cast<double>(n) + 16.0);

  const index_t width = n > 200000 ? kBlock / 2 : kBlock;
  const index_t stride = kParts == 2 ? 3 : 1;
  DenseMatrix<double> rows_of_x(n * stride, std::min(width, m));
  DenseMatrix<double> chunk_rows(2 * kChunkRows * kParts * std::min(width, m),
                                 omp_get_max_threads());
  DenseMatrix<T> r(n, std::min(width, m)), bx(n, std::min(width, m));
  DenseMatrix<T> gram(m, m), defect(m, m);
  std::vector<double> rho(um), noise(um), px(um), qx(um), bnoise(um), r2(um), bx2(um), x2(um),
      moved(um, 0.0);
  const RowsFunction rows = rows_function();
  const index_t chunks = (n + kChunkRows - 1) / kChunkRows;
  out.value = lambda;
  for (index_t j0 = 0; j0 < m; j0 += width) {
    const index_t p = std::min(width, m - j0);
    RowWork k{};
    k.a_rows = a.rowptr.data();
    k.a_cols = a.colind.data();
    k.a_values = reinterpret_cast<const double*>(a.values.data());
    if (b) {
      k.b_rows = b->rowptr.data();
      k.b_cols = b->colind.data();
      k.b_values = reinterpret_cast<const double*>(b->values.data());
    }
    k.parts = kParts;
    k.p = p;
    k.x = rows_of_x.data();
    for (index_t j = 0; j < p * kParts; ++j)
      k.lambda[j] = lambda[static_cast<std::size_t>(j0 + j % p)];
    k.w = w.data();
    std::vector<double> sums(static_cast<std::size_t>(chunks * kSums * p));
    k.sums = sums.data();
#pragma omp parallel
    {
      double* const r_rows = chunk_rows.col(omp_get_thread_num());
      double* const bx_rows = r_rows + kChunkRows * kParts * p;
#pragma omp for schedule(static)
      for (index_t i = 0; i < n; ++i)
        for (index_t j = 0; j < p; ++j) {
          double* to = rows_of_x.data() + i * p * stride + j;
          const T value = column[static_cast<std::size_t>(j0 + j)][i];
          if constexpr (kParts == 2) {
            to[0] = -value.imag();
            to[p] = value.real();
            to[2 * p] = value.imag();
          } else {
            to[0] = value;
          }
        }
#pragma omp for schedule(dynamic, 4)
      for (index_t q = 0; q < chunks; ++q) {
        const index_t first = q * kChunkRows, last = std::min(n, first + kChunkRows);
        rows(k, first, last, r_rows, bx_rows, k.sums + q * kSums * p);
        for (index_t j = 0; j < p; ++j)
          for (index_t i = first; i < last; ++i) {
            const index_t at = (i - first) * p * kParts + j;
            const double *ri = r_rows + at, *bi = bx_rows + at;
            if constexpr (kParts == 2) {
              r(i, j) = T(ri[0], ri[p]);
              bx(i, j) = T(bi[0], bi[p]);
            } else {
              r(i, j) = ri[0];
              bx(i, j) = bi[0];
            }
          }
      }
    }
    for (index_t j = 0; j < p; ++j) {
      double t[kSums] = {};
      for (index_t q = 0; q < chunks; ++q)
        for (int s = 0; s < kSums; ++s)
          t[s] += sums[static_cast<std::size_t>((q * kSums + s) * p + j)];
      for (double& value : t) value = std::sqrt(value) * sums_up;
      const auto at = static_cast<std::size_t>(j0 + j);
      rho[at] = t[0];
      noise[at] = t[1];
      px[at] = t[3];
      qx[at] = t[4];
      bnoise[at] = t[5];
      r2[at] = t[2];
      x2[at] = t[6];
      bx2[at] = t[7];
    }
    // X^H (B X) and X^H (A X - B X Lambda) for these columns, against all.
    for (index_t i0 = 0, at = 0; i0 < static_cast<index_t>(x.size()); ++i0) {
      const DenseMatrix<T>& left = *x[static_cast<std::size_t>(i0)];
      if (left.cols() == 0) continue;
      const auto q = static_cast<fint>(left.cols());
      lapack::gemm('C', 'N', q, static_cast<fint>(p), static_cast<fint>(n), T(1), left.data(),
                   static_cast<fint>(left.ld()), bx.data(), static_cast<fint>(n), T(0),
                   gram.data() + at + j0 * m, static_cast<fint>(m));
      lapack::gemm('C', 'N', q, static_cast<fint>(p), static_cast<fint>(n), T(1), left.data(),
                   static_cast<fint>(left.ld()), r.data(), static_cast<fint>(n), T(0),
                   defect.data() + at + j0 * m, static_cast<fint>(m));
      at += left.cols();
    }
    // value + step in place of value: A x - (value + step) B x from the residual and B x as they
    // are, with their errors and the rounding of this subtraction.
    for (index_t j = 0; j < p; ++j) {
      const auto at = static_cast<std::size_t>(j0 + j);
      const double step = std::real(defect(j0 + j, j0 + j)) / std::real(gram(j0 + j, j0 + j));
      const double value = lambda[at] + step;
      out.quotient.push_back(value);
      if (!at_quotients || !std::isfinite(value)) continue;
      out.value[at] = value;
      const double by = value - lambda[at];
      moved[at] = std::abs(by);
      std::vector<double> parts(static_cast<std::size_t>(2 * chunks), 0.0);
#pragma omp parallel for schedule(static)
      for (index_t q = 0; q < chunks; ++q) {
        const index_t first = q * kChunkRows, last = std::min(n, first + kChunkRows);
        double weighted = 0.0, plain = 0.0;
        for (index_t i = first; i < last; ++i) {
          const T d = r(i, j) - by * bx(i, j);
          const double d2 = abs2(d);
          weighted += d2 / w[static_cast<std::size_t>(i)];
          plain += d2;
        }
        parts[static_cast<std::size_t>(2 * q)] = weighted;
        parts[static_cast<std::size_t>(2 * q + 1)] = plain;
      }
      double weighted = 0.0, plain = 0.0;
      for (std::size_t q = 0; q < parts.size(); q += 2) {
        weighted += parts[q];
        plain += parts[q + 1];
      }
      // Of `by` as well: value - lambda is exact up to one unit.
      noise[at] += moved[at] * bnoise[at] + 6.0 * kUnit * (rho[at] + moved[at] * qx[at]);
      const double old = rho[at];
      rho[at] = std::sqrt(weighted) * sums_up + noise[at];
      r2[at] = std::sqrt(plain) * sums_up;
      // The products X^H r were taken with the residual as it was.
      noise[at] += gamma * old + moved[at] * gamma * qx[at];
    }
  }
  const auto ratio = [](double x, double y) { return x > 0.0 ? x / y : 0.0; };
  for (std::size_t j = 0; j < um; ++j) {
    const double size = std::abs(out.value[j]);
    out.abs_residual.push_back(r2[j]);
    out.rel_residual.push_back(ratio(r2[j], (size > 0.0 ? size : 1.0) * bx2[j]));
    out.backward_error.push_back(ratio(r2[j], (norm2_a + size * norm2_b) * x2[j]));
    out.right.push_back(gamma * qx[j] + bnoise[j]);
    out.defect_right.push_back(gamma * rho[j] + noise[j]);
  }
  // Only a value below the rounding of the entries needs this sum, and that is at most
  // || |A| ||_2 ||x||^2 <= sqrt(entries in a row) ||A||_2 ||x||^2 units.
  constexpr double kFar = 1e4 * kVerdictEntryUnits;
  out.entries.assign(um, 0.0);
  for (std::size_t j = 0; j < um; ++j)
    if (std::abs(out.value[j]) <= kFar * kEntryUnit * norm2_a * x2[j] * x2[j])
      out.entries[j] = kEntryUnit * entry_sum(a, column[j]) /
                       std::real(gram(static_cast<index_t>(j), static_cast<index_t>(j)));
  out.left = px;
  out.residual = rho;
  out.gram_entry.resize(m, m);
  out.defect_entry.resize(m, m);
#pragma omp parallel for schedule(static)
  for (index_t j = 0; j < m; ++j) {
    const auto uj = static_cast<std::size_t>(j);
    for (index_t i = 0; i < m; ++i) {
      out.gram_entry(i, j) = std::abs(gram(i, j) - T(i == j ? 1.0 : 0.0));
      out.defect_entry(i, j) = std::abs(defect(i, j) - T(out.value[uj] - lambda[uj]) * gram(i, j));
    }
  }
  out.measure();
  return out;
}

void PairBounds::measure() {
  const auto um = residual.size();
  const auto m = static_cast<index_t>(um);
  double sum = 0.0;
  gram = overlap = 0.0;
  for (index_t j = 0; j < m; ++j)
    for (index_t i = 0; i < m; ++i) {
      const auto ui = static_cast<std::size_t>(i), uj = static_cast<std::size_t>(j);
      const double entry = gram_entry(i, j);
      const double most = entry + left[ui] * right[uj] + kUnit;
      overlap = std::isfinite(entry) ? std::max(overlap, entry) : entry;
      sum += most * most;
      if (!std::isfinite(overlap)) break;
    }
  const double sums_of_pairs = 1.0 + 4.0 * kUnit * static_cast<double>(m) * static_cast<double>(m);
  gram = std::sqrt(sum) * sums_of_pairs;
  defect.assign(um, 0.0);
  if (!(gram < 0.5)) return;  // no groups: the verdict ends there
  std::vector<index_t> order(um);
  std::iota(order.begin(), order.end(), index_t{0});
  std::stable_sort(order.begin(), order.end(), [&](index_t p, index_t q) {
    return value[static_cast<std::size_t>(p)] < value[static_cast<std::size_t>(q)];
  });
  std::vector<double> l_sorted(um), r_sorted(um);
  for (std::size_t j = 0; j < um; ++j) {
    l_sorted[j] = value[static_cast<std::size_t>(order[j])];
    r_sorted[j] = residual[static_cast<std::size_t>(order[j])];
  }
  for (const ValueGroup& g : value_groups(l_sorted, r_sorted, gram))
    for (index_t q = g.first; q < g.last; ++q) {
      const index_t j = order[static_cast<std::size_t>(q)];
      const auto uj = static_cast<std::size_t>(j);
      double total = 0.0;
      for (index_t s = g.first; s < g.last; ++s) {
        const index_t i = order[static_cast<std::size_t>(s)];
        const double most =
            defect_entry(i, j) + left[static_cast<std::size_t>(i)] * defect_right[uj];
        total += most * most;
      }
      defect[uj] = std::sqrt(total) * sums_of_pairs;
    }
}

PairBounds PairBounds::of(const std::vector<index_t>& pairs) const {
  PairBounds out;
  const auto m = static_cast<index_t>(pairs.size());
  const auto take = [&](const std::vector<double>& from, std::vector<double>& to) {
    for (const index_t j : pairs) to.push_back(from[static_cast<std::size_t>(j)]);
  };
  take(value, out.value);
  take(abs_residual, out.abs_residual);
  take(rel_residual, out.rel_residual);
  take(backward_error, out.backward_error);
  take(residual, out.residual);
  take(quotient, out.quotient);
  take(left, out.left);
  take(right, out.right);
  take(defect_right, out.defect_right);
  take(entries, out.entries);
  out.gram_entry.resize(m, m);
  out.defect_entry.resize(m, m);
  for (index_t j = 0; j < m; ++j)
    for (index_t i = 0; i < m; ++i) {
      const index_t from = pairs[static_cast<std::size_t>(j)];
      const index_t at = pairs[static_cast<std::size_t>(i)];
      out.gram_entry(i, j) = gram_entry(at, from);
      out.defect_entry(i, j) = defect_entry(at, from);
    }
  out.measure();
  return out;
}

double PairBounds::overlap_with(index_t j, const std::vector<index_t>& with) const {
  double most = 0.0;
  for (const index_t i : with)
    if (i != j) most = std::max({most, gram_entry(i, j), gram_entry(j, i)});
  return most;
}

// ------------------------------------------------------------------ errors of counts

double pivot_error(index_t n) {
  constexpr double kUnit16 = 16.0 * std::numeric_limits<double>::epsilon();
  const double fronts = std::cbrt(static_cast<double>(n) / 2000.0);
  return kCountUnits * kUnit16 * std::max(1.0, fronts * fronts);
}

template <class T>
CountErrors::CountErrors(const CsrMatrix<T>& a, const CsrMatrix<T>* b, double weight)
    : pivot_error_(pivot_error(a.nrows)), unit_(arithmetic_unit<T>()) {
  const index_t n = a.nrows;
  const std::vector<double> w = weights(b, n, weight);
  std::vector<double> root(w.size());
  for (std::size_t i = 0; i < w.size(); ++i) root[i] = std::sqrt(w[i]);
  const auto look = [&](const CsrMatrix<T>& m, std::vector<double>& most, double& sum) {
    most.assign(static_cast<std::size_t>(n), 0.0);
    double largest = 0.0;
#pragma omp parallel for reduction(max : largest) schedule(static)
    for (index_t i = 0; i < n; ++i) {
      const auto ui = static_cast<std::size_t>(i);
      double top = 0.0, row = 0.0;
      for (index_t p = m.rowptr[i]; p < m.rowptr[i + 1]; ++p) {
        const double v = std::abs(m.values[p]);
        top = std::max(top, v);
        row += v / root[static_cast<std::size_t>(m.colind[p])];
      }
      most[ui] = top / w[ui];
      largest = std::max(largest, row / root[ui]);
    }
    sum = largest;
  };
  look(a, a_most_, a_sum_);
  if (b) {
    look(*b, b_most_, b_sum_);
  } else {
    b_most_.assign(static_cast<std::size_t>(n), 1.0);
    b_sum_ = 1.0;
  }
}

double CountErrors::operator()(double s) const {
  const double size = std::abs(s);
  double most = 0.0;
#pragma omp parallel for reduction(max : most) schedule(static)
  for (index_t i = 0; i < static_cast<index_t>(a_most_.size()); ++i)
    most = std::max(most, a_most_[static_cast<std::size_t>(i)] +
                              size * b_most_[static_cast<std::size_t>(i)]);
  return (pivot_error_ * most + unit_ * (a_sum_ + 3.0 * size * b_sum_)) *
         (1.0 + 1e-6);
}

template <class T>
std::vector<double> count_moves(const ShiftedPencil<T>& pencil, double s) {
  std::vector<double> t = equilibration(pencil, s);
  const double pivots = pivot_error(pencil.order());
#pragma omp parallel for schedule(static)
  for (index_t i = 0; i < pencil.order(); ++i) {
    const auto sum = [&](const CsrMatrix<T>& m) {
      double row = 0.0;
      for (index_t p = m.rowptr[i]; p < m.rowptr[i + 1]; ++p) row += std::abs(m.values[p]);
      return row;
    };
    const double entries = sum(pencil.a()) + std::abs(s) * (pencil.b() ? sum(*pencil.b()) : 1.0);
    double& ti = t[static_cast<std::size_t>(i)];
    // K is formed once and moved once: two roundings.
    ti = pivots / ti / ti + 4.0 * arithmetic_unit<T>() * entries;
  }
  return t;
}

template <class T>
std::optional<CountRecord> bracketed_count(const CsrMatrix<T>& a, const CsrMatrix<T>* b,
                                           double s, const std::vector<int>& pivot_order,
                                           const FactorOptions& options) {
  const ShiftedPencil<T> pencil(a, b);
  const CsrMatrix<T> k = pencil.assemble_full(1.0, -s);
  CsrMatrix<T> move = identity<T>(a.nrows);
  const std::vector<double> t = count_moves(pencil, s);
  std::copy(t.begin(), t.end(), move.values.begin());
  const ShiftedPencil<T> moved(k, &move);
  InertiaCounter<T> counter(moved, pivot_order, options);
  // Every pivot is kept, however small: what its sign is worth is what T stands for.
  const auto [below, above] = counter.count_pair(1.0, 1.0, 1.0, -1.0, false);
  if (!below.valid || !above.valid || below.neg != above.neg) return std::nullopt;
  return CountRecord{s, below.neg, CountMaker::Counter, true, 0.0};
}

// ------------------------------------------------------------------ the bound of B

template <class T>
double dominance_bound(const CsrMatrix<T>& b) {
  // S = D^-1/2 B D^-1/2 and a positive v: lambda_min(S) >= min_i (1 - sum_j |s_ij| v_j / v_i)
  // (Gershgorin for the similar matrix V^-1 S V). With w = D^-1/2 v: sum_j |b_ij| w_j / (b_ii w_i).
  constexpr int kSweeps = 4;
  const index_t n = b.nrows;
  const std::vector<double> diag = diagonal_of(b);
  std::vector<double> w(diag.size()), next(diag.size());
  for (std::size_t i = 0; i < diag.size(); ++i) {
    if (!(diag[i] > 0.0) || !std::isfinite(diag[i])) return 0.0;
    w[i] = 1.0 / std::sqrt(diag[i]);
  }
  double best = 0.0;
  for (int sweep = 0; sweep < kSweeps; ++sweep) {
    double least = 1.0;
    bool finite = true;
#pragma omp parallel for reduction(min : least) reduction(&& : finite) schedule(static)
    for (index_t i = 0; i < n; ++i) {
      const auto ui = static_cast<std::size_t>(i);
      double off = 0.0;
      for (index_t p = b.rowptr[i]; p < b.rowptr[i + 1]; ++p)
        if (b.colind[p] != i)
          off += std::abs(b.values[p]) * w[static_cast<std::size_t>(b.colind[p])];
      const double slack =
          1.0 + 32.0 * kUnit * static_cast<double>(b.rowptr[i + 1] - b.rowptr[i] + 1);
      least = std::min(least, 1.0 - off / (diag[ui] * w[ui]) * slack);
      next[ui] = 0.5 * w[ui] + 0.5 * off / diag[ui];
      finite = finite && std::isfinite(next[ui]) && next[ui] > 0.0;
    }
    best = std::max(best, least * (1.0 - 8.0 * kUnit));
    if (!finite) break;
    w.swap(next);
  }
  return best;
}

template <class T>
void settle_b_proof(Ctx& c, const CsrMatrix<T>& b) {
  if (c.b_proof_settled || c.b_scaled_lower > 0.0) return;
  HpdProofOptions po;
  po.max_seconds = std::max(kBProofBudget * c.factorization_s, 0.05);
  po.max_bytes = std::max(0.0, 0.5 * budget_left(c));
  po.seed = c.cfg.seed;
  const HpdProof proof = prove_positive_definite(b, po);
  event(c, "verdict_b_proof",
        {{"proven", proof.proven}, {"outcome", proof.outcome}, {"lower", proof.lower_bound},
         {"theta_min", proof.theta_min}, {"seconds", proof.seconds},
         {"budget_s", po.max_seconds}});
  c.b_proof_settled = true;
  c.b_theta_min = proof.theta_min;
  if (proof.proven) c.b_scaled_lower = proof.lower_bound;
}

template <class T>
BShiftCount count_shifted_b(const CsrMatrix<T>& b, double mu, const std::vector<int>& pivot_order,
                            const FactorOptions& options) {
  const std::vector<double> d = diagonal_of(b);
  CsrMatrix<T> diag = identity<T>(b.nrows);
  double most = 0.0, sums = 0.0;
  for (index_t i = 0; i < b.nrows; ++i) {
    const double di = d[static_cast<std::size_t>(i)];
    diag.values[static_cast<std::size_t>(i)] = T(di);
    double row = 0.0;
    for (index_t p = b.rowptr[i]; p < b.rowptr[i + 1]; ++p) {
      const double v = std::abs(b.values[p]) /
                       std::sqrt(di * d[static_cast<std::size_t>(b.colind[p])]);
      most = std::max(most, v);
      row += v;
    }
    sums = std::max(sums, row);
  }
  BShiftCount out;
  out.error = pivot_error(b.nrows) * (1.0 + std::abs(mu)) * most +
              arithmetic_unit<T>() * (sums + 3.0 * std::abs(mu));
  const ShiftedPencil<T> pencil(diag, &b);
  // Every pivot is kept, however small: what its sign is worth is in the error.
  const Inertia in = InertiaCounter<T>(pencil, pivot_order, options).count(-mu, 1.0, false);
  out.valid = in.valid && in.zero == 0 && std::isfinite(out.error);
  out.below = in.neg;
  return out;
}

template <class T>
double prove_b_weight(Ctx& c, const CsrMatrix<T>& b, const std::vector<int>& pivot_order,
                      const FactorOptions& options) {
  std::vector<double> shifts;
  if (0.1 * c.b_theta_min > 2.0 * kLeastWeight) shifts.push_back(0.1 * c.b_theta_min);
  const double floor = std::max(1e-10, 8.0 * pivot_error(b.nrows));
  if (kLeastWeight > 2.0 * floor) shifts.push_back(kLeastWeight);
  shifts.push_back(floor);
  for (const double mu : shifts) {
    const BShiftCount found = count_shifted_b(b, mu, pivot_order, options);
    const double weight = found.valid && found.below == 0 ? mu - found.error : 0.0;
    event(c, "b_weight_count", {{"mu", mu}, {"valid", found.valid},
                                {"below", static_cast<std::int64_t>(found.below)},
                                {"error", found.error}, {"weight", weight}});
    if (weight > 0.0) return weight;
  }
  return 0.0;
}

template <class T>
BWeight b_weight(Ctx& c, const CsrMatrix<T>* b, bool count) {
  if (!b) return {1.0, true, "identity"};
  if (diagonal_only(*b)) {
    const std::vector<double> d = diagonal_of(*b);
    const bool positive =
        std::all_of(d.begin(), d.end(), [](double x) { return x > 0.0 && std::isfinite(x); });
    return {positive ? 1.0 : 0.0, positive, "diagonal"};
  }
  BWeight best{0.0, false, "none"};
  const auto take = [&](double value, const char* source) {
    if (value > best.value) best = {value, true, source};
  };
  take(dominance_bound(*b), "dominance");
  if (!(best.value > 0.1) && !(c.evidence.b_weight > 0.0)) settle_b_proof(c, *b);
  take(c.b_scaled_lower * (1.0 - 8.0 * kUnit), "incomplete_cholesky");
  take(c.evidence.b_weight, "inertia_count");
  if (!best.proven && count) {
    try {
      take(prove_b_weight(c, *b, {}, factor_options_from(c.cfg, count_allowance_mb(c, 0.0))),
           "inertia_count");
    } catch (const Error& e) {
      if (!count_failure(e)) throw;
    } catch (const std::bad_alloc&) {
    }
  }
  if (!best.proven && c.b_theta_min > 0.0) best = {0.5 * c.b_theta_min, false, "estimate"};
  return best;
}

template <class T>
double zero_unit(const CsrMatrix<T>& a, const CsrMatrix<T>* b) {
  if (a.nrows == 0) return 0.0;
  std::vector<double> scale(static_cast<std::size_t>(a.nrows), 1.0);
  if (b) scale = diagonal_of(*b);
  for (double& x : scale) x = x > 0.0 ? 1.0 / std::sqrt(x) : 0.0;
  std::vector<double> most(scale.size(), 0.0);
#pragma omp parallel for schedule(static)
  for (index_t i = 0; i < a.nrows; ++i) {
    const auto ui = static_cast<std::size_t>(i);
    for (index_t p = a.rowptr[i]; p < a.rowptr[i + 1]; ++p)
      most[ui] = std::max(most[ui], std::abs(a.values[p]) * scale[ui] *
                                        scale[static_cast<std::size_t>(a.colind[p])]);
  }
  const auto middle = most.begin() + static_cast<std::ptrdiff_t>(most.size() / 2);
  std::nth_element(most.begin(), middle, most.end());
  if (*middle > 0.0) return 1e-12 * *middle;
  // Most rows are empty. The quotient of a vector whose entries in the other rows are rounding
  // errors is zero but for their square.
  double least = 0.0;
  for (const double m : most)
    if (m > 0.0 && (least == 0.0 || m < least)) least = m;
  return 1e-30 * least;
}

template <class T>
const Proofs& proofs(Ctx& c, const CsrMatrix<T>& a, const CsrMatrix<T>* b) {
  if (!c.proofs) {
    const PhaseScope phase(c.clock, Phase::Verify);
    const BWeight weight = b_weight(c, b, false);
    const double usable = weight.value > 0.0 ? weight.value : 1.0;
    c.proofs = std::make_shared<const Proofs>(
        Proofs{weight, usable, CountErrors(a, b, usable), zero_unit(a, b)});
  }
  return *c.proofs;
}

// ------------------------------------------------------------------ the verdict of a solve

namespace {

using json = nlohmann::ordered_json;

json finite_or_text(double x) {
  if (std::isnan(x)) return nullptr;
  if (std::isinf(x)) return x > 0 ? "inf" : "-inf";
  return x;
}

json verdict_json(const Verdict& v) {
  json reasons = json::array();
  for (const Reason r : v.reasons) reasons.push_back(reason_code(r));
  json ask = json::array();
  for (const double s : v.ask) ask.push_back(s);
  return {{"status", verdict_status_name(v.status)},
          {"success", v.success},
          {"passed", v.passed},
          {"reasons", reasons},
          {"lower", finite_or_text(v.lower)},
          {"upper", finite_or_text(v.upper)},
          {"pairs", v.pairs},
          {"far", finite_or_text(v.far)},
          {"rest", finite_or_text(v.rest)},
          {"doubt", finite_or_text(v.doubt)},
          {"allowed", v.allowed},
          {"accuracy", finite_or_text(v.accuracy)},
          {"zero_values", v.zero_values},
          {"count_error", finite_or_text(v.count_error)},
          {"in_band", v.in_band},
          {"missing", v.missing},
          {"ask", ask}};
}

/// Raw arrays for the comparison with an exact reference: a line of JSON with the sizes, then the
/// numbers in the order it names.
template <class T>
void dump_problem(const std::string& path, const CsrMatrix<T>& a, const CsrMatrix<T>* b,
                  const Solution<T>& sol) {
  std::ofstream f(path, std::ios::binary);
  const json head = {{"n", a.nrows},
                     {"complex", is_complex_v<T>},
                     {"nnz_a", a.nnz()},
                     {"nnz_b", b ? b->nnz() : -1},
                     {"m", sol.eigenvalues.size()},
                     {"arrays", "rowptr colind values (a, b), eigenvalues, eigenvectors"}};
  f << head.dump() << '\n';
  const auto put = [&](const auto* data, index_t count) {
    f.write(reinterpret_cast<const char*>(data),
            static_cast<std::streamsize>(static_cast<std::size_t>(count) * sizeof(*data)));
  };
  for (const CsrMatrix<T>* m : {&a, b})
    if (m) {
      put(m->rowptr.data(), m->nrows + 1);
      put(m->colind.data(), m->nnz());
      put(m->values.data(), m->nnz());
    }
  put(sol.eigenvalues.data(), static_cast<index_t>(sol.eigenvalues.size()));
  put(sol.eigenvectors.data(), sol.eigenvectors.rows() * sol.eigenvectors.cols());
}

const char* mode_name(TargetMode mode) {
  switch (mode) {
    case TargetMode::Nearest: return "nearest";
    case TargetMode::Interval: return "interval";
    case TargetMode::Smallest: return "smallest";
    case TargetMode::Largest: return "largest";
  }
  return "unknown";
}

/// One line of HS_VERDICT_LOG.
json log_line(const Ctx& c, const VerdictInput& in, const Verdict& v, double seconds) {
  const SolveReport& rep = c.rep;
  const InertiaCertificate& cert = rep.certificate;
  const BWeight& weight = c.proofs->weight;
  json counts = json::array();
  for (const CountRecord& r : in.counts)
    counts.push_back({r.s, r.nu, count_maker_name(r.maker), r.error});
  json pairs = json::array();
  for (std::size_t j = 0; j < in.lambda.size() && j < 400; ++j)
    pairs.push_back({in.lambda[j], in.residual[j],
                     j < v.error.size() ? finite_or_text(v.error[j]) : json(nullptr), in.defect[j],
                     in.backward_error[j], j < in.entries.size() ? in.entries[j] : 0.0});
  json told = json::array();
  for (std::size_t j = 0; j < in.told.size() && j < 400; ++j)
    told.push_back({in.told[j].value, in.told[j].error});
  json steps = json::array();
  for (const std::string& step : c.search.steps) steps.push_back(step);
  return {{"n", rep.n},
          {"complex", rep.complex_scalars},
          {"target", mode_name(in.target.mode)},
          {"k", in.target.k},
          {"sigma", in.target.sigma},
          {"interval", {in.target.lower, in.target.upper}},
          {"zero_half_width", in.zero_half_width},
          {"tol", in.tol},
          {"certificate",
           {{"method", cert.method},
            {"performed", cert.performed},
            {"passed", cert.passed},
            {"rigorous", cert.rigorous},
            {"lower", finite_or_text(cert.lower)},
            {"upper", finite_or_text(cert.upper)},
            {"count", cert.count_inertia}}},
          {"search_complete", c.search.complete},
          {"steps", steps},
          {"verdict", verdict_json(v)},
          {"weight", {weight.value, weight.proven, weight.source}},
          {"gram", in.gram},
          {"overlap", in.overlap},
          {"returned", in.returned},
          {"zero_unit", in.zero_unit},
          {"band", in.band ? json{in.band->lower, in.band->upper} : json(nullptr)},
          {"counts", counts},
          {"cleared", in.cleared ? json{in.cleared->centre, in.cleared->radius, in.cleared->inside,
                                        in.cleared->error, v.by_radius}
                                 : json(nullptr)},
          {"pairs", pairs},
          {"told", told},
          {"factorizations", rep.factor_stats.factorizations},
          {"retry_factorizations", c.retry_work},
          {"seconds", seconds},
          {"solve_seconds", c.clock.total()}};
}

const char* setting(const char* name) {
  const char* v = std::getenv(name);
  return v && *v ? v : nullptr;
}

}  // namespace

template <class T>
void record_verdict(Ctx& c, const CsrMatrix<T>& a, const CsrMatrix<T>* b, const VerdictInput& in,
                    const Verdict& v, const Solution<T>& sol, double seconds) {
  VerdictReport& out = c.rep.verdict;
  out = VerdictReport{};
  out.performed = true;
  out.status = verdict_status_name(v.status);
  out.success = v.success;
  out.passed = v.passed;
  out.rigorous = v.rigorous;
  for (const Reason r : v.reasons) out.reasons.push_back(reason_code(r));
  out.statement = v.statement;
  out.lower = v.lower;
  out.upper = v.upper;
  out.pairs = v.pairs;
  if (v.band) {
    out.zero_band = true;
    out.zero_lower = v.band->lower;
    out.zero_upper = v.band->upper;
    out.zero_count = v.in_band;
    out.zero_error = v.band_error;
  }
  out.count_error = v.count_error;
  out.doubt = v.doubt;
  out.accuracy = v.accuracy;
  out.zero_values = v.zero_values;
  out.zero_unit = in.zero_unit;
  out.b_bound = c.proofs->weight.value;
  out.b_bound_source = c.proofs->weight.source;
  out.seconds = seconds;
  event(c, "verdict",
        {{"status", out.status},
         {"success", v.success},
         {"search_complete", c.search.complete},
         {"statement", v.statement},
         {"missing", static_cast<std::int64_t>(v.missing)},
         {"seconds", seconds}});
  if (const char* const log = setting("HS_VERDICT_LOG")) {
    json line = log_line(c, in, v, seconds);
    const char* dir = setting("HS_VERDICT_DUMP");
    if (dir && a.nrows <= 5000 && !v.success) {
      const std::string name =
          std::to_string(::getpid()) + "-" +
          std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".bin";
      dump_problem(std::string(dir) + "/" + name, a, b, sol);
      line["dump"] = name;
    }
    std::ofstream(log, std::ios::app) << line.dump() + "\n";
  }
}

void record_indefinite(Ctx& c) {
  VerdictReport& out = c.rep.verdict;
  out = VerdictReport{};
  if (c.evidence.b_sign != BSign::Undecided) {
    out.statement = "not judged: B is indefinite";
    return;
  }
  out.performed = true;
  out.status = verdict_status_name(VerdictStatus::Refused);
  out.reasons = {reason_code(Reason::BSign)};
  out.statement = std::string(reason_code(Reason::BSign)) + ": " + reason_sentence(Reason::BSign);
  c.rep.success = false;
  warn(c, "no success: " + out.statement);
}

#define HS_INSTANTIATE_EVIDENCE(T)                                                                 \
  template BWeight b_weight<T>(Ctx&, const CsrMatrix<T>*, bool);                                   \
  template void settle_b_proof<T>(Ctx&, const CsrMatrix<T>&);                                      \
  template double dominance_bound<T>(const CsrMatrix<T>&);                                         \
  template BShiftCount count_shifted_b<T>(const CsrMatrix<T>&, double, const std::vector<int>&,    \
                                          const FactorOptions&);                                   \
  template double prove_b_weight<T>(Ctx&, const CsrMatrix<T>&, const std::vector<int>&,            \
                                    const FactorOptions&);                                         \
  template CountErrors::CountErrors(const CsrMatrix<T>&, const CsrMatrix<T>*, double);             \
  template std::vector<double> count_moves<T>(const ShiftedPencil<T>&, double);                    \
  template std::optional<CountRecord> bracketed_count<T>(const CsrMatrix<T>&, const CsrMatrix<T>*, \
                                                         double, const std::vector<int>&,          \
                                                         const FactorOptions&);                    \
  template PairBounds bound_pairs<T>(                                                              \
      const CsrMatrix<T>&, const CsrMatrix<T>*, double, const std::vector<double>&,                \
      const std::vector<const DenseMatrix<T>*>&, double, double, bool);                            \
  template double zero_unit<T>(const CsrMatrix<T>&, const CsrMatrix<T>*);                          \
  template const Proofs& proofs<T>(Ctx&, const CsrMatrix<T>&, const CsrMatrix<T>*);                \
  template void record_verdict<T>(Ctx&, const CsrMatrix<T>&, const CsrMatrix<T>*,                  \
                                  const VerdictInput&, const Verdict&, const Solution<T>&,         \
                                  double);
HS_FOR_EACH_SCALAR(HS_INSTANTIATE_EVIDENCE)
#undef HS_INSTANTIATE_EVIDENCE

}  // namespace hs::driver
