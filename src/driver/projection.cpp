// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
#include "driver/projection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "hsolve/error.hpp"
#include "linalg/blas_lapack.hpp"
#include "linalg/dense_ops.hpp"

namespace hs::driver {

namespace {

using lapack::fint;

// In-place Hermitian part of a small square matrix: (C + C^H)/2 (diagonal made real).
template <class T>
void make_hermitian(DenseMatrix<T>& c) {
  const index_t m = c.rows();
  for (index_t j = 0; j < m; ++j) {
    c(j, j) = T(std::real(c(j, j)));
    for (index_t i = j + 1; i < m; ++i) {
      const T h = 0.5 * (c(i, j) + conj_if(c(j, i)));
      c(i, j) = h;
      c(j, i) = conj_if(h);
    }
  }
}

template <class T>
void replace_by_product(DenseMatrix<T>& x, const DenseMatrix<T>& y) {
  DenseMatrix<T> tmp(x.rows(), y.cols());
  linalg::multiply(x.rows(), x.cols(), y.cols(), x.data(), x.ld(), y.data(), y.ld(), tmp.data(), tmp.ld());
  x = std::move(tmp);
}

// The columns cols[first .. first + p) of x: in place where they are neighbours, else copied to
// buf.
template <class T>
const T* gathered(const DenseMatrix<T>& x, const std::vector<index_t>& cols, std::size_t first,
                  index_t p, DenseMatrix<T>& buf) {
  bool neighbours = true;
  for (index_t j = 1; j < p; ++j)
    neighbours = neighbours && cols[first + static_cast<std::size_t>(j)] == cols[first] + j;
  if (neighbours) return x.col(cols[first]);
  buf.resize(x.rows(), p);
  for (index_t j = 0; j < p; ++j)
    std::copy_n(x.col(cols[first + static_cast<std::size_t>(j)]), x.rows(), buf.col(j));
  return buf.data();
}

// X^H M X over the columns cols of x (upper triangle and diagonal; m == nullptr: the identity).
template <class T>
DenseMatrix<T> projected(const CsrMatrix<T>* matrix, const DenseMatrix<T>& x,
                         const std::vector<index_t>& cols) {
  constexpr std::size_t kChunk = 32;
  const auto n = static_cast<fint>(x.rows());
  const std::size_t m = cols.size();
  DenseMatrix<T> g(static_cast<index_t>(m), static_cast<index_t>(m)), left, right, mx;
  for (std::size_t j0 = 0; j0 < m; j0 += kChunk) {
    const auto p = static_cast<index_t>(std::min(kChunk, m - j0));
    const T* w = gathered(x, cols, j0, p, right);
    if (matrix) {
      mx.resize(x.rows(), p);
      spmm(*matrix, w, x.rows(), mx.data(), mx.ld(), p);
      w = mx.data();
    }
    for (std::size_t i0 = 0; i0 <= j0; i0 += kChunk) {
      const auto q = static_cast<index_t>(std::min(kChunk, m - i0));
      const T* v = gathered(x, cols, i0, q, left);
      lapack::gemm('C', 'N', static_cast<fint>(q), static_cast<fint>(p), n, T(1), v, n, w, n, T(0),
                   g.data() + i0 + j0 * m, static_cast<fint>(m));
    }
  }
  return g;
}

// The columns cols of x, a block of rows at a time: change(rows, block) works on a copy of it.
template <class T, class Change>
void by_rows(DenseMatrix<T>& x, const std::vector<index_t>& cols, Change change) {
  constexpr index_t kRows = 4096;
  const auto m = static_cast<index_t>(cols.size());
  DenseMatrix<T> part(std::min(kRows, x.rows()), m);
  for (index_t first = 0; first < x.rows(); first += kRows) {
    const index_t rows = std::min(kRows, x.rows() - first);
    for (index_t j = 0; j < m; ++j)
      std::copy_n(x.col(cols[static_cast<std::size_t>(j)]) + first, rows, part.col(j));
    const DenseMatrix<T>& now = change(rows, part);
    for (index_t j = 0; j < m; ++j)
      std::copy_n(now.col(j), rows, x.col(cols[static_cast<std::size_t>(j)]) + first);
  }
}

}  // namespace

template <class T>
void apply_block(const CsrMatrix<T>* m, const DenseMatrix<T>& x, DenseMatrix<T>& y) {
  if (y.rows() != x.rows() || y.cols() != x.cols()) y.resize(x.rows(), x.cols());
  if (!m) {
    std::copy(x.data(), x.data() + x.rows() * x.cols(), y.data());
    return;
  }
  if (x.cols() == 0) return;
  spmm(*m, x.data(), x.ld(), y.data(), y.ld(), x.cols());
}

template <class T, class L>
PairMetrics pair_metrics(const T* ax, const T* bx, const T* x, index_t n, L lambda, double norm2_a,
                         double norm2_b) {
  double r2 = 0.0, b2 = 0.0, x2 = 0.0;
  for (index_t i = 0; i < n; ++i) {
    r2 += std::norm(ax[i] - lambda * bx[i]);
    b2 += std::norm(bx[i]);
    x2 += std::norm(x[i]);
  }
  PairMetrics pm;
  pm.abs_residual = std::sqrt(r2);
  const double lam = std::abs(lambda), bnorm = std::sqrt(b2), xnorm = std::sqrt(x2);
  pm.rel_residual = pm.abs_residual / std::max((lam > 0 ? lam : 1.0) * bnorm, 1e-300);
  pm.backward_error = pm.abs_residual / std::max((norm2_a + lam * norm2_b) * xnorm, 1e-300);
  return pm;
}

template <class T>
void permute_columns(DenseMatrix<T>& x, const std::vector<index_t>& perm) {
  const index_t n = x.rows(), m = static_cast<index_t>(perm.size());
  std::vector<char> done(static_cast<std::size_t>(m), 0);
  std::vector<T> tmp(static_cast<std::size_t>(n));
  for (index_t start = 0; start < m; ++start) {
    if (done[start] || perm[start] == start) {
      done[start] = 1;
      continue;
    }
    std::copy(x.col(start), x.col(start) + n, tmp.data());
    index_t j = start;
    while (true) {
      done[j] = 1;
      const index_t src = perm[j];
      if (src == start) {
        std::copy(tmp.begin(), tmp.end(), x.col(j));
        break;
      }
      std::copy(x.col(src), x.col(src) + n, x.col(j));
      j = src;
    }
  }
}

template <class T>
index_t orthonormalize_columns(DenseMatrix<T>& w, double drop_tol) {
  const index_t n = w.rows();
  index_t kept = 0;
  for (index_t j = 0; j < w.cols(); ++j) {
    T* col = w.col(j);
    const double before = linalg::norm2(n, col);
    if (before == 0.0) continue;
    const double after =
        linalg::orthogonalize_cgs2<T>(n, kept, w.data(), w.ld(), nullptr, 0, col, nullptr, nullptr);
    if (after <= drop_tol * before) continue;
    linalg::scal(n, T(1.0 / after), col);
    if (kept != j) std::copy(col, col + n, w.col(kept));
    ++kept;
  }
  w.resize_cols(kept);
  return kept;
}

template <class T>
index_t rayleigh_ritz_definite(DenseMatrix<T>& x, DenseMatrix<T>& ax, DenseMatrix<T>& bx,
                                  std::vector<double>& lambda, double drop_tol) {
  const index_t n = x.rows(), m = x.cols();
  if (m == 0) {
    lambda.clear();
    return 0;
  }
  DenseMatrix<T> g(m, m), h(m, m);
  linalg::gram(n, m, x.data(), x.ld(), ax.data(), ax.ld(), g.data(), g.ld());
  linalg::gram(n, m, x.data(), x.ld(), bx.data(), bx.ld(), h.data(), h.ld());
  make_hermitian(g);
  make_hermitian(h);
  const auto fm = static_cast<fint>(m);
  std::vector<double> mu(static_cast<std::size_t>(m));
  lapack::heev('V', 'U', fm, h.data(), fm, mu.data());  // h <- V
  std::vector<index_t> keep;
  for (index_t q = 0; q < m; ++q)
    if (mu[q] > drop_tol * mu.back() && mu[q] > 0.0) keep.push_back(q);
  const auto r = static_cast<index_t>(keep.size());
  // Y = V_r diag(mu_r)^{-1/2}: X Y is B-orthonormal.
  DenseMatrix<T> y(m, r);
  for (index_t q = 0; q < r; ++q)
    for (index_t p = 0; p < m; ++p) y(p, q) = h(p, keep[q]) / std::sqrt(mu[keep[q]]);
  // Projected A on that basis: Y^H G Y (r x r), then its eigenvectors Z; coefficients C = Y Z.
  DenseMatrix<T> gy(m, r), gr(r, r);
  linalg::multiply(m, m, r, g.data(), g.ld(), y.data(), y.ld(), gy.data(), gy.ld());
  linalg::gram(m, r, y.data(), y.ld(), gy.data(), gy.ld(), gr.data(), gr.ld());
  make_hermitian(gr);
  std::vector<double> theta(static_cast<std::size_t>(r));
  lapack::heev('V', 'U', static_cast<fint>(r), gr.data(), static_cast<fint>(r), theta.data());
  DenseMatrix<T> coef(m, r);
  linalg::multiply(m, r, r, y.data(), y.ld(), gr.data(), gr.ld(), coef.data(), coef.ld());
  replace_by_product(x, coef);
  replace_by_product(ax, coef);
  replace_by_product(bx, coef);
  lambda = std::move(theta);
  return r;
}

template <class T>
Orthonormality orthonormalize_b(const CsrMatrix<T>* b, DenseMatrix<T>& x,
                                const std::vector<index_t>& order, double allowed,
                                double drop_tol) {
  constexpr int kPasses = 2;  // the second one for what the first leaves of large overlaps
  Orthonormality out;
  std::vector<index_t> kept = order;
  for (int pass = 0;; ++pass) {
    // The Gram matrix of the columns by their place in x: most are neighbours there.
    const std::size_t m = kept.size();
    std::vector<index_t> cols = kept;
    std::sort(cols.begin(), cols.end());
    const DenseMatrix<T> g = projected(b, x, cols);
    double loss = 0.0;
    for (index_t j = 0; j < g.cols(); ++j)
      for (index_t i = 0; i <= j; ++i) {
        const double d = std::abs(g(i, j) - T(i == j ? 1.0 : 0.0));
        loss = std::isfinite(d) ? std::max(loss, d) : std::numeric_limits<double>::infinity();
      }
    if (pass == 0) out.loss = loss;
    out.left = loss;
    if (loss <= allowed || !std::isfinite(loss) || pass == kPasses) return out;
    // G = R^H R in the order of `kept`, leaving out what depends on the columns before.
    std::vector<index_t> at(m);
    for (std::size_t j = 0; j < m; ++j)
      at[j] = std::lower_bound(cols.begin(), cols.end(), kept[j]) - cols.begin();
    const auto entry = [&](index_t i, index_t j) { return i <= j ? g(i, j) : conj_if(g(j, i)); };
    DenseMatrix<T> r(static_cast<index_t>(m), static_cast<index_t>(m));
    std::vector<index_t> rows, next;  // of g; the columns of x
    for (std::size_t c = 0; c < m; ++c) {
      const auto j = static_cast<index_t>(rows.size());
      double rest = std::real(g(at[c], at[c]));
      const double whole = rest;
      for (index_t i = 0; i < j; ++i) {
        T sum = entry(rows[static_cast<std::size_t>(i)], at[c]);
        for (index_t l = 0; l < i; ++l) sum -= conj_if(r(l, i)) * r(l, j);
        r(i, j) = sum / r(i, i);
        rest -= std::norm(r(i, j));
      }
      if (!(rest > drop_tol * whole)) {
        out.dropped.push_back(kept[c]);
        continue;
      }
      r(j, j) = T(std::sqrt(rest));
      rows.push_back(at[c]);
      next.push_back(kept[c]);
    }
    // X <- X R^-1.
    kept = std::move(next);
    out.changed = true;
    by_rows(x, kept, [&](index_t rows_now, DenseMatrix<T>& part) -> const DenseMatrix<T>& {
      lapack::trsm('R', 'U', 'N', 'N', static_cast<fint>(rows_now), static_cast<fint>(part.cols()),
                   T(1), r.data(), static_cast<fint>(r.ld()), part.data(),
                   static_cast<fint>(part.ld()));
      return part;
    });
  }
}

template <class T>
void ritz_vectors_b(const CsrMatrix<T>& a, DenseMatrix<T>& x, const std::vector<index_t>& cols) {
  if (cols.empty()) return;
  std::vector<index_t> sorted = cols;
  std::sort(sorted.begin(), sorted.end());
  const auto m = static_cast<fint>(sorted.size());
  DenseMatrix<T> q = projected(&a, x, sorted);
  std::vector<double> theta(sorted.size());
  lapack::heev('V', 'U', m, q.data(), m, theta.data());
  DenseMatrix<T> now;
  by_rows(x, sorted, [&](index_t rows, DenseMatrix<T>& part) -> const DenseMatrix<T>& {
    now.resize(part.rows(), part.cols());
    lapack::gemm('N', 'N', static_cast<fint>(rows), m, m, T(1), part.data(),
                 static_cast<fint>(part.ld()), q.data(), m, T(0), now.data(),
                 static_cast<fint>(now.ld()));
    return now;
  });
}

template <class T>
double residual_reach(index_t n, const T* x, const T* ax, const T* bx, double l,
                      const std::vector<double>& b_diag) {
  double r2 = 0.0;
  for (index_t i = 0; i < n; ++i)
    r2 += abs2(ax[i] - T(l) * bx[i]) / b_diag[static_cast<std::size_t>(i)];
  return kResidualReach * std::sqrt(r2 / std::real(linalg::dot(n, x, bx)));
}

#define HS_INSTANTIATE_PROJECTION(T)                                                            \
  template void apply_block<T>(const CsrMatrix<T>*, const DenseMatrix<T>&, DenseMatrix<T>&);    \
  template void permute_columns<T>(DenseMatrix<T>&, const std::vector<index_t>&);               \
  template index_t orthonormalize_columns<T>(DenseMatrix<T>&, double);                          \
  template Orthonormality orthonormalize_b<T>(const CsrMatrix<T>*, DenseMatrix<T>&,             \
                                              const std::vector<index_t>&, double, double);     \
  template void ritz_vectors_b<T>(const CsrMatrix<T>&, DenseMatrix<T>&,                         \
                                  const std::vector<index_t>&);                                 \
  template index_t rayleigh_ritz_definite<T>(DenseMatrix<T>&, DenseMatrix<T>&, DenseMatrix<T>&, \
                                             std::vector<double>&, double);
HS_FOR_EACH_SCALAR(HS_INSTANTIATE_PROJECTION)
#undef HS_INSTANTIATE_PROJECTION

template double residual_reach<double>(index_t, const double*, const double*, const double*, double,
                                       const std::vector<double>&);
template double residual_reach<cplx>(index_t, const cplx*, const cplx*, const cplx*, double,
                                     const std::vector<double>&);

template PairMetrics pair_metrics<double, double>(const double*, const double*, const double*, index_t, double,
                                                  double, double);
template PairMetrics pair_metrics<cplx, double>(const cplx*, const cplx*, const cplx*, index_t, double, double,
                                                double);
template PairMetrics pair_metrics<cplx, cplx>(const cplx*, const cplx*, const cplx*, index_t, cplx, double, double);

}  // namespace hs::driver
