// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// See count_check.hpp.
#include "driver/count_check.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <new>
#include <numeric>
#include <string>

#include "driver/projection.hpp"
#include "linalg/blas_lapack.hpp"
#include "linalg/dense_ops.hpp"
#include "linalg/double_double.hpp"

namespace hs::driver {

namespace {

/// The residuals of a few solves show the size of E up to this factor. On 99380 window ends of
/// random pencils with known eigenvalues (scale up to 1e12, cond(B) up to 1e9), no count was wrong
/// for a K that is farther than 0.9 of the measured size from a singular matrix.
constexpr double kErrorFactor = 4.0;
constexpr index_t kFirstVectors = 8, kMostVectors = 128;

using linalg::conjugate;
using linalg::DoubleDouble;
using linalg::to_scalar;
using linalg::Wide;

/// The rounding errors E of a factorization in units of the largest entries of the rows and columns
/// of K, generously, and the part of a window's width that an eigenvalue may move by unnoticed.
constexpr double kRoundingUnit = 16.0 * std::numeric_limits<double>::epsilon();
constexpr double kNegligibleMove = 1e-4;
/// For the smallest eigenvalue of the Jacobi-scaled B where the driver has no estimate.
constexpr double kUnknownThetaMin = 1e-3;

/// Factors d with max_j |d_i K_ij d_j| close to 1 in every row of K = A - s B. A sweep takes the
/// root of what is left; eight leave 11 % of a spread of 1e12.
template <class T>
std::vector<double> equilibration(const ShiftedPencil<T>& pencil, double s) {
  constexpr int kSweeps = 8;
  const auto n = static_cast<std::size_t>(pencil.order());
  std::vector<T> k(static_cast<std::size_t>(pencil.nnz()));
  pencil.assemble(1.0, -s, k.data());
  std::vector<double> d(n, 1.0), most(n);
  for (int sweep = 0; sweep < kSweeps; ++sweep) {
    std::fill(most.begin(), most.end(), 0.0);
    for (std::size_t i = 0; i < n; ++i)
      for (index_t p = pencil.rowptr()[i]; p < pencil.rowptr()[i + 1]; ++p) {
        const auto j = static_cast<std::size_t>(pencil.colind()[static_cast<std::size_t>(p)]);
        const double v = std::abs(k[static_cast<std::size_t>(p)]) * d[i] * d[j];
        most[i] = std::max(most[i], v);
        most[j] = std::max(most[j], v);
      }
    for (std::size_t i = 0; i < n; ++i)
      if (most[i] > 0.0) d[i] /= std::sqrt(most[i]);
  }
  return d;
}

/// The errors of the factorization of K(s) in the scaling d, from three steps of inverse iteration.
template <class T>
struct Rounding {
  bool known = false;      ///< false: a solve failed
  double error = 0.0;      ///< e = ||D E D||, with kErrorFactor
  double margin = 0.0;     ///< how many times larger E would have to be to change the inertia
  index_t near = 0;        ///< on how many of the vectors ||D K D|| is below e
  DenseMatrix<T> vectors;  ///< orthonormal; they span where ||D K D|| is least
};

template <class T>
Rounding<T> measure(const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac, double s,
                    const std::vector<double>& d, index_t m) {
  constexpr int kSteps = 3;
  constexpr std::uint64_t kSeed = 20261225;
  const index_t n = pencil.order();
  // The residual of a solve is not known better than to the rounding of its last sum.
  double error = 0.5 * std::numeric_limits<double>::epsilon();
  DenseMatrix<T> x(n, m), rhs(n, m), y, ay, by;
  std::vector<double> growth(static_cast<std::size_t>(m));
  for (index_t j = 0; j < m; ++j)
    linalg::fill_random(x.col(j), n, kSeed, static_cast<std::uint64_t>(j));
  // Where one direction grows far more than the others, little but rounding is left of the later
  // columns: new random vectors, to be made orthogonal once more.
  const auto orthonormal = [&] {
    return orthonormalize_columns(x, 0.0) == m && orthonormalize_columns(x) == m;
  };
  Rounding<T> r;
  for (int step = 0; step < kSteps; ++step) {
    // (D K D) z = x with z = D^-1 y, K y = D^-1 x; then x = z.
    if (!orthonormal()) return r;
    for (index_t j = 0; j < m; ++j)
      for (index_t i = 0; i < n; ++i) rhs(i, j) = x(i, j) * T(1.0 / d[static_cast<std::size_t>(i)]);
    y = rhs;
    fac.solve(y.data(), m, y.ld());
    apply_block(&pencil.a(), y, ay);
    apply_block(pencil.b(), y, by);
    for (index_t j = 0; j < m; ++j) {
      double size = 0.0, res = 0.0;
      for (index_t i = 0; i < n; ++i) {
        const double di = d[static_cast<std::size_t>(i)];
        x(i, j) = y(i, j) * T(1.0 / di);
        size += abs2(x(i, j));
        res += abs2((rhs(i, j) - (ay(i, j) - T(s) * by(i, j))) * T(di));
      }
      if (!(std::isfinite(size) && size > 0.0 && std::isfinite(res))) return r;
      error = std::max(error, std::sqrt(res / size));
      growth[static_cast<std::size_t>(j)] = std::sqrt(size);
    }
  }
  if (!orthonormal()) return r;
  r.known = true;
  r.error = kErrorFactor * error;
  r.margin = 1.0 / (*std::max_element(growth.begin(), growth.end()) * error);
  r.near =
      std::count_if(growth.begin(), growth.end(), [&](double g) { return g * r.error >= 1.0; });
  r.vectors = std::move(x);
  return r;
}

/// The matrix [m v; v^H 0] (v == nullptr: zeros), with m == nullptr for the identity.
template <class T>
CsrMatrix<T> bordered(const CsrMatrix<T>* m, index_t n, index_t k, const DenseMatrix<T>* v) {
  CsrMatrix<T> g;
  g.nrows = g.ncols = n + k;
  const auto put = [&](index_t j, const T& value) {
    g.colind.push_back(static_cast<std::int32_t>(j));
    g.values.push_back(value);
  };
  for (index_t i = 0; i < n; ++i) {
    if (!m) put(i, T(1.0));
    for (index_t p = m ? m->rowptr[i] : 0; m && p < m->rowptr[i + 1]; ++p)
      put(m->colind[p], m->values[p]);
    for (index_t j = 0; v && j < k; ++j) put(n + j, (*v)(i, j));
    g.rowptr.push_back(g.nnz());
  }
  for (index_t j = 0; j < k; ++j) {
    for (index_t i = 0; v && i < n; ++i) put(i, conj_if((*v)(i, j)));
    g.rowptr.push_back(g.nnz());
  }
  return g;
}

/// The pivot order of an n x n matrix (or of its embedding), with k more variables at the end.
std::vector<int> with_border(const std::vector<int>& order, index_t n, index_t k) {
  if (order.empty()) return {};
  std::vector<index_t> variables(static_cast<std::size_t>(n));
  std::iota(variables.begin(), variables.end(), index_t{0});
  const auto position = [&](index_t i) {
    const auto q = static_cast<std::size_t>(i), two = static_cast<std::size_t>(n + i);
    return order.size() > static_cast<std::size_t>(n) ? std::min(order[q], order[two]) : order[q];
  };
  std::sort(variables.begin(), variables.end(),
            [&](index_t p, index_t q) { return position(p) < position(q); });
  std::vector<int> out(static_cast<std::size_t>(n + k));
  for (index_t q = 0; q < n; ++q)
    out[static_cast<std::size_t>(variables[static_cast<std::size_t>(q)])] = static_cast<int>(q) + 1;
  std::iota(out.begin() + n, out.end(), static_cast<int>(n) + 1);
  return out;
}

/// c^H t c for the columns `of` of c (t: k x k, column-major).
template <class T>
DenseMatrix<T> congruent(const std::vector<Wide<T>>& t, const std::vector<Wide<T>>& c, index_t k,
                         const std::vector<index_t>& of) {
  const auto m = static_cast<index_t>(of.size());
  const auto at = [&](index_t i, index_t j) { return static_cast<std::size_t>(i + j * k); };
  DenseMatrix<T> out(m, m);
  std::vector<Wide<T>> tc(static_cast<std::size_t>(k));
  for (index_t j = 0; j < m; ++j) {
    for (index_t i = 0; i < k; ++i) {
      Wide<T> sum(0.0);
      for (index_t r = 0; r < k; ++r)
        sum = sum + t[at(i, r)] * c[at(r, of[static_cast<std::size_t>(j)])];
      tc[static_cast<std::size_t>(i)] = sum;
    }
    for (index_t i = 0; i < m; ++i) {
      Wide<T> sum(0.0);
      for (index_t r = 0; r < k; ++r)
        sum = sum + conjugate(c[at(r, of[static_cast<std::size_t>(i)])]) *
                        tc[static_cast<std::size_t>(r)];
      out(i, j) = to_scalar(sum);
    }
  }
  return out;
}

/// Finds c with c^H t c = diag(theta) for a Hermitian t (k x k) whose eigenvalues may differ by far
/// more than double precision holds: the eigenvectors of t as rounded to double take care of the
/// largest eigenvalues; what is left of the others, orthogonal to those, is next. false: one of the
/// theta is not above `least`.
template <class T>
bool diagonalize(const std::vector<Wide<T>>& t, index_t k, double least, std::vector<Wide<T>>& c,
                 std::vector<double>& theta) {
  using lapack::fint;
  constexpr double kTogether = 1e-6;
  const auto at = [&](index_t i, index_t j) { return static_cast<std::size_t>(i + j * k); };
  c.assign(static_cast<std::size_t>(k * k), Wide<T>(0.0));
  for (index_t j = 0; j < k; ++j) c[at(j, j)] = Wide<T>(1.0);
  theta.assign(static_cast<std::size_t>(k), 0.0);
  std::vector<index_t> left(static_cast<std::size_t>(k));
  std::iota(left.begin(), left.end(), index_t{0});
  while (!left.empty()) {
    const auto m = static_cast<index_t>(left.size());
    DenseMatrix<T> v = congruent<T>(t, c, k, left);
    std::vector<double> w(left.size());
    for (index_t j = 0; j < m; ++j)
      for (index_t i = 0; i < m; ++i)
        if (!std::isfinite(std::abs(v(i, j)))) return false;
    lapack::heev('V', 'L', static_cast<fint>(m), v.data(), static_cast<fint>(m), w.data());
    const std::vector<Wide<T>> old = c;
    for (index_t j = 0; j < m; ++j)
      for (index_t i = 0; i < k; ++i) {
        Wide<T> sum(0.0);
        for (index_t r = 0; r < m; ++r)
          sum = sum + old[at(i, left[static_cast<std::size_t>(r)])] * Wide<T>(v(r, j));
        c[at(i, left[static_cast<std::size_t>(j)])] = sum;
      }
    const DenseMatrix<T> d = congruent<T>(t, c, k, left);
    double most = 0.0;
    for (index_t j = 0; j < m; ++j) most = std::max(most, std::abs(d(j, j)));
    if (!(most > least)) return false;
    std::vector<index_t> rest;
    for (index_t j = 0; j < m; ++j)
      if (!(std::abs(d(j, j)) >= kTogether * most)) rest.push_back(j);
    for (index_t b = 0; b < m; ++b) {
      if (!(std::abs(d(b, b)) >= kTogether * most)) continue;
      const index_t col = left[static_cast<std::size_t>(b)];
      theta[static_cast<std::size_t>(col)] = std::real(d(b, b));
      if (!(std::abs(d(b, b)) > least)) return false;
      for (const index_t j : rest) {
        const Wide<T> f(d(b, j) * T(1.0 / std::real(d(b, b))));
        for (index_t i = 0; i < k; ++i) {
          Wide<T>& out = c[at(i, left[static_cast<std::size_t>(j)])];
          out = out - c[at(i, col)] * f;
        }
      }
    }
    for (index_t& j : rest) j = left[static_cast<std::size_t>(j)];
    left = std::move(rest);
  }
  return true;
}

/// K(s) bordered with vectors on which it is small, factorized; see check_count().
template <class T>
class Bordered {
 public:
  /// options, order: of a factorization of K. v: the border.
  Bordered(const ShiftedPencil<T>& pencil, double s, const DenseMatrix<T>& v, FactorOptions options,
           const std::vector<int>& order)
      : n_(pencil.order()),
        k_(v.cols()),
        s_(s),
        b_(pencil.b()),
        ga_(bordered(&pencil.a(), n_, k_, &v)),
        gb_(bordered<T>(pencil.b(), n_, k_, nullptr)),
        g_(ga_, &gb_),
        fac_(make_mumps_factorization<T>(options)) {
    fac_->set_pivot_order(with_border(order, n_, k_));
    fac_->analyze(g_, 1.0, -s);
    if (options.max_memory_mb > 0 && fac_->estimate().incore_mb > options.max_memory_mb) return;
    fac_->set_null_pivot_detection(false);
    if (!fac_->factorize(1.0, -s)) return;
    const Rounding<T> r = measure(g_, *fac_, s, equilibration(g_, s), std::min(n_, kFirstVectors));
    margin_ = r.margin;
    if (!r.known || !(margin_ >= kErrorFactor)) return;
    std::vector<Wide<T>> rhs(static_cast<std::size_t>((n_ + k_) * k_), Wide<T>(0.0)), z;
    for (index_t j = 0; j < k_; ++j) rhs[at(n_ + j, j)] = Wide<T>(1.0);
    double error = 0.0;
    if (!solve(rhs, k_, z, error)) return;
    std::vector<Wide<T>> t(static_cast<std::size_t>(k_ * k_));
    for (index_t j = 0; j < k_; ++j)
      for (index_t i = 0; i < k_; ++i)
        t[static_cast<std::size_t>(i + j * k_)] =
            Wide<T>(0.5) * (z[at(n_ + i, j)] + conjugate(z[at(n_ + j, i)]));
    if (!diagonalize<T>(t, k_, 4.0 * static_cast<double>(k_) * error, basis_, theta_)) return;
    below_ = fac_->inertia().neg -
             std::count_if(theta_.begin(), theta_.end(), [](double value) { return value < 0.0; });
    certain_ = true;
  }

  bool certain() const { return certain_; }
  index_t below() const { return below_; }
  double margin() const { return margin_; }

  /// q_ij = (B x_i)^H K^-1 (B x_j); false if the solves do not converge.
  bool side_form(const DenseMatrix<T>& x, DenseMatrix<T>& q) {
    const index_t m = x.cols();
    std::vector<Wide<T>> rhs(static_cast<std::size_t>((n_ + k_) * m), Wide<T>(0.0)), u;
    for (index_t j = 0; j < m; ++j)
      for (index_t i = 0; i < n_; ++i) {
        Wide<T> sum(b_ ? T(0) : x(i, j));
        for (index_t p = b_ ? b_->rowptr[i] : 0; b_ && p < b_->rowptr[i + 1]; ++p)
          sum = sum + Wide<T>(b_->values[p]) * Wide<T>(x(b_->colind[p], j));
        rhs[at(i, j)] = sum;
      }
    double error = 0.0;
    if (!solve(rhs, m, u, error)) return false;
    // With G [u; t] = [b; 0]: b^H K^-1 b = b^H u - t^H T^-1 t, and T^-1 = C diag(1/theta) C^H.
    std::vector<Wide<T>> t(static_cast<std::size_t>(k_ * m));
    for (index_t j = 0; j < m; ++j)
      for (index_t r = 0; r < k_; ++r) {
        Wide<T> sum(0.0);
        for (index_t i = 0; i < k_; ++i)
          sum = sum + conjugate(basis_[static_cast<std::size_t>(i + r * k_)]) * u[at(n_ + i, j)];
        t[static_cast<std::size_t>(r + j * k_)] = sum;
      }
    q.resize(m, m);
    for (index_t j = 0; j < m; ++j)
      for (index_t i = 0; i < m; ++i) {
        Wide<T> sum(0.0);
        for (index_t r = 0; r < n_; ++r) sum = sum + conjugate(rhs[at(r, i)]) * u[at(r, j)];
        for (index_t r = 0; r < k_; ++r)
          sum = sum - conjugate(t[static_cast<std::size_t>(r + i * k_)]) *
                          t[static_cast<std::size_t>(r + j * k_)] *
                          Wide<T>(1.0 / theta_[static_cast<std::size_t>(r)]);
        q(i, j) = to_scalar(sum);
      }
    return true;
  }

 private:
  std::size_t at(index_t i, index_t j) const { return static_cast<std::size_t>(i + j * (n_ + k_)); }

  // G z = rhs, refined with residuals in double-double arithmetic. error: of the last k_ rows.
  bool solve(const std::vector<Wide<T>>& rhs, index_t m, std::vector<Wide<T>>& z, double& error) {
    constexpr int kMostSteps = 60;
    constexpr double kConverged = 1e-26;  // far below e
    const index_t order = n_ + k_;
    z.assign(rhs.size(), Wide<T>(0.0));
    std::vector<Wide<T>> r = rhs;
    DenseMatrix<T> d(order, m);
    double before = kInf;
    for (int step = 0; step < kMostSteps; ++step) {
      for (index_t j = 0; j < m; ++j)
        for (index_t i = 0; i < order; ++i) d(i, j) = to_scalar(r[at(i, j)]);
      fac_->solve(d.data(), m, d.ld());
      double change = 0.0;  // relative to each column
      error = 0.0;
      for (index_t j = 0; j < m; ++j) {
        double most = 0.0, moved = 0.0;
        for (index_t i = 0; i < order; ++i) {
          z[at(i, j)] = z[at(i, j)] + Wide<T>(d(i, j));
          most = std::max(most, std::abs(to_scalar(z[at(i, j)])));
          moved = std::max(moved, std::abs(d(i, j)));
          if (i >= n_) error = std::max(error, std::abs(d(i, j)));
        }
        if (!std::isfinite(moved)) return false;
        if (most > 0.0) change = std::max(change, moved / most);
      }
      if (change <= kConverged) return true;
      // Down to the rounding of the residuals the corrections stay as large as they are.
      if (step > 0 && !(change < 0.5 * before)) return change < 1e-12;
      before = change;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (index_t i = 0; i < order; ++i)
        for (index_t j = 0; j < m; ++j) {
          Wide<T> sum = rhs[at(i, j)];
          for (index_t p = ga_.rowptr[i]; p < ga_.rowptr[i + 1]; ++p)
            sum = sum - Wide<T>(ga_.values[p]) * z[at(ga_.colind[p], j)];
          for (index_t p = gb_.rowptr[i]; p < gb_.rowptr[i + 1]; ++p)
            sum = sum + Wide<T>(gb_.values[p]) * Wide<T>(s_) * z[at(gb_.colind[p], j)];
          r[at(i, j)] = sum;
        }
    }
    return false;
  }

  static constexpr double kInf = std::numeric_limits<double>::infinity();
  index_t n_, k_;
  double s_;
  const CsrMatrix<T>* b_;
  CsrMatrix<T> ga_, gb_;
  ShiftedPencil<T> g_;
  std::unique_ptr<SparseFactorization<T>> fac_;
  std::vector<Wide<T>> basis_;  ///< C^H T C = diag(theta)
  std::vector<double> theta_;
  double margin_ = 0.0;
  bool certain_ = false;
  index_t below_ = 0;
};

/// What check_count() finds at s, with the bordered factorization if one was needed.
template <class T>
struct Checked {
  CheckedCount count;
  std::unique_ptr<Bordered<T>> border;
};

template <class T>
Checked<T> check(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac, double s,
                 index_t nu) {
  const index_t n = pencil.order();
  Checked<T> out;
  out.count.nu = nu;
  // Double-precision factors in core, beside those of the main object.
  FactorOptions options = fac.options();
  options.precision = FactorPrecision::Double;
  options.blr = options.blr_estimates = false;
  options.out_of_core = options.ooc_on_memory_error = false;
  // For each entry of the border: eight double-double numbers, the bordered matrix twice, blocks.
  constexpr double kBorderBytes = 25.0 * sizeof(T);
  const auto room = [&](index_t m) {
    const double left =
        budget_left(c) - kBorderBytes * static_cast<double>(n) * static_cast<double>(m);
    options.max_memory_mb = 0.95 * std::max(left, 0.0) / 1e6;
    return left > 0.0;
  };
  std::unique_ptr<SparseFactorization<T>> twin;
  if (inexact_factor(fac.options())) {
    PhaseScope phase(c.clock, Phase::Certificate);
    if (!room(kFirstVectors)) return out;
    twin = make_mumps_factorization<T>(options);
    twin->set_pivot_order(fac.pivot_order());
    twin->analyze(pencil, 1.0, -s);
    if (twin->estimate().incore_mb > options.max_memory_mb) return out;
    twin->set_null_pivot_detection(false);
    if (!twin->factorize(1.0, -s)) return out;
  } else if (!(c.held.shift == s && fac.inertia().valid) &&
             !try_refactorize_at(c, fac, s, /*detection_off=*/true)) {
    return out;
  }
  PhaseScope phase(c.clock, Phase::Certificate);
  SparseFactorization<T>& exact = twin ? *twin : fac;
  const index_t again = exact.inertia().neg;
  const std::vector<double> d = equilibration(pencil, s);
  double margin = 0.0, border_margin = 0.0;
  index_t near = 0, vectors = 0;
  for (index_t m = std::min(n, kFirstVectors);; m = std::min({n, 4 * m, kMostVectors})) {
    if (!room(m)) break;
    Rounding<T> r = measure(pencil, exact, s, d, m);
    if (!r.known) break;
    margin = r.margin;
    near = r.near;
    vectors = m;
    if (margin >= kErrorFactor) {
      out.count = {true, again, 0.0};
      break;
    }
    out.count.error = r.error;
    const bool last = m == n || m == kMostVectors;
    if (near < m || last) {
      for (index_t j = 0; j < m; ++j)
        for (index_t i = 0; i < n; ++i) r.vectors(i, j) *= T(1.0 / d[static_cast<std::size_t>(i)]);
      out.border = std::make_unique<Bordered<T>>(pencil, s, r.vectors, options, fac.pivot_order());
      border_margin = out.border->margin();
      if (out.border->certain()) {
        out.count.certain = true;
        out.count.nu = out.border->below();
        break;
      }
      out.border.reset();
      // Next to an eigenvalue with many copies there are more such vectors than these.
      if (border_margin >= kErrorFactor) break;
    }
    if (last) break;
  }
  event(c, "count_check",
        {{"s", s},
         {"nu", static_cast<std::int64_t>(nu)},
         {"nu_again", static_cast<std::int64_t>(again)},
         {"nu_checked", static_cast<std::int64_t>(out.count.nu)},
         {"certain", out.count.certain},
         {"margin", margin},
         {"near", static_cast<std::int64_t>(near)},
         {"vectors", static_cast<std::int64_t>(vectors)},
         {"border_margin", border_margin}});
  return out;
}

// check(), with a factorization that fails (memory, a MUMPS error) as one more count that is not
// certain.
template <class T>
Checked<T> try_check(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac, double s,
                     index_t nu) {
  std::string why;
  try {
    return check(c, pencil, fac, s, nu);
  } catch (const Error& e) {
    if (e.code() == Error::Code::Internal) throw;
    why = e.what();
  } catch (const std::bad_alloc&) {
    why = "allocation failure (std::bad_alloc)";
  }
  event(c, "count_check_failed", {{"s", s}, {"reason", why}});
  Checked<T> out;
  out.count.nu = nu;
  return out;
}

}  // namespace

// x^H E x for ||x||_B = 1: |E_ij| <= unit * sqrt(k_i k_j) with k_i = max_j |K_ij|, the sum of
// k_i |x_i|^2 is at most max_i (k_i / b_ii) times that of b_ii |x_i|^2, which is at most 1 / theta.
template <class T>
bool count_needs_check(const Ctx& c, const ShiftedPencil<T>& pencil, double s, bool detection_off,
                       double width) {
  if (detection_off) return true;
  const auto n = static_cast<std::size_t>(pencil.order());
  std::vector<double> k(n, 0.0), b(n, 1.0);
  bool diagonal = true;
  const auto add = [&](const CsrMatrix<T>& m, double factor) {
    for (std::size_t i = 0; i < n; ++i) {
      double most = 0.0;
      for (index_t p = m.rowptr[i]; p < m.rowptr[i + 1]; ++p)
        most = std::max(most, std::abs(m.values[static_cast<std::size_t>(p)]));
      k[i] += factor * most;
    }
  };
  add(pencil.a(), 1.0);
  if (const CsrMatrix<T>* m = pencil.b()) {
    add(*m, std::abs(s));
    for (std::size_t i = 0; i < n; ++i)
      for (index_t p = m->rowptr[i]; p < m->rowptr[i + 1]; ++p) {
        if (m->colind[static_cast<std::size_t>(p)] == static_cast<std::int32_t>(i))
          b[i] = std::real(m->values[static_cast<std::size_t>(p)]);
        else
          diagonal = false;
      }
  } else {
    for (double& v : k) v += std::abs(s);
  }
  double most = 0.0;
  for (std::size_t i = 0; i < n; ++i) most = std::max(most, k[i] / b[i]);
  const double theta = diagonal ? 1.0 : c.b_theta_min > 0.0 ? c.b_theta_min : kUnknownThetaMin;
  return !(kRoundingUnit * most / theta <= kNegligibleMove * width);
}

template <class T>
CheckedCount check_count(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac,
                         double s, index_t nu) {
  return try_check(c, pencil, fac, s, nu).count;
}

template <class T>
index_t pairs_outside(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac, double s,
                      double inside, double error, const std::vector<double>& lambda,
                      const DenseMatrix<T>& x) {
  const index_t n = pencil.order();
  const std::vector<double> d = equilibration(pencil, s);
  std::vector<index_t> near;
  for (index_t j = 0; j < x.cols(); ++j) {
    double size = 0.0;
    for (index_t i = 0; i < n; ++i) size += abs2(x(i, j) * T(1.0 / d[static_cast<std::size_t>(i)]));
    if (!(inside * (lambda[static_cast<std::size_t>(j)] - s) > error * size)) near.push_back(j);
  }
  const auto m = static_cast<index_t>(near.size());
  if (m == 0) return 0;
  const Checked<T> at = try_check(c, pencil, fac, s, 0);
  DenseMatrix<T> v(n, m), q;
  for (index_t j = 0; j < m; ++j)
    std::copy_n(x.col(near[static_cast<std::size_t>(j)]), n, v.col(j));
  if (!at.border || !at.border->side_form(v, q)) return m;
  // Rows and columns scaled to a diagonal of +-1: the entries differ by orders of magnitude.
  std::vector<double> scale(static_cast<std::size_t>(m)), w(static_cast<std::size_t>(m));
  for (index_t j = 0; j < m; ++j)
    scale[static_cast<std::size_t>(j)] = 1.0 / std::sqrt(std::abs(q(j, j)));
  for (index_t j = 0; j < m; ++j)
    for (index_t i = 0; i < m; ++i) {
      q(i, j) *=
          T(inside * scale[static_cast<std::size_t>(i)] * scale[static_cast<std::size_t>(j)]);
      if (!std::isfinite(std::abs(q(i, j)))) return m;
    }
  using lapack::fint;
  lapack::heev('N', 'L', static_cast<fint>(m), q.data(), static_cast<fint>(m), w.data());
  const index_t outside =
      std::count_if(w.begin(), w.end(), [](double value) { return !(value > 0.0); });
  event(c, "count_check_pairs",
        {{"s", s},
         {"near", static_cast<std::int64_t>(m)},
         {"outside", static_cast<std::int64_t>(outside)}});
  return outside;
}

#define HS_INSTANTIATE_COUNT_CHECK(T)                                                            \
  template bool count_needs_check<T>(const Ctx&, const ShiftedPencil<T>&, double, bool, double); \
  template CheckedCount check_count<T>(Ctx&, const ShiftedPencil<T>&, SparseFactorization<T>&,   \
                                       double, index_t);                                         \
  template index_t pairs_outside<T>(Ctx&, const ShiftedPencil<T>&, SparseFactorization<T>&,      \
                                    double, double, double, const std::vector<double>&,          \
                                    const DenseMatrix<T>&);
HS_FOR_EACH_SCALAR(HS_INSTANTIATE_COUNT_CHECK)
#undef HS_INSTANTIATE_COUNT_CHECK

}  // namespace hs::driver
