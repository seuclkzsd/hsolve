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
#include <sstream>
#include <string>

#include "driver/evidence.hpp"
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

}  // namespace

// A sweep takes the root of what is left; eight leave 11 % of a spread of 1e12.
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

namespace {

/// The errors of the factorization of K(s) in the scaling d, from a few steps of inverse iteration.
template <class T>
struct Rounding {
  bool known = false;      ///< false: a solve failed
  double error = 0.0;      ///< e = ||D E D||, with kErrorFactor
  double margin = 0.0;     ///< how many times larger E would have to be to change the inertia
  index_t near = 0;        ///< on how many of the vectors ||D K D|| is below e
  double least = 0.0;      ///< about the least eigenvalue of D K D, in absolute value
  DenseMatrix<T> vectors;  ///< orthonormal; they span where ||D K D|| is least
};

template <class T>
Rounding<T> measure(const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac, double s,
                    const std::vector<double>& d, index_t m, int steps = 3) {
  constexpr std::uint64_t kSeed = 20261225;
  const index_t n = pencil.order();
  // The residual of a solve is not known better than to the rounding of its last sum.
  double error = 0.5 * std::numeric_limits<double>::epsilon();
  DenseMatrix<T> x(n, m), rhs(n, m), y, ay, by;
  std::vector<double> growth(static_cast<std::size_t>(m));
  for (index_t j = 0; j < m; ++j)
    linalg::fill_random(x.col(j), n, kSeed, static_cast<std::uint64_t>(j));
  // Where some directions grow far more than the others, little but rounding is left of the later
  // columns, or nothing: new random vectors, to be made orthogonal once more.
  std::uint64_t stream = static_cast<std::uint64_t>(m);
  const auto orthonormal = [&] {
    constexpr int kPasses = 4;
    orthonormalize_columns(x, 0.0);
    for (int pass = 0; pass < kPasses; ++pass) {
      const index_t kept = orthonormalize_columns(x);
      if (kept == m) return true;
      DenseMatrix<T> full(n, m);
      std::copy_n(x.data(), n * kept, full.data());
      for (index_t j = kept; j < m; ++j) linalg::fill_random(full.col(j), n, kSeed, stream++);
      x = std::move(full);
    }
    return false;
  };
  Rounding<T> r;
  for (int step = 0; step < steps; ++step) {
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
  r.least = 1.0 / *std::max_element(growth.begin(), growth.end());
  r.vectors = std::move(x);
  return r;
}

/// Of the space that the orthonormal columns v span: the vectors on which D K D is diagonal, in the
/// order of these values. least: the values, absolutely.
template <class T>
void sort_by_size(const ShiftedPencil<T>& pencil, double s, const std::vector<double>& d,
                  DenseMatrix<T>& v, std::vector<double>& least) {
  using lapack::fint;
  const index_t n = v.rows(), m = v.cols();
  DenseMatrix<T> y(n, m), ay, by, h(m, m);
  for (index_t j = 0; j < m; ++j)
    for (index_t i = 0; i < n; ++i) y(i, j) = v(i, j) * T(d[static_cast<std::size_t>(i)]);
  apply_block(&pencil.a(), y, ay);
  apply_block(pencil.b(), y, by);
  for (index_t j = 0; j < m; ++j)
    for (index_t i = 0; i < n; ++i)
      y(i, j) = (ay(i, j) - T(s) * by(i, j)) * T(d[static_cast<std::size_t>(i)]);
  linalg::gram(n, m, v.data(), v.ld(), y.data(), y.ld(), h.data(), h.ld());
  for (index_t j = 0; j < m; ++j)
    for (index_t i = 0; i <= j; ++i) {
      h(i, j) = T(0.5) * (h(i, j) + conj_if(h(j, i)));
      h(j, i) = conj_if(h(i, j));
    }
  std::vector<double> w(static_cast<std::size_t>(m));
  lapack::heev('V', 'U', static_cast<fint>(m), h.data(), static_cast<fint>(m), w.data());
  std::vector<index_t> order(static_cast<std::size_t>(m));
  std::iota(order.begin(), order.end(), index_t{0});
  std::sort(order.begin(), order.end(), [&](index_t p, index_t q) {
    return std::abs(w[static_cast<std::size_t>(p)]) < std::abs(w[static_cast<std::size_t>(q)]);
  });
  DenseMatrix<T> turn(m, m), out(n, m);
  least.clear();
  for (index_t q = 0; q < m; ++q) {
    const index_t j = order[static_cast<std::size_t>(q)];
    std::copy_n(h.col(j), m, turn.col(q));
    least.push_back(std::abs(w[static_cast<std::size_t>(j)]));
  }
  linalg::multiply(n, m, m, v.data(), v.ld(), turn.data(), turn.ld(), out.data(), out.ld());
  v = std::move(out);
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

std::string number(double x) {
  std::ostringstream os;
  os.precision(3);
  os << x;
  return os.str();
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
    std::vector<Wide<T>> rhs(static_cast<std::size_t>((n_ + k_) * k_), Wide<T>(0.0));
    for (index_t j = 0; j < k_; ++j) rhs[at(n_ + j, j)] = Wide<T>(1.0);
    double error = 0.0;
    if (!solve(rhs, k_, z_, error)) return;
    t_.resize(static_cast<std::size_t>(k_ * k_));
    for (index_t j = 0; j < k_; ++j)
      for (index_t i = 0; i < k_; ++i)
        t_[static_cast<std::size_t>(i + j * k_)] =
            Wide<T>(0.5) * (z_[at(n_ + i, j)] + conjugate(z_[at(n_ + j, i)]));
    solved_ = true;
    std::vector<double> theta;
    if (!diagonalize<T>(t_, k_, 4.0 * static_cast<double>(k_) * error, basis_, theta)) return;
    below_ = fac_->inertia().neg -
             std::count_if(theta.begin(), theta.end(), [](double value) { return value < 0.0; });
    certain_ = true;
  }

  /// The count by proven bounds (bordered_count). The factors are released.
  std::optional<index_t> proven(const std::vector<int>& order, const FactorOptions& options,
                                std::string& why) {
    why = "near singular with the border (margin " + number(margin_) + ")";
    if (!solved_) return std::nullopt;
    fac_.reset();
    if (!certain_) {
      std::vector<double> theta;
      diagonalize<T>(t_, k_, 0.0, basis_, theta);
    }
    // Moved by twice what covers the rounding errors: the second part bounds G^-1.
    const std::vector<double> move = count_moves(g_, s_);
    const double error = error_of_solution(move);
    const auto negative = negative_of(error);
    why = "signs of the small matrix (error " + number(error) + ")";
    if (!negative) return std::nullopt;
    const index_t m = n_ + k_;
    const CsrMatrix<T> g = g_.assemble_full(1.0, -s_);
    CsrMatrix<T> twice;
    twice.nrows = twice.ncols = m;
    for (index_t i = 0; i < m; ++i) {
      twice.colind.push_back(static_cast<std::int32_t>(i));
      twice.values.push_back(T(2.0 * move[static_cast<std::size_t>(i)]));
      twice.rowptr.push_back(i + 1);
    }
    const ShiftedPencil<T> moved(g, &twice);
    InertiaCounter<T> counter(moved, with_border(order, n_, k_), options);
    const auto [below, above] = counter.count_pair(1.0, 1.0, 1.0, -1.0, false);
    why = "two counts";
    if (!below.valid || !above.valid || below.neg != above.neg) return std::nullopt;
    why = "";
    return below.neg - *negative;
  }

  bool certain() const { return certain_; }
  index_t below() const { return below_; }
  double margin() const { return margin_; }

 private:
  std::size_t at(index_t i, index_t j) const { return static_cast<std::size_t>(i + j * (n_ + k_)); }

  // G z = rhs, refined with residuals in double-double arithmetic. error: of the last k_ rows.
  bool solve(const std::vector<Wide<T>>& rhs, index_t m, std::vector<Wide<T>>& z, double& error) {
    constexpr int kMostSteps = 60;
    constexpr double kConverged = 1e-30;  // the entries of G may differ by 1e12 and more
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

  // Largest error of the entries of z_ in the last k_ rows. With the residuals r_j = e_j - G z_j,
  //   e_i^H G^-1 e_j = e_i^H z_j + z_i^H r_j + r_i^H G^-1 r_j,
  // and |x^H G^-1 x| <= sum_l |x_l|^2 / F_ll if G - F and G + F have the same inertia, F =
  // diag(move).
  double error_of_solution(const std::vector<double>& move) const {
    constexpr double kWideUnit = 0x1p-100;  // of a product and a sum, complex ones included
    const index_t order = n_ + k_;
    DenseMatrix<double> r(order, k_), z(order, k_);  // absolute values, those of r bounded
    std::vector<double> q(static_cast<std::size_t>(k_), 0.0);
#pragma omp parallel for schedule(dynamic)
    for (index_t j = 0; j < k_; ++j)
      for (index_t i = 0; i < order; ++i) {
        Wide<T> sum(i == n_ + j ? 1.0 : 0.0);
        double size = i == n_ + j ? 1.0 : 0.0;
        index_t entries = 8;
        for (const CsrMatrix<T>* m : {&ga_, &gb_}) {
          const double factor = m == &ga_ ? 1.0 : s_;
          entries += m->rowptr[i + 1] - m->rowptr[i];
          for (index_t p = m->rowptr[i]; p < m->rowptr[i + 1]; ++p) {
            const Wide<T>& x = z_[at(m->colind[p], j)];
            const Wide<T> product = Wide<T>(m->values[p]) * Wide<T>(factor) * x;
            sum = m == &ga_ ? sum - product : sum + product;
            size += std::abs(m->values[p]) * std::abs(factor) * std::abs(to_scalar(x));
          }
        }
        const double bound =
            std::abs(to_scalar(sum)) + static_cast<double>(entries) * kWideUnit * size;
        r(i, j) = bound;
        z(i, j) = std::abs(to_scalar(z_[at(i, j)]));
        q[static_cast<std::size_t>(j)] += bound * bound / move[static_cast<std::size_t>(i)];
      }
    double most = 0.0;
#pragma omp parallel for reduction(max : most) schedule(static)
    for (index_t j = 0; j < k_; ++j)
      for (index_t i = 0; i < k_; ++i) {
        double sum = std::sqrt(q[static_cast<std::size_t>(i)] * q[static_cast<std::size_t>(j)]);
        for (index_t l = 0; l < order; ++l) sum += z(l, i) * r(l, j);
        most = std::max(most, sum);
      }
    return 1.01 * most;
  }

  // The negative eigenvalues of t_, whose entries are wrong by up to `error`. C^H t_ C is close to
  // diagonal for C = basis_, and scaled to a diagonal of +-1 it keeps its inertia as long as the
  // rest has a norm below 1. nullopt: not certain.
  std::optional<index_t> negative_of(double error) const {
    std::vector<index_t> all(static_cast<std::size_t>(k_));
    std::iota(all.begin(), all.end(), index_t{0});
    const DenseMatrix<T> m = congruent<T>(t_, basis_, k_, all);
    double size = 0.0;
    for (const Wide<T>& v : t_) size = std::max(size, std::abs(to_scalar(v)));
    const double each = error + static_cast<double>(4 * k_ + 16) * 0x1p-100 * size;
    std::vector<double> sum(static_cast<std::size_t>(k_), 0.0), root(sum);
    index_t negative = 0;
    for (index_t j = 0; j < k_; ++j) {
      for (index_t i = 0; i < k_; ++i)
        sum[static_cast<std::size_t>(j)] +=
            std::abs(to_scalar(basis_[static_cast<std::size_t>(i + j * k_)])) * (1.0 + 1e-15);
      const double d = std::real(m(j, j));
      if (!(std::abs(d) > 0.0) || !std::isfinite(d)) return std::nullopt;
      root[static_cast<std::size_t>(j)] = std::sqrt(std::abs(d));
      negative += d < 0.0;
    }
    for (index_t j = 0; j < k_; ++j) {
      double row = 0.0;
      for (index_t i = 0; i < k_; ++i) {
        const auto ui = static_cast<std::size_t>(i), uj = static_cast<std::size_t>(j);
        const double off = i == j ? 0.0 : std::abs(m(i, j));
        row += (off + 1e-15 * std::abs(m(i, j)) + each * sum[ui] * sum[uj]) / (root[ui] * root[uj]);
      }
      if (!(row < 0.99)) return std::nullopt;
    }
    return negative;
  }

  static constexpr double kInf = std::numeric_limits<double>::infinity();
  index_t n_, k_;
  double s_;
  CsrMatrix<T> ga_, gb_;
  ShiftedPencil<T> g_;
  std::unique_ptr<SparseFactorization<T>> fac_;
  double margin_ = 0.0;
  bool solved_ = false, certain_ = false;
  index_t below_ = 0;
  std::vector<Wide<T>> z_;      ///< G^-1 [0; I]
  std::vector<Wide<T>> t_;      ///< its last rows, made Hermitian
  std::vector<Wide<T>> basis_;  ///< C with C^H T C = diag(theta)
};

/// The options of a factorization of K with a border, and the room for one.
template <class T>
class BorderOptions {
 public:
  // Double-precision factors in core, beside those of the main object.
  BorderOptions(const Ctx& c, const SparseFactorization<T>& fac, index_t n)
      : options(fac.options()), c_(c), n_(n) {
    options.precision = FactorPrecision::Double;
    options.blr = options.blr_estimates = false;
    options.out_of_core = options.ooc_on_memory_error = false;
  }
  /// Beside a border of m vectors; false: there is none.
  bool room(index_t m) {
    // For each entry of the border: eight double-double numbers, the bordered matrix twice, blocks.
    constexpr double kBorderBytes = 25.0 * sizeof(T);
    const double left =
        budget_left(c_) - kBorderBytes * static_cast<double>(n_) * static_cast<double>(m);
    options.max_memory_mb = 0.95 * std::max(left, 0.0) / 1e6;
    return left > 0.0;
  }
  FactorOptions options;

 private:
  const Ctx& c_;
  index_t n_;
};

/// The exact factors at s: those of fac, or of a twin beside inexact ones. nullptr: none.
template <class T>
SparseFactorization<T>* exact_factors(Ctx& c, const ShiftedPencil<T>& pencil,
                                      SparseFactorization<T>& fac, double s, BorderOptions<T>& with,
                                      std::unique_ptr<SparseFactorization<T>>& twin) {
  if (!inexact_factor(fac.options())) {
    const bool held = c.held.shift == s && fac.inertia().valid;
    return held || try_refactorize_at(c, fac, s, /*detection_off=*/true) ? &fac : nullptr;
  }
  PhaseScope phase(c.clock, Phase::Certificate);
  if (!with.room(kFirstVectors)) return nullptr;
  twin = make_mumps_factorization<T>(with.options);
  twin->set_pivot_order(fac.pivot_order());
  twin->analyze(pencil, 1.0, -s);
  if (twin->estimate().incore_mb > with.options.max_memory_mb) return nullptr;
  twin->set_null_pivot_detection(false);
  return twin->factorize(1.0, -s) ? twin.get() : nullptr;
}

/// The vectors of a border, for K itself.
template <class T>
void unscale(DenseMatrix<T>& v, const std::vector<double>& d) {
  for (index_t j = 0; j < v.cols(); ++j)
    for (index_t i = 0; i < v.rows(); ++i) v(i, j) *= T(1.0 / d[static_cast<std::size_t>(i)]);
}

template <class T>
CheckedCount check(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac, double s,
                   index_t nu) {
  const index_t n = pencil.order();
  CheckedCount out;
  out.nu = nu;
  BorderOptions<T> with(c, fac, n);
  std::unique_ptr<SparseFactorization<T>> twin;
  SparseFactorization<T>* const factors = exact_factors(c, pencil, fac, s, with, twin);
  if (!factors) return out;
  PhaseScope phase(c.clock, Phase::Certificate);
  SparseFactorization<T>& exact = *factors;
  const index_t again = exact.inertia().neg;
  const std::vector<double> d = equilibration(pencil, s);
  double margin = 0.0, border_margin = 0.0;
  index_t near = 0, vectors = 0;
  for (index_t m = std::min(n, kFirstVectors);; m = std::min({n, 4 * m, kMostVectors})) {
    if (!with.room(m)) break;
    Rounding<T> r = measure(pencil, exact, s, d, m);
    if (!r.known) break;
    margin = r.margin;
    near = r.near;
    vectors = m;
    if (margin >= kErrorFactor) {
      out = {true, again, 0.0};
      break;
    }
    out.error = r.error;
    const bool last = m == n || m == kMostVectors;
    if (near < m || last) {
      unscale(r.vectors, d);
      const Bordered<T> border(pencil, s, r.vectors, with.options, fac.pivot_order());
      border_margin = border.margin();
      if (border.certain()) {
        out.certain = true;
        out.nu = border.below();
        break;
      }
      // Next to an eigenvalue with many copies there are more such vectors than these.
      if (border_margin >= kErrorFactor) break;
    }
    if (last) break;
  }
  event(c, "count_check",
        {{"s", s},
         {"nu", static_cast<std::int64_t>(nu)},
         {"nu_again", static_cast<std::int64_t>(again)},
         {"nu_checked", static_cast<std::int64_t>(out.nu)},
         {"certain", out.certain},
         {"margin", margin},
         {"near", static_cast<std::int64_t>(near)},
         {"vectors", static_cast<std::int64_t>(vectors)},
         {"border_margin", border_margin}});
  return out;
}

// work(), with a factorization that fails (memory, a MUMPS error) as one more count that is not
// certain (`none`).
template <class Result, class Work>
Result unless_it_fails(Ctx& c, double s, Result none, Work work) {
  std::string why;
  try {
    return work();
  } catch (const Error& e) {
    if (e.code() == Error::Code::Internal) throw;
    why = e.what();
  } catch (const std::bad_alloc&) {
    why = "allocation failure (std::bad_alloc)";
  }
  event(c, "count_check_failed", {{"s", s}, {"reason", why}});
  return none;
}

}  // namespace

// x^H E x for ||x||_B = 1: |E_ij| <= unit * sqrt(k_i k_j) with k_i = max_j |K_ij|, the sum of
// k_i |x_i|^2 is at most max_i (k_i / b_ii) times that of b_ii |x_i|^2, which is at most 1 / theta.
template <class T>
bool count_needs_check(const Ctx& c, const ShiftedPencil<T>& pencil, double s, bool detection_off,
                       double width) {
  if (detection_off) return true;
  const CsrMatrix<T>& a = pencil.a();
  const CsrMatrix<T>* b = pencil.b();
  const auto row_most = [](const CsrMatrix<T>& m, index_t i) {
    double most = 0.0;
    for (index_t p = m.rowptr[i]; p < m.rowptr[i + 1]; ++p)
      most = std::max(most, std::abs(m.values[static_cast<std::size_t>(p)]));
    return most;
  };
  double most = 0.0;
  bool diagonal = true;
#pragma omp parallel for reduction(max : most) reduction(&& : diagonal) schedule(static)
  for (index_t i = 0; i < pencil.order(); ++i) {
    double k = row_most(a, i) + std::abs(s) * (b ? row_most(*b, i) : 1.0), b_ii = 1.0;
    for (index_t p = b ? b->rowptr[i] : 0; b && p < b->rowptr[i + 1]; ++p) {
      if (b->colind[static_cast<std::size_t>(p)] == static_cast<std::int32_t>(i))
        b_ii = std::real(b->values[static_cast<std::size_t>(p)]);
      else
        diagonal = false;
    }
    most = std::max(most, k / b_ii);
  }
  const double theta = diagonal ? 1.0 : c.b_theta_min > 0.0 ? c.b_theta_min : kUnknownThetaMin;
  return !(kRoundingUnit * most / theta <= kNegligibleMove * width);
}

template <class T>
CheckedCount check_count(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac,
                         double s, index_t nu) {
  return unless_it_fails(c, s, CheckedCount{false, nu, 0.0},
                         [&] { return check(c, pencil, fac, s, nu); });
}

template <class T>
std::optional<CountRecord> bordered_count(Ctx& c, const ShiftedPencil<T>& pencil,
                                          SparseFactorization<T>& fac, double s) {
  // The border holds the vectors on which D K D is not far above what the counts of G are moved by.
  constexpr double kFar = 100.0, kGap = 0.1;
  constexpr int kSteps = 6;  // the border should be close to an invariant space
  const index_t n = pencil.order();
  const auto work = [&]() -> std::optional<CountRecord> {
    BorderOptions<T> with(c, fac, n);
    std::unique_ptr<SparseFactorization<T>> twin;
    // Where a pivot is exactly zero, factors beside s do as well for the inverse iteration.
    SparseFactorization<T>* factors = nullptr;
    for (const double beside : {0.0, 1e-14, -1e-13, 1e-12}) {
      if (beside != 0.0 && s == 0.0) break;
      ++c.retry_work;
      if ((factors = exact_factors(c, pencil, fac, s * (1.0 + beside), with, twin))) break;
    }
    if (!factors) return std::nullopt;
    PhaseScope phase(c.clock, Phase::Certificate);
    const std::vector<double> d = equilibration(pencil, s);
    const double near = kFar * pivot_error(n);
    std::vector<double> size;
    // Where a border is not enough, one of more vectors: those close to it had not converged.
    for (index_t m = std::min(n, kFirstVectors); with.room(m);
         m = std::min({n, 4 * m, kMostVectors})) {
      const bool last = m == std::min(n, kMostVectors);
      Rounding<T> r = measure(pencil, *factors, s, d, m, kSteps);
      if (!r.known) return std::nullopt;
      sort_by_size(pencil, s, d, r.vectors, size);
      auto k =
          static_cast<index_t>(std::upper_bound(size.begin(), size.end(), near) - size.begin());
      if (k == m && !last) continue;
      c.retry_work += 3;
      if (k == 0)
        return bracketed_count(pencil.a(), pencil.b(), s, fac.pivot_order(), with.options);
      // Up to the last gap: what is left is then farther from zero.
      for (index_t q = k + 1; q < m; ++q)
        if (size[static_cast<std::size_t>(q - 1)] <= kGap * size[static_cast<std::size_t>(q)])
          k = q;
      r.vectors.resize_cols(k);
      unscale(r.vectors, d);
      Bordered<T> border(pencil, s, r.vectors, with.options, fac.pivot_order());
      std::string why;
      const std::optional<index_t> nu = border.proven(fac.pivot_order(), with.options, why);
      event(c, "bordered_count",
            {{"s", s},
             {"vectors", static_cast<std::int64_t>(k)},
             {"of", static_cast<std::int64_t>(m)},
             {"least", r.least},
             {"margin", border.margin()},
             {"nu", static_cast<std::int64_t>(nu.value_or(-1))},
             {"failure", why}});
      if (nu) return CountRecord{s, *nu, CountMaker::Counter, true, 0.0};
      if (last || c.retry_work >= kRetryWork) break;
    }
    return std::nullopt;
  };
  return unless_it_fails(c, s, std::optional<CountRecord>{}, work);
}

#define HS_INSTANTIATE_COUNT_CHECK(T)                                                            \
  template std::vector<double> equilibration<T>(const ShiftedPencil<T>&, double);                \
  template bool count_needs_check<T>(const Ctx&, const ShiftedPencil<T>&, double, bool, double); \
  template CheckedCount check_count<T>(Ctx&, const ShiftedPencil<T>&, SparseFactorization<T>&,   \
                                       double, index_t);                                         \
  template std::optional<CountRecord> bordered_count<T>(Ctx&, const ShiftedPencil<T>&,           \
                                                        SparseFactorization<T>&, double);
HS_FOR_EACH_SCALAR(HS_INSTANTIATE_COUNT_CHECK)
#undef HS_INSTANTIATE_COUNT_CHECK

}  // namespace hs::driver
