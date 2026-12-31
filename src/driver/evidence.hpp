// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// The numbers that the verdict (driver/verdict.hpp) is given, measured on the matrices and the
// pairs as they are returned (driver-internal; DESIGN §3.6-8e).
//
// With D = diag(B) and theta <= the least eigenvalue of S = D^-1/2 B D^-1/2, B >= theta D: the norm
// of B^-1 is at most that of (theta D)^-1, and x^H E x <= max_i (e_i / (theta b_ii)) x^H B x for
// |E| bounded by the diagonal e. theta has to be proven (BWeight); an estimate is above the true
// value in most of the problems where it matters, up to 1.9e6 times.
#pragma once

#include <optional>
#include <string>
#include <vector>

#include "driver/internal.hpp"
#include "driver/verdict.hpp"
#include "hsolve/dense.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/sparse.hpp"
#include "hsolve/types.hpp"

namespace hs::driver {

/// theta: S >= value (B = I, or diagonal: 1).
struct BWeight {
  double value = 1.0;
  bool proven = true;
  /// "identity", "diagonal", "gershgorin", "dominance", "incomplete_cholesky", "inertia_count",
  /// "estimate" (not proven), "none"
  std::string source = "identity";
};

/// Smaller bounds of S than this are looked for only where B is not even proven definite by it.
inline constexpr double kLeastWeight = 1e-6;

/// The number of eigenvalues of S below mu, from one factorization of B - mu D: right for some
/// shift within `error` of mu.
struct BShiftCount {
  bool valid = false;
  index_t below = 0;
  double error = 0.0;
};
template <class T>
BShiftCount count_shifted_b(const CsrMatrix<T>& b, double mu, const std::vector<int>& pivot_order,
                            const FactorOptions& options);

/// A lower bound of the least eigenvalue of S by such counts, at a tenth of its estimate
/// (Ctx::b_theta_min), then at kLeastWeight, then as close to zero as the count can tell; 0: there
/// is none, B is indefinite or too close to it. pivot_order: of a factorization on the problem's
/// pattern, or empty.
template <class T>
double prove_b_weight(Ctx& c, const CsrMatrix<T>& b, const std::vector<int>& pivot_order,
                      const FactorOptions& options);

/// The best bound that is cheap, or known from the solve: the count of B - mu D that decided the
/// type (EvidenceLog::b_weight), Gershgorin with several scalings, the incomplete Cholesky proof
/// (norms.hpp, at most once per solve). count: where all of these fail, counts of B - mu D with an
/// analysis of their own.
template <class T>
BWeight b_weight(Ctx& c, const CsrMatrix<T>* b, bool count);

/// Runs the incomplete Cholesky proof of B within half the solve's mean factorization time (at
/// least 0.05 s) unless the solve has settled it, and keeps its result: Ctx::b_scaled_lower,
/// b_theta_min, b_proof_settled.
template <class T>
void settle_b_proof(Ctx& c, const CsrMatrix<T>& b);

/// The lower bound of the least eigenvalue of S from row sums of B in several diagonal scalings;
/// <= 0: none.
template <class T>
double dominance_bound(const CsrMatrix<T>& b);

/// The assumption about a factorization K + E = L D L^H of which only the inertia is known. D is a
/// scaling by which no entry of D K D is larger than 1 (d_i^-2 the largest entry of row i, or an
/// equilibration), t = pivot_error(n) = kCountUnits (16 eps) max(1, (n / 2000)^(2/3)). Then
///   (1) |x^H E x| <= (t / 2) sum_i |x_i|^2 / d_i^2 for the x that nearly solve K x = 0: the span
///       of the eigenvectors of D K D to eigenvalues within 1e-6;
///   (2) ||D E D|| <= 1e-9, for all others.
/// So E moves no eigenvalue of D K D across zero that is farther than t from it: in the quadratic
/// form of K + E the coupling of (1) with the rest costs at most 1e-18 / 1e-6 < t / 2.
/// Measured with E = L D L^H - K multiplied out in 64-bit mantissas, docs/DESIGN.md 3.6-8e.
inline constexpr double kCountUnits = 1000.0;
double pivot_error(index_t n);

/// The error of a count at s as a shift: N(s - e) <= nu <= N(s + e), from that assumption and the
/// rounding of A - s B when it is formed. One look at the matrices, then O(n) for every s.
class CountErrors {
 public:
  template <class T>
  CountErrors(const CsrMatrix<T>& a, const CsrMatrix<T>* b, double weight);
  double operator()(double s) const;

 private:
  std::vector<double> a_most_, b_most_;  ///< largest entries of the rows, over the weight
  double a_sum_ = 0.0, b_sum_ = 0.0;     ///< largest weighted row sums
  double pivot_error_ = 0.0;
  double unit_ = 0.0;  ///< of the arithmetic, sqrt(8) larger if complex
};

/// The diagonal of T = pivot_error(n) D^-2 + R: D K D has a largest entry of about 1 in every row,
/// R = diag(sum_j f_ij) covers the rounding f_ij of forming K = A - s B.
template <class T>
std::vector<double> count_moves(const ShiftedPencil<T>& pencil, double s);

/// N(s) from two factorizations, of K - T and K + T (count_moves). K lies between the two matrices
/// that are factorized in effect, whatever a row of K is worth in units of B: two counts that agree
/// (else nullopt) are N(s), without error. One analysis, in the given pivot order if there is one,
/// and two factorizations without the detection of null pivots, which would refuse every point
/// within 1e-8 ||K|| of an eigenvalue.
template <class T>
std::optional<CountRecord> bracketed_count(const CsrMatrix<T>& a, const CsrMatrix<T>* b, double s,
                                           const std::vector<int>& pivot_order,
                                           const FactorOptions& options);

/// Bounds of the pairs (value, columns of the blocks x, one after the other), in the order given.
struct PairBounds {
  std::vector<double> value;           ///< the bounds are about these: lambda, or the quotients
  std::vector<double> abs_residual;    ///< ||A x - value B x||
  std::vector<double> rel_residual;    ///< the same / (|value| ||B x||), or / ||B x|| for a zero
  std::vector<double> backward_error;  ///< / ((||A|| + |value| ||B||) ||x||)
  std::vector<double> residual;        ///< see VerdictInput
  std::vector<double> defect;
  std::vector<double> entries;   ///< see VerdictInput; 0 where the value is far too large for it
  std::vector<double> quotient;  ///< the Rayleigh quotients of the vectors, correct to a few units
  double gram = 0.0, overlap = 0.0;

  /// The same for some of the pairs, in the order given.
  PairBounds of(const std::vector<index_t>& pairs) const;
  /// The largest entry of X^H B X - I in the column of pair j that belongs to one of `with`.
  double overlap_with(index_t j, const std::vector<index_t>& with) const;

  /// What gram, overlap and defect are taken from (measure()): the entries |x_i^H B x_j - delta_ij|
  /// and |x_i^H (A x_j - value_j B x_j)|; their rounding errors are at most left_i right_j + u and
  /// left_i defect_right_j.
  DenseMatrix<double> gram_entry, defect_entry;
  std::vector<double> left, right, defect_right;
  void measure();
};

/// Residuals in double-double arithmetic, with a bound for the rounding of every entry of its own:
/// not even a penalty of 1e14 on some entries hides the error of the others. O(nnz m + n m^2).
/// at_quotients: every value is replaced by the Rayleigh quotient of its vector, whose error is
/// quadratic in that of the vector; in double precision it rounds by units of the entries of A.
template <class T>
PairBounds bound_pairs(const CsrMatrix<T>& a, const CsrMatrix<T>* b, double weight,
                       const std::vector<double>& lambda,
                       const std::vector<const DenseMatrix<T>*>& x, double norm2_a, double norm2_b,
                       bool at_quotients = false);

/// 1e-12 of the median over the rows of max_j |a_ij| / sqrt(b_ii b_jj) (VerdictInput::zero_unit);
/// where that is 0, 1e-30 of the smallest one that is not.
template <class T>
double zero_unit(const CsrMatrix<T>& a, const CsrMatrix<T>* b);

/// What the verdict needs of the matrices, found once per solve (proofs()).
struct Proofs {
  BWeight weight;
  double usable = 1.0;  ///< the weight, or 1 where there is none: numbers that prove nothing then
  CountErrors errors;
  double zero_unit = 0.0;
};
/// They are kept in Ctx::proofs.
template <class T>
const Proofs& proofs(Ctx& c, const CsrMatrix<T>& a, const CsrMatrix<T>* b);

/// Writes a verdict to SolveReport::verdict and to the event log. With the environment variable
/// HS_VERDICT_LOG = FILE it appends a line of JSON for every solve: the verdict, the reasons and
/// the evidence; with HS_VERDICT_DUMP = DIR the problem and the pairs as well where it refuses.
template <class T>
void record_verdict(Ctx& c, const CsrMatrix<T>& a, const CsrMatrix<T>* b, const VerdictInput& in,
                    const Verdict& v, const Solution<T>& sol, double seconds);
/// An indefinite B: nothing is judged, but one that may as well be definite makes the result no
/// success (BSIGN).
void record_indefinite(Ctx& c);

}  // namespace hs::driver
