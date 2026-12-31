// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// The HEP / GHEP path (B Hermitian positive definite): shift-invert thick-restart Lanczos in the
// B inner product, Rayleigh-Ritz on the original pencil, residual rescue and the inertia
// certificate with deflated reruns (docs/DESIGN.md §3.6).
//
// Two drivers share the building blocks:
//   * nearest k (one shift at sigma, LargestMagnitude; certificate window pushed into gaps);
//   * windows - interval [lower, upper], smallest k (-inf, U], largest k [L, +inf) - solved by
//     spectrum slicing. Every slice end is an exact Sylvester count on the ONE analysis, so each
//     slice knows how many eigenvalues it holds; a run converges exactly that many, is certified on
//     its own (deflated reruns on a deficit), and the slices are merged with a rank-revealing
//     de-duplication at the cuts. Slice shifts: the centre (LargestMagnitude) for interior slices;
//     one-sided at a slice end (SmallestAlgebraic: the eigenvalues below the shift, or
//     LargestAlgebraic: above) when nothing lies beyond the other end (spectrum end) or the other
//     end borders the excluded zero band. One-sided runs at a count point reuse its factorization;
//     a count point on an eigenvalue (a user bound, say) is no shift: such a slice takes the
//     centre, an open one a shift mid-way in the certified gap beside that point.
//     Smallest / largest locate the window end U (L) by inertia search: counts are exact for B HPD.
//     The zero band (zero_filter_tol) is cut out of every window between two counted points.
//   * Clusters that counts cannot split (a multiple eigenvalue straddling the wanted count): the
//     search stops after a few bisections and returns a point mid-way in the certified gap beside
//     the cluster, on the side that keeps it in the window (largest k: below it). A smallest /
//     largest window whose k-th eigenvalue lies in a large cluster of numerically equal
//     eigenvalues (a null space) asks only for the copies still needed, verified by two counts.
//     Numerically equal means: closer than the factorization resolves (cluster_split.hpp), whatever
//     the scale of the spectrum. A cluster that is not is cut between its eigenvalues.
//   * Every computed block passes a rank-revealing Rayleigh-Ritz, so counts of found pairs are
//     counts of distinct B-orthonormal vectors. A slice missing pairs reruns deflated while the
//     reruns find new ones, with its own shift on a multiple eigenvalue among the found pairs
//     (single-vector Krylov sees further copies only where the multiplet dominates).
// A nearest target whose selection or certificate window reaches the zero band is handed to the
// windows as [sigma - r, sigma + r] minus the band (a single shift there converges null-space
// copies); with sigma in the band there is no plain run at all, and close to it a rough run for one
// eigenvalue decides whether it is worth making. r is searched by inertia counts
// (radius_search.hpp) from the Ritz values of the plain run or of short runs at the band's edges.
// Counts that no source can make (CountFailure, P8; DESIGN §3.6-8): the nearest certificate returns
// its converged pairs uncertified; a window target ends with the error while it counts its window
// ends and cuts (nothing is solved yet), and from its first slice on loses only the slice whose
// count failed (an anchor's gap point, a partial cluster's verification): the other slices' pairs
// are returned with the certificate "not completed".
#include <algorithm>
#include <cmath>
#include <deque>
#include <limits>
#include <memory>
#include <new>
#include <numeric>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>

#include "driver/certificate.hpp"
#include "driver/claim_export.hpp"
#include "driver/cluster_split.hpp"
#include "driver/count_check.hpp"
#include "driver/evidence.hpp"
#include "driver/helpers.hpp"
#include "driver/internal.hpp"
#include "driver/projection.hpp"
#include "driver/radius_search.hpp"
#include "driver/settle.hpp"
#include "eigen/block_lanczos.hpp"
#include "eigen/separable_curl.hpp"
#include "hsolve/eigen.hpp"
#include "hsolve/error.hpp"
#include "hsolve/operator.hpp"
#include "hsolve/util.hpp"
#include "linalg/dense_ops.hpp"

namespace hs::driver {

double end_resolution(double scale, double s, double width) {
  if (!std::isfinite(s)) return 0.0;
  const double rel = std::max(scale, std::abs(s));
  return std::min(1e-9 * rel, std::max(kEndFraction * width, kEndFloor * rel));
}

std::vector<index_t> assign_to_windows(const std::vector<double>& lambda, const std::vector<char>& excluded,
                                       const std::vector<WindowTally>& windows, double scale,
                                       const EndIsClear& end_is_clear, std::vector<index_t>& found) {
  const auto m = static_cast<index_t>(lambda.size());
  if (excluded.size() != lambda.size()) HS_THROW(Internal, "assign_to_windows: excluded has the wrong size");
  if (!end_is_clear) HS_THROW(Internal, "assign_to_windows: no end check");
  std::vector<index_t> owner(static_cast<std::size_t>(m), -1);
  found.assign(windows.size(), 0);
  for (index_t j = 0; j < m; ++j) {
    const double l = lambda[j];
    if (excluded[j]) continue;
    for (std::size_t w = 0; w < windows.size(); ++w) {
      const WindowTally& win = windows[w];
      if (!(l >= win.lo && l <= win.hi)) continue;
      if (!win.partial || found[w] < win.required) {
        owner[j] = static_cast<index_t>(w);
        ++found[w];
      }
      break;
    }
  }
  // Ends: count and computed eigenvalue disagree only about eigenvalues numerically on an end. A
  // pair from outside proves a window only where a count beyond that end confirms that no
  // eigenvalue lies there (end_is_clear, asked once per end and only when needed).
  struct OnEnd {
    double dist;  // to the end
    index_t j;
    bool upper;
  };
  for (std::size_t w = 0; w < windows.size(); ++w) {
    const WindowTally& win = windows[w];
    if (win.partial || found[w] == win.required) continue;
    const double width = win.hi - win.lo;
    const double d_lo = end_resolution(scale, win.lo, width),
                 d_hi = end_resolution(scale, win.hi, width);
    const bool short_of_count = found[w] < win.required;
    std::vector<OnEnd> on_end;
    for (index_t j = 0; j < m; ++j) {
      const double l = lambda[j];
      if (short_of_count) {
        if (owner[j] >= 0 || excluded[j]) continue;
        if (l < win.lo && l >= win.lo - d_lo) {
          on_end.push_back({win.lo - l, j, false});
        } else if (l > win.hi && l <= win.hi + d_hi) {
          on_end.push_back({l - win.hi, j, true});
        }
      } else if (owner[j] == static_cast<index_t>(w)) {
        if (l < win.lo + d_lo) {
          on_end.push_back({l - win.lo, j, false});
        } else if (l > win.hi - d_hi) {
          on_end.push_back({win.hi - l, j, true});
        }
      }
    }
    std::stable_sort(on_end.begin(), on_end.end(), [](const OnEnd& p, const OnEnd& q) { return p.dist < q.dist; });
    int clear[2] = {-1, -1};  // lower, upper end: not asked yet / not clear / clear
    for (const OnEnd& e : on_end) {
      if (found[w] == win.required) break;
      if (short_of_count) {
        int& ok = clear[e.upper ? 1 : 0];
        if (ok < 0) ok = end_is_clear(w, e.upper) ? 1 : 0;
        if (ok == 0) continue;
        owner[e.j] = static_cast<index_t>(w);
        ++found[w];
      } else {
        owner[e.j] = -1;
        --found[w];
      }
    }
  }
  std::vector<index_t> in;
  for (index_t j = 0; j < m; ++j)
    if (owner[j] >= 0) in.push_back(j);
  return in;
}

namespace {

/// Pairs with a backward error above this are dropped (ghost / unconverged Ritz pairs); between tol
/// and this they are returned, not accepted, where nothing better is found, and prove nothing.
constexpr double kTrustworthy = 1e-6;
/// Rayleigh-Ritz drops directions whose B-Gram eigenvalue is below this fraction of the largest:
/// columns that are (numerically) the same vector - an eigenvector computed twice, or columns that
/// residual correction drove onto the same eigenvector - so that a count of computed pairs is a
/// count of distinct B-orthonormal vectors (DESIGN §3.6-8).
constexpr double kDependentGram = 1e-8;
/// Numerically equal eigenvalues lie within kEqualResolutions of what the factorization resolves
/// (cluster_split.hpp), and never farther apart than this times max(scale, |lambda|).
constexpr double kEqualWidth = 1e-8;
/// Rounding may put an eigenvalue on the wrong side of a count that is closer to it than about this
/// fraction of the scale.
constexpr double kCountRounding = 1e-14;
/// A nearest target is solved again in the window that its plain run ended with if that holds at
/// most 2 k + this many eigenvalues.
constexpr index_t kWindowExtra = 64;
/// Copies of an eigenvalue for the choice of a rerun's shift: at most this fraction of the slice's
/// width apart.
constexpr double kCopyFraction = 1e-4;
/// Narrower than this, distances given by the width replace some of those given by the scale.
bool is_narrow(double width, double scale) {
  return width < kEqualWidth / kCopyFraction * scale;
}
/// What one rescue_pairs call did: columns corrected, correction steps kept and steps rejected.
struct RescueCount {
  index_t pairs = 0;
  index_t steps = 0;
  index_t rejected = 0;
};

/// Backward error to which a pair with this eigenvalue is corrected: SolverConfig::tol, or less
/// where the pair has to be told apart from eigenvalues closer than that (run_slice).
using PairTolerance = std::function<double(double lambda)>;

// Residual correction x <- x - P K^{-1}(A x - rho B x), rho = Rayleigh quotient, for the columns whose
// backward error exceeds tol (DESIGN §3.6-7). With an exact K this is inverse iteration; for any
// approximate K its fixed points are exact eigenpairs of (A, B). P projects B-orthogonally (two
// passes) out of the span of the block's columns: near a multiple eigenvalue the solve amplifies
// the rounding components along the copies already found, and an unprojected step can turn a column
// into one of them (the Rayleigh-Ritz after the rescue then drops it as dependent; one step took a
// backward error of 1.2e-10 to 1.2e-3, results/p34_measurements.md). The block stays B-orthonormal:
// a step changes column j by a vector B-orthogonal to every column. Each step is tried on a copy
// and kept only when the column's backward error decreases and stays finite; at most three steps
// per column, the first rejected step ends the column.
template <class T>
RescueCount rescue_pairs(SparseFactorization<T>& fac, const CsrMatrix<T>& a, const CsrMatrix<T>* b,
                         Block<T>& blk, const std::vector<index_t>& cols, double n2a, double n2b,
                         const PairTolerance& tol) {
  const index_t n = blk.x.rows();
  RescueCount count;
  // Stored-B mode needs a bw argument, but with two forced passes the projections read only BX and
  // the correction (dense_ops.hpp): bw is scratch, and B times the correction is never formed.
  std::vector<T> correction(static_cast<std::size_t>(n)), scratch(b ? static_cast<std::size_t>(n) : 0);
  linalg::OrthoOptions projection;
  projection.reorth = linalg::Reorth::Always;
  DenseMatrix<T> xc(n, 1), axc, bxc;
  for (index_t j : cols) {
    for (int it = 0; it < 3; ++it) {
      const T* x = blk.x.col(j);
      const T* ax = blk.ax.col(j);
      const T* bx = blk.bx.col(j);
      const double rho = std::real(linalg::dot(n, x, ax)) / std::real(linalg::dot(n, x, bx));
      const double before = driver::pair_metrics(ax, bx, x, n, rho, n2a, n2b).backward_error;
      T* r = correction.data();
      for (index_t i = 0; i < n; ++i) r[i] = ax[i] - T(rho) * bx[i];
      fac.solve(r, 1, n);
      linalg::orthogonalize_cgs2<T>(n, blk.size(), blk.x.data(), blk.x.ld(), b ? blk.bx.data() : nullptr,
                                    b ? blk.bx.ld() : 0, r, b ? scratch.data() : nullptr, nullptr, nullptr,
                                    projection);
      for (index_t i = 0; i < n; ++i) xc(i, 0) = x[i] - r[i];
      driver::apply_block(&a, xc, axc);
      driver::apply_block(b, xc, bxc);
      const double bn2 = std::real(linalg::dot(n, xc.data(), bxc.data()));
      bool keep = bn2 > 0 && std::isfinite(bn2);
      double after = 0.0;
      double lambda = 0.0;
      if (keep) {
        const double bn = std::sqrt(bn2);
        for (index_t i = 0; i < n; ++i) {
          xc(i, 0) /= bn;
          axc(i, 0) /= bn;
          bxc(i, 0) /= bn;
        }
        lambda = std::real(linalg::dot(n, xc.data(), axc.data())) / std::real(linalg::dot(n, xc.data(), bxc.data()));
        after = driver::pair_metrics(axc.data(), bxc.data(), xc.data(), n, lambda, n2a, n2b).backward_error;
        keep = std::isfinite(lambda) && std::isfinite(after) && after < before;
      }
      if (!keep) {
        ++count.rejected;
        break;
      }
      ++count.steps;
      std::copy_n(xc.data(), n, blk.x.col(j));
      std::copy_n(axc.data(), n, blk.ax.col(j));
      std::copy_n(bxc.data(), n, blk.bx.col(j));
      blk.lambda[j] = lambda;
      if (after <= tol(lambda)) break;
    }
    ++count.pairs;
  }
  return count;
}

template <class T>
struct DefiniteRun {
  Block<T> all;                    ///< every Ritz pair returned (after Rayleigh-Ritz), lambda ascending
  std::vector<double> ritz_hints;  ///< all Ritz values of the final Krylov bases mapped to lambda
  index_t runs = 0;                ///< Lanczos runs so far
  index_t restarts = 0;
  index_t applies = 0;
  bool converged = false;
  index_t max_restarts = 0;  ///< > 0: at most this many per run (else SolverConfig::max_restarts)
};

/// Between the seeds of a run and its rerun; no multiple of the randomized certificate's step.
constexpr std::uint64_t kRerunSeedStep = 1000003;

const char* which_name(Which w) {
  switch (w) {
    case Which::LargestMagnitude: return "largest_magnitude";
    case Which::LargestAlgebraic: return "largest_algebraic";
    case Which::SmallestAlgebraic: return "smallest_algebraic";
  }
  return "unknown";
}

// One shift-invert Lanczos run at the shift the factorization currently holds, optionally deflated,
// with Krylov blocks of p vectors (KrylovSchurOptions::block_size; p = 1: single vector).
// theta = 1/(lambda - sigma): LargestMagnitude = nearest sigma, SmallestAlgebraic = the eigenvalues
// just below sigma, LargestAlgebraic = just above. lead > 0: the run may end once the lead best
// ranked of the nev pairs have converged (KrylovSchurOptions::lead_nev). start: first block.
template <class T>
void lanczos_run(Ctx& c, SparseFactorization<T>& fac, const ShiftedPencil<T>& pencil, double sigma,
                 Which which, index_t nev, index_t p, const DenseMatrix<T>* deflation,
                 DefiniteRun<T>& out, index_t lead = 0, bool test_original_residual = false,
                 const DenseMatrix<T>* start = nullptr) {
  const CsrMatrix<T>& a = pencil.a();
  const CsrMatrix<T>* b = pencil.b();
  DriverShiftInvert<T> op(c.cfg, fac, pencil, sigma);  // inexact factors: refined and checked
  std::unique_ptr<CsrOperator<T>> b_op;
  if (b) b_op = std::make_unique<CsrOperator<T>>(*b);
  KrylovSchurOptions<T> ko;
  ko.nev = nev;
  ko.ncv = c.cfg.ncv;
  ko.max_restarts =
      out.max_restarts > 0 ? std::min(out.max_restarts, c.cfg.max_restarts) : c.cfg.max_restarts;
  ko.tol = c.cfg.tol * c.cfg.inner_tol_factor;
  // A fresh start for every rerun: the deflated copies of a multiple eigenvalue are the projections
  // of the first run's random vectors, so the same vectors have no part in the missing copies.
  ko.seed = c.cfg.seed + kRerunSeedStep * static_cast<std::uint64_t>(out.runs++);
  ko.deflation = deflation;
  ko.block_size = std::max<index_t>(p, 1);
  ko.lead_nev = lead < nev ? lead : 0;
  ko.initial = start;
  HermitianEigResult<T> res;
  // Shift-invert residuals can be much stricter than the requested backward error of
  // (A, B). Test the actual Ritz vectors before spending further solves on that gap.
  // Only the first, exact-factor block run uses this shortcut. Its existing memory plan
  // reserves 4*nev columns beside the basis; this probe needs 3*nev (X, AX, BX).
  eigen_detail::OriginalResidualTest<T> original;
  index_t original_probes = 0;
  bool original_accepted = false;
  original.probe_tol = std::sqrt(ko.tol);
  original.accept = [&](const DenseMatrix<T>& x, const std::vector<double>& theta) {
    ++original_probes;
    DenseMatrix<T> ax, bx;
    driver::apply_block(&a, x, ax);
    driver::apply_block(b, x, bx);
    bool accepted = true;
#pragma omp parallel for reduction(&& : accepted) schedule(static)
    for (index_t j = 0; j < x.cols(); ++j) {
      const double lambda = theta[j] != 0.0 ? sigma + 1.0 / theta[j] : kInf;
      const auto pm = pair_metrics(ax.col(j), bx.col(j), x.col(j), x.rows(), lambda,
                                   c.rep.norm2_a, c.rep.norm2_b);
      accepted = accepted && std::isfinite(lambda) && pm.backward_error <= 0.5 * c.cfg.tol;
    }
    original_accepted = accepted;
    if (!accepted) original.probe_tol *= 0.1;
    return accepted;
  };
  {
    PhaseScope phase(c.clock, Phase::Iterate);
    if (test_original_residual && ko.block_size > 1 && !deflation && !inexact_factor(fac.options())) {
      eigen_detail::LanczosTimings unused;
      res = eigen_detail::block_lanczos_krylov_schur_timed<T>(
          op, b_op.get(), which, ko, unused, eigen_detail::BlockTuning{}, nullptr, &original);
    } else {
      res = lanczos_krylov_schur<T>(op, b_op.get(), which, ko);
    }
  }
  out.restarts += res.restarts;
  out.applies += res.op_applies;
  out.converged = res.converged;
  event(c, "lanczos", {{"sigma", sigma}, {"which", std::string(which_name(which))},
                       {"nev", static_cast<std::int64_t>(nev)},
                       {"lead", static_cast<std::int64_t>(ko.lead_nev)},
                       {"block_size", static_cast<std::int64_t>(ko.block_size)},
                       {"nconv", static_cast<std::int64_t>(res.nconv)},
                       {"restarts", static_cast<std::int64_t>(res.restarts)},
                       {"op_applies", static_cast<std::int64_t>(res.op_applies)},
                       {"deflated", static_cast<std::int64_t>(deflation ? deflation->cols() : 0)},
                       {"original_residual_probes", static_cast<std::int64_t>(original_probes)},
                       {"original_residual_accepted", original_accepted},
                       {"max_estimate", res.history.empty() ? 0.0 : res.history.back().max_estimate}});
  if (!res.converged) {
    // Where the restarts stalled: the first restarts, then every 4^j-th, and the last one.
    const std::size_t len = res.history.size();
    for (std::size_t i = 0; i < len; i = (i < 4 || i + 1 == len) ? i + 1 : std::min(4 * i, len - 1)) {
      const RestartRecord& h = res.history[i];
      event(c, "lanczos_history", {{"restart", static_cast<std::int64_t>(h.restart)},
                                   {"nconv", static_cast<std::int64_t>(h.nconv)}, {"max_estimate", h.max_estimate},
                                   {"op_applies", static_cast<std::int64_t>(h.op_applies)}});
    }
  }
  for (double th : res.ritz_all)
    if (th != 0.0) out.ritz_hints.push_back(sigma + 1.0 / th);
  // Append the new vectors (all nev, converged first) to the candidate block.
  Block<T> blk;
  blk.x = std::move(res.vectors);
  for (double th : res.theta) blk.lambda.push_back(th != 0.0 ? sigma + 1.0 / th : kInf);
  recompute_products(a, b, blk);
  if (out.all.size() == 0) {
    out.all = std::move(blk);
  } else {
    out.all.lambda.insert(out.all.lambda.end(), blk.lambda.begin(), blk.lambda.end());
    append_columns(out.all.x, blk.x);
    append_columns(out.all.ax, blk.ax);
    append_columns(out.all.bx, blk.bx);
  }
  const index_t m0 = out.all.size();
  const index_t r = driver::rayleigh_ritz_definite(out.all.x, out.all.ax, out.all.bx, out.all.lambda, kDependentGram);
  if (r < m0) event(c, "dependent_dropped", {{"columns", static_cast<std::int64_t>(m0 - r)}});
}

/// The converged columns of blk: finite lambda and backward error <= 10 tol (the deflation criterion
/// of the reruns; certificate.cpp's randomized check deflates by the same rule).
template <class T>
std::vector<index_t> converged_columns(const Block<T>& blk, double n2a, double n2b, double tol) {
  const index_t n = blk.x.rows();
  std::vector<index_t> conv;
  for (index_t j = 0; j < blk.size(); ++j) {
    const auto pm = driver::pair_metrics(blk.ax.col(j), blk.bx.col(j), blk.x.col(j), n, blk.lambda[j], n2a, n2b);
    if (std::isfinite(blk.lambda[j]) && pm.backward_error <= 10.0 * tol) conv.push_back(j);
  }
  return conv;
}

/// Keeps the converged pairs of run.all (converged_columns): the deflation block of a rerun.
/// Unconverged Ritz vectors are not invariant and would cut away part of a missing eigenvector;
/// after Rayleigh-Ritz the kept ones are B-orthonormal, as deflation requires.
template <class T>
void keep_converged(DefiniteRun<T>& run, double n2a, double n2b, double tol) {
  run.all = take_columns(run.all, converged_columns(run.all, n2a, n2b, tol));
}

// Residual metrics of every column (DESIGN §4.5). Columns in parallel; each column's sums run in
// one thread in index order, so the result does not depend on the thread count.
template <class T>
std::vector<PairMetrics> block_metrics(const Block<T>& blk, double n2a, double n2b) {
  const index_t n = blk.x.rows(), m = blk.size();
  std::vector<PairMetrics> out(static_cast<std::size_t>(m));
#pragma omp parallel for schedule(static)
  for (index_t j = 0; j < m; ++j)
    out[static_cast<std::size_t>(j)] =
        driver::pair_metrics(blk.ax.col(j), blk.bx.col(j), blk.x.col(j), n, blk.lambda[j], n2a, n2b);
  return out;
}

/// Metrics of sel; pairs above tol get residual correction with the factorization that
/// prepare() makes the object hold (that of the run's shift; called only when a pair needs it),
/// then a rank-revealing Rayleigh-Ritz over sel (lambda ascending afterwards; columns that the
/// correction drove onto the same eigenvector are merged) and fresh metrics. Up to three such
/// passes, each over the pairs still above tol, while the largest backward error of sel decreases:
/// a correction that keeps reducing the error can need more than one pass's three steps, and the
/// Rayleigh-Ritz between passes mixes the corrected columns with the rest of the block.
template <class T, class Prepare>
void verify_and_rescue(Ctx& c, SparseFactorization<T>& fac, const ShiftedPencil<T>& pencil,
                       Block<T>& sel, std::vector<PairMetrics>& metrics, double n2a, double n2b,
                       const PairTolerance& tol, Prepare&& prepare) {
  metrics = block_metrics(sel, n2a, n2b);
  std::vector<index_t> failing;
  for (index_t j = 0; j < sel.size(); ++j)
    if (metrics[j].backward_error > tol(sel.lambda[j])) failing.push_back(j);
  if (failing.empty()) return;
  prepare();
  if (!fac.inertia().valid) return;
  for (int pass = 0; pass < 3 && !failing.empty(); ++pass) {
    double before = 0.0;
    for (const auto& pm : metrics) before = std::max(before, pm.backward_error);
    const RescueCount r = rescue_pairs(fac, pencil.a(), pencil.b(), sel, failing, n2a, n2b, tol);
    const index_t m0 = sel.size();
    const index_t kept = driver::rayleigh_ritz_definite(sel.x, sel.ax, sel.bx, sel.lambda, kDependentGram);
    metrics = block_metrics(sel, n2a, n2b);
    failing.clear();
    double after = 0.0;
    for (index_t j = 0; j < sel.size(); ++j) {
      after = std::max(after, metrics[j].backward_error);
      if (metrics[j].backward_error > tol(sel.lambda[j])) failing.push_back(j);
    }
    event(c, "rescue",
          {{"pass", static_cast<std::int64_t>(pass)}, {"pairs", static_cast<std::int64_t>(r.pairs)},
           {"steps", static_cast<std::int64_t>(r.steps)}, {"rejected", static_cast<std::int64_t>(r.rejected)},
           {"dependent_dropped", static_cast<std::int64_t>(m0 - kept)}, {"max_before", before},
           {"max_after", after}});
    if (!(after < before)) break;
  }
}

// Indices of the pairs selected for the nearest target, in output order (nearest first).
std::vector<index_t> select_nearest(const std::vector<double>& lambda, double sigma, index_t k, double zero_tol,
                                    index_t& zero_dropped) {
  std::vector<index_t> idx;
  zero_dropped = 0;
  for (index_t i = 0; i < static_cast<index_t>(lambda.size()); ++i) {
    if (!std::isfinite(lambda[i])) continue;
    if (zero_tol >= 0.0 && std::abs(lambda[i]) <= zero_tol) {
      ++zero_dropped;
      continue;
    }
    idx.push_back(i);
  }
  std::stable_sort(idx.begin(), idx.end(),
                   [&](index_t p, index_t q) { return std::abs(lambda[p] - sigma) < std::abs(lambda[q] - sigma); });
  if (static_cast<index_t>(idx.size()) > k) idx.resize(static_cast<std::size_t>(k));
  return idx;
}

// Closest hint strictly beyond `edge` in direction dir (+1 above, -1 below); NaN if none.
double nearest_beyond(const std::vector<double>& hints, double edge, double dir, double eps) {
  double best = std::numeric_limits<double>::quiet_NaN();
  for (double h : hints) {
    if (!std::isfinite(h) || dir * (h - edge) <= eps) continue;
    if (std::isnan(best) || dir * (h - best) < 0) best = h;
  }
  return best;
}

// =============================================================================== nearest k

/// Short run at an edge of the zero band (WindowSolver::edge_run).
template <class T>
struct EdgeRun {
  double s = 0.0, dir = 0.0;  ///< the edge; -1: eigenvalues below it, +1: above
  std::vector<double> ritz;   ///< Ritz values of those eigenvalues
  DenseMatrix<T> start;       ///< start block for the slice that ends at the edge
};

/// What a plain nearest run that met the zero band, or whose pairs the verdict refuses, leaves to
/// the windowed solve.
struct BandHandOver {
  bool taken = false;        ///< the windows solve the target; the plain run's pairs are discarded
  bool in_doubt = false;     ///< its pairs are for the verdict
  std::vector<double> ritz;  ///< the Ritz values of its final bases
  std::vector<double> computed;  ///< the eigenvalues of its pairs, the band's included
  /// in_doubt: its last window, if counts put enough eigenvalues into it and not many more. The
  /// ends lie in the wide gaps beside its pairs, away from the band.
  double lower = -kInf, upper = kInf;
  bool has_window() const { return std::isfinite(lower) && std::isfinite(upper); }
};

/// A nearest target with sigma within this many half-widths of the zero band looks for a null space
/// first: a run for the one eigenvalue nearest sigma, to this relative residual, in one cycle or
/// two. Rounding spreads the copies of a null space next to the shift, so k of them converge slowly
/// (k = 10, sigma 2.4 half-widths away on bloch-cell-complex: 3416 applications, all of them
/// discarded).
constexpr double kNearBand = 100.0;
constexpr double kNearBandTol = 1e-3;

// Short shift-invert run whose Ritz values and vectors are only a help: at the shift the
// factorization holds, nev pairs to the relative residual tol in at most max_restarts restarts.
template <class T>
HermitianEigResult<T> rough_run(Ctx& c, SparseFactorization<T>& fac, const ShiftedPencil<T>& pencil,
                                double sigma, Which which, index_t nev, index_t p, double tol,
                                index_t max_restarts) {
  PhaseScope phase(c.clock, Phase::Iterate);
  DriverShiftInvert<T> op(c.cfg, fac, pencil, sigma);
  std::unique_ptr<CsrOperator<T>> b_op;
  if (pencil.b()) b_op = std::make_unique<CsrOperator<T>>(*pencil.b());
  KrylovSchurOptions<T> ko;
  ko.nev = nev;
  ko.ncv = c.cfg.ncv;
  ko.tol = tol;
  ko.max_restarts = std::min(max_restarts, c.cfg.max_restarts);
  ko.seed = c.cfg.seed;
  ko.block_size = p;
  return lanczos_krylov_schur<T>(op, b_op.get(), which, ko);
}

constexpr const char* kNotPlaced =
    "certificate: the residuals of pairs next to an end of the window reach eigenvalues beyond it; "
    "the number of pairs does not prove that none is missing";

/// The end of a window lies on an eigenvalue as closely as its count can be checked (check_count).
inline std::string unsure_count(double s) {
  return "certificate: the count at the window end " + fmt(s) +
         " proves nothing: the rounding errors of the factorization can move an eigenvalue across "
         "it";
}
inline std::string not_orthonormal(double loss) {
  return "the eigenvectors are B-orthonormal only to " + fmt(loss) +
         " (allowed: " + fmt(kOrthonormalLimit) +
         "): B is too ill-conditioned, or vectors are missing";
}

template <class T>
std::vector<double> b_diagonal(const ShiftedPencil<T>& pencil) {
  std::vector<double> diag(static_cast<std::size_t>(pencil.order()), 1.0);
  if (const CsrMatrix<T>* b = pencil.b()) {
#pragma omp parallel for schedule(static)
    for (index_t i = 0; i < pencil.order(); ++i)
      for (index_t q = b->rowptr[i]; q < b->rowptr[i + 1]; ++q)
        if (b->colind[q] == i) diag[static_cast<std::size_t>(i)] = std::real(b->values[q]);
  }
  return diag;
}

// blk = K(shift)^-1 B x with the factorization held (that of `shift`), then Rayleigh-Ritz. False:
// columns became dependent.
template <class T>
bool inverse_step(Ctx& c, SparseFactorization<T>& fac, const ShiftedPencil<T>& pencil, double shift,
                  const DenseMatrix<T>& x, Block<T>& blk) {
  const index_t n = pencil.order(), m = x.cols();
  blk.x.resize(n, m);
  DriverShiftInvert<T> op(c.cfg, fac, pencil, shift);
  op.apply(x.data(), x.ld(), blk.x.data(), blk.x.ld(), m);
  // To the same length: the Rayleigh-Ritz step drops columns that are short against the others.
  for (index_t j = 0; j < m; ++j) {
    const double f = 1.0 / std::sqrt(std::real(linalg::dot(n, blk.x.col(j), blk.x.col(j))));
    if (std::isfinite(f))
      for (index_t i = 0; i < n; ++i) blk.x(i, j) *= T(f);
  }
  blk.lambda.assign(static_cast<std::size_t>(m), 0.0);
  recompute_products(pencil.a(), pencil.b(), blk);
  return driver::rayleigh_ritz_definite(blk.x, blk.ax, blk.bx, blk.lambda, kDependentGram) == m;
}

/// A value whose error may be larger than this part of its size gets an inverse step (polished).
constexpr double kPolishError = 1e-7;

// The errors of the values of blk in units of kPolishError times their sizes (at least `around`),
// as the verdict will bound them where all their neighbours are known: quadratic in the residuals
// (value_groups, Temple and Kato). reach: how far from its value the eigenvalue of a pair can lie;
// gram: how far the vectors are from orthonormal; defect: how far the values are from those that
// belong to the vectors (PairBounds; empty: not known), with huge entries in A up to 1e-6 of them
// by rounding. An eigenvalue that is not found may be nearer than the neighbours: the counts tell.
inline double worst_error(const std::vector<double>& lambda, const std::vector<double>& reach,
                          const std::vector<double>& defect, double gram, double around) {
  std::vector<index_t> order(lambda.size());
  std::iota(order.begin(), order.end(), index_t{0});
  std::stable_sort(order.begin(), order.end(), [&](index_t p, index_t q) {
    return lambda[static_cast<std::size_t>(p)] < lambda[static_cast<std::size_t>(q)];
  });
  std::vector<double> l, r, d;
  for (const index_t j : order) {
    l.push_back(lambda[static_cast<std::size_t>(j)]);
    r.push_back(reach[static_cast<std::size_t>(j)]);
    d.push_back(defect.empty() ? 0.0 : defect[static_cast<std::size_t>(j)]);
    if (!std::isfinite(l.back()) || !std::isfinite(r.back()) || !std::isfinite(d.back()))
      return kInf;
  }
  if (!(gram < 0.5)) return kInf;
  const std::vector<ValueGroup> groups = value_groups(l, r, gram);
  double worst = 0.0;
  for (std::size_t g = 0; g < groups.size(); ++g) {
    const ValueGroup& q = groups[g];
    const double first = l[static_cast<std::size_t>(q.first)],
                 last = l[static_cast<std::size_t>(q.last - 1)];
    double moved = 0.0;
    for (index_t j = q.first; j < q.last; ++j)
      moved += d[static_cast<std::size_t>(j)] * d[static_cast<std::size_t>(j)];
    moved = 2.0 * (std::sqrt(moved) + gram * (last - first));
    const double gap = std::min(g > 0 ? first - groups[g - 1].upper : kInf,
                                g + 1 < groups.size() ? groups[g + 1].lower - last : kInf) -
                       moved;
    const double error = groups.size() > 1 && gap > 0.0
                             ? std::min(q.error, moved + q.error * q.error / gap)
                             : q.error;
    const double size = std::max({std::abs(first), std::abs(last), around, 1e-300});
    worst = std::max(worst, error / (kPolishError * size));
  }
  return worst;
}

// One inverse step for all pairs of blk with the factorization held at `shift`, where the bound of
// an error calls for it. The residual in the norm of diag(B)^-1 is only the cheap first look: it
// says too little where B is nearly singular (theta = 3e-8: an error of 4e-8 by it, 3e-5 in truth),
// and rounding is part of it. What counts are the bounds the verdict uses. The step is kept only
// if by them it brings every value within value_tol, closer than before, each within the bound of
// its own error; else the pairs stay as the run left them.
template <class T>
void polish(Ctx& c, SparseFactorization<T>& fac, const ShiftedPencil<T>& pencil, double shift,
            const std::vector<double>& b_diag, double around, Block<T>& blk, index_t& applies) {
  if (blk.size() == 0) return;
  std::vector<double> quick(static_cast<std::size_t>(blk.size()));
#pragma omp parallel for schedule(dynamic)
  for (index_t j = 0; j < blk.size(); ++j)
    quick[static_cast<std::size_t>(j)] =
        residual_reach(pencil.order(), blk.x.col(j), blk.ax.col(j), blk.bx.col(j),
                       blk.lambda[static_cast<std::size_t>(j)], b_diag);
  if (!(worst_error(blk.lambda, quick, {}, 0.0, around) > 1.0)) return;
  const Proofs& proven = proofs(c, pencil.a(), pencil.b());
  if (!proven.weight.proven) return;
  // In double precision the products round by units of the entries of A, 1e-6 of a value of 2.4e-11
  // beside entries of 1: the values are the quotients in double-double.
  const auto bounds = [&](Block<T>& of) {
    PairBounds p = bound_pairs(pencil.a(), pencil.b(), proven.usable, of.lambda, {&of.x},
                               c.rep.norm2_a, c.rep.norm2_b, /*at_quotients=*/true);
    of.lambda = p.value;
    return p;
  };
  const auto worst = [&](const PairBounds& p) {
    return worst_error(p.value, p.residual, p.defect, p.gram, around);
  };
  const PairBounds old = bounds(blk);
  const double before = worst(old);
  double after = kInf;
  bool kept = false;
  if (before > 1.0) {
    Block<T> now;
    if (inverse_step(c, fac, pencil, shift, blk.x, now)) {
      after = worst(bounds(now));
      kept = after < before && after * kPolishError <= c.cfg.value_tol;
      // Rayleigh-Ritz returns the values in ascending order.
      std::vector<index_t> order(static_cast<std::size_t>(blk.size()));
      std::iota(order.begin(), order.end(), index_t{0});
      std::stable_sort(order.begin(), order.end(), [&](index_t p, index_t q) {
        return blk.lambda[static_cast<std::size_t>(p)] < blk.lambda[static_cast<std::size_t>(q)];
      });
      for (std::size_t j = 0; j < order.size(); ++j) {
        const auto was = static_cast<std::size_t>(order[j]);
        kept = kept && std::abs(now.lambda[j] - blk.lambda[was]) <=
                           old.residual[was] + 1e-14 * std::abs(blk.lambda[was]);
      }
    }
    applies += blk.size();
    if (kept) blk = std::move(now);
  }
  event(c, "polish", {{"sigma", shift},
                      {"pairs", static_cast<std::int64_t>(blk.size())},
                      {"before", before},
                      {"after", after},
                      {"kept", kept}});
}

// The indices of the pairs by residual, the smallest first (NaN last).
inline std::vector<index_t> by_accuracy(const std::vector<PairMetrics>& metrics) {
  std::vector<index_t> order(metrics.size());
  std::iota(order.begin(), order.end(), index_t{0});
  const auto of = [&](index_t j) {
    const double r = metrics[static_cast<std::size_t>(j)].abs_residual;
    return std::isfinite(r) ? r : kInf;
  };
  std::stable_sort(order.begin(), order.end(), [&](index_t p, index_t q) { return of(p) < of(q); });
  return order;
}

// order without the columns that orthonormalize_b dropped.
inline std::vector<index_t> kept_of(std::vector<index_t> order,
                                    const std::vector<index_t>& dropped) {
  order.erase(std::remove_if(order.begin(), order.end(),
                             [&](index_t j) {
                               return std::find(dropped.begin(), dropped.end(), j) != dropped.end();
                             }),
              order.end());
  return order;
}

template <class T>
double rayleigh_quotient(index_t n, const T* x, const T* ax, const T* bx) {
  return std::real(linalg::dot(n, x, ax)) / std::real(linalg::dot(n, x, bx));
}

// Two factorizations instead of three for a point of a sweep. The last point's vectors predict the
// window of the k nearest eigenvalues; it is counted before the run instead of after it, and the
// factorization at its lower end a both counts and carries the run, for the eigenvalues just above a.
// The prediction may be wrong: the certificate below checks the window as if it had counted it last.
struct SweepWindow {
  double a = 0.0, b = 0.0;
  index_t nu_a = 0, nu_b = 0;
  bool used = false;
  index_t inside() const { return nu_b - nu_a; }
};
/// Only for so few pairs: seen from the window's end the farther ones converge slowly. Whole sweeps,
/// n = 1e4 to 1.1e5, 16 cores: k = 10 up to 15 % faster, k = 16 from 5 % slower to 8 % faster.
constexpr index_t kSweepWindowPairs = 12;

template <class T>
SweepWindow sweep_window(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac,
                         double scale, double zero_tol) {
  SweepWindow w;
  const SolverConfig& cfg = c.cfg;
  const double sigma = cfg.target.sigma;
  const index_t k = cfg.target.k;
  const Neighbour<T>* last = neighbour<T>(c);
  if (!last || last->vectors.cols() == 0 || k > kSweepWindowPairs || c.helpers || c.claim ||
      cfg.certificate != CertificateMode::Exact || cfg.inertia_check == Toggle::Off ||
      cfg.inertia_counter == Toggle::On || inexact_factor(fac.options()))
    return w;
  // The Ritz values of the old vectors for the new pencil: their error is of second order in the step.
  std::vector<double> at = last->beyond;
  {
    PhaseScope phase(c.clock, Phase::Iterate);
    Block<T> guess;
    guess.x = last->vectors;
    guess.lambda.assign(static_cast<std::size_t>(guess.x.cols()), 0.0);
    recompute_products(pencil.a(), pencil.b(), guess);
    rayleigh_ritz_definite(guess.x, guess.ax, guess.bx, guess.lambda, kDependentGram);
    at.insert(at.end(), guess.lambda.begin(), guess.lambda.end());
  }
  if (static_cast<index_t>(at.size()) < k) return w;
  std::sort(at.begin(), at.end(), [&](double x, double y) { return std::abs(x - sigma) < std::abs(y - sigma); });
  const double r = std::abs(at[static_cast<std::size_t>(k - 1)] - sigma);
  const double spacing = 2.0 * r / static_cast<double>(k);
  if (!(spacing > 1e-8 * std::max(scale, std::abs(sigma)))) return w;
  const auto [low, high] = std::minmax_element(at.begin(), at.end());
  // An end beyond the k nearest: in the widest of the first gaps there, at most one mean spacing out.
  const auto end = [&](double dir) {
    std::vector<double> d{r};
    for (double x : at)
      if (dir * (x - sigma) > r * (1.0 + 1e-9)) d.push_back(dir * (x - sigma));
    std::sort(d.begin(), d.end());
    double widest = 0.0, place = r + 0.3 * spacing;
    for (std::size_t i = 0; i + 1 < d.size() && i < 3 && !(widest > 0.5 * spacing); ++i)
      if (const double gap = d[i + 1] - d[i]; gap > 1.5 * widest) {
        widest = gap;
        place = 0.5 * (d[i] + d[i + 1]);
      }
    return sigma + dir * std::min(place, r + spacing);
  };
  w.a = end(-1.0);
  w.b = end(+1.0);
  // Never across zero from eigenvalues of one sign, nor into the zero band: a curl-curl pencil has a
  // third of its eigenvalues there.
  if ((w.a <= 0.0 && *low > 0.0) || (w.b >= 0.0 && *high < 0.0)) return w;
  if (zero_tol >= 0 && w.a <= zero_tol && w.b >= -zero_tol) return w;
  const double step = 1e-4 * (w.b - w.a);
  std::string why;
  try {
    CountSource<T> counts(fac, pencil, false, MainFactors::Release);
    bool off_a = false, off_b = false;
    w.nu_b = count_below(c, counts, w.b, +1.0, step, &off_b);
    PhaseScope phase(c.clock, Phase::Factor);
    w.a = factorize_near(c, fac, w.a, scale, off_a, /*on_eigenvalue=*/true, -step);
    if (off_a || off_b || !fac.inertia().valid || count_needs_check(c, pencil, w.a, off_a, w.b - w.a) ||
        count_needs_check(c, pencil, w.b, off_b, w.b - w.a))
      why = "a count is not certain";
    else
      w.nu_a = fac.inertia().neg;
  } catch (const Error& e) {
    if (!count_failure(e)) throw;
    why = e.what();
  }
  // Too few, or far more than k: a bad prediction. The point is then solved from its shift.
  if (why.empty() && w.inside() < k) why = "too few eigenvalues";
  if (why.empty() && w.inside() > 2 * k + 10) why = "too many eigenvalues";
  w.used = why.empty();
  event(c, "sweep_window",
        {{"lower", w.a}, {"upper", w.b}, {"count", static_cast<std::int64_t>(w.inside())}, {"used", w.used}, {"why", why}});
  return w;
}

// Nearest k with one shift at sigma. With a zero band (zero_filter_tol) that reaches the selection
// or the certificate window, the band's cluster competes for the run's pairs (a null space of
// dimension d supplies copy after copy) and inertia counts in the window include it: then the
// target is handed over to the windows (over.taken) and the result is discarded.
template <class T>
Solution<T> solve_nearest(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac,
                          double n2a, double n2b, double scale, BandHandOver& over) {
  const SolverConfig& cfg = c.cfg;
  SolveReport& rep = c.rep;
  const index_t n = pencil.order();
  const Target& t = cfg.target;
  const index_t k = t.k;
  if (k > n) HS_THROW(InvalidInput, "target.k = " << k << " exceeds the matrix order " << n);

  SweepWindow window;
  bool detection_off = false;
  index_t nu_shift = -1;  // the eigenvalues below sigma by its factorization; -1: not known
  CertificateTimings timings;
  double sigma = t.sigma;
  const index_t nev = std::min<index_t>(n, k);
  index_t p = 1;
  DefiniteRun<T> run;
  const double zero_tol = cfg.zero_filter_tol >= 0 ? cfg.zero_filter_tol * scale : -1.0;
  auto hand_over = [&]() {
    over = BandHandOver{true, false, run.ritz_hints, run.all.lambda, -kInf, kInf};
    rep.restarts = run.restarts;
    rep.op_applies = run.applies;
    return Solution<T>{};
  };
  bool structured = false;
  // The optional structure-recognition path (SolverConfig::structure_candidates, off by default):
  // with it off the solve below is exactly the general one.
  if (cfg.structure_candidates != Toggle::Off && cfg.method == Method::Auto &&
      cfg.certificate == CertificateMode::Exact && cfg.inertia_check != Toggle::Off &&
      !inexact_factor(fac.options())) {
    std::string why;
    PhaseScope phase(c.clock, Phase::Iterate);
    // AX/BX, RR replacements, selection, and the small projected eigensystems beside X.
    const double reserve = sizeof(T) * (6.0 * n * static_cast<double>(k) + 64.0 * k * static_cast<double>(k));
    const double allowance = 0.95 * std::max(0.0, budget_left(c)) - reserve;
    try {
      structured = eigen_detail::separable_curl_candidates(
          pencil.a(), pencil.b(), t.sigma, k, allowance, run.all.x, run.all.lambda, run.ritz_hints, why);
      if (structured) {
        recompute_products(pencil.a(), pencil.b(), run.all);
        bool finite_products = true;
#pragma omp parallel for reduction(&& : finite_products) schedule(static)
        for (index_t j = 0; j < k; ++j)
          for (index_t i = 0; i < n; ++i)
            finite_products = finite_products && std::isfinite(std::real(run.all.ax(i, j))) &&
                              std::isfinite(std::imag(run.all.ax(i, j))) &&
                              std::isfinite(std::real(run.all.bx(i, j))) &&
                              std::isfinite(std::imag(run.all.bx(i, j)));
        if (!finite_products) {
          structured = false;
          why += "; nonfinite original-pencil products";
        }
      }
      if (structured) {
        const index_t rank = driver::rayleigh_ritz_definite(
            run.all.x, run.all.ax, run.all.bx, run.all.lambda, kDependentGram);
        structured = rank == k;
        for (const auto& metric : block_metrics(run.all, n2a, n2b))
          structured = structured && std::isfinite(metric.backward_error) &&
                       metric.backward_error <= 0.5 * cfg.tol;
        if (!structured) why += "; original residual or rank rejected";
      }
    } catch (const std::bad_alloc&) {
      structured = false;
      why = "candidate workspace allocation failed";
    } catch (const Error& error) {
      if (error.code() != Error::Code::NotConverged && error.code() != Error::Code::OutOfMemoryBudget) throw;
      structured = false;
      why = std::string("candidate verification failed: ") + error.what();
    }
    if (c.log) c.log->event("structured_candidate", {{"accepted", structured}, {"reason", why},
        {"columns", static_cast<std::int64_t>(run.all.size())}}, structured ? 1 : 2);
    if (!structured) run = DefiniteRun<T>{};
    else {
      run.converged = true;
      rep.candidate_source = is_complex_v<T> ? "separable_bloch_curl" : "separable_cartesian_curl";
    }
  }
  if (!structured) {
    // Factorization at the shift (near-singular handling in factorize_near). Its time and the solve
    // calls of the Krylov run are measured for the auto choice of the completeness check.
    const FactorStats before_factor = fac.stats();
    window = sweep_window(c, pencil, fac, scale, zero_tol);
    sigma = window.used ? window.a : factorize_near(c, fac, t.sigma, scale, detection_off);
    rep.sigma_used = sigma;
    if (!detection_off && !inexact_factor(fac.options()) && fac.inertia().valid) nu_shift = fac.inertia().neg;
    const FactorStats& fs = fac.stats();
    if (fs.factorizations > before_factor.factorizations)
      timings.factorize_s = (fs.factorize_s - before_factor.factorize_s) /
                            static_cast<double>(fs.factorizations - before_factor.factorizations);
    event(c, "factorization", {{"sigma", sigma}, {"factor_s", fs.factorize_s}, {"entries", static_cast<std::int64_t>(fs.factor_entries)},
                               {"mb", fs.factor_mb_used}, {"mb_allocated", fs.factor_mb_allocated},
                               {"delayed_pivots", static_cast<std::int64_t>(fs.delayed_pivots)}});

    // Converge exactly the k wanted pairs (most wanted by |theta| = nearest to sigma). Asking for
    // extra pairs only costs iterations: completeness is the certificate's job, not a safety margin.
    // Block width: the blocktune rule on the run's shape, with the entries of the factorization the
    // run's solves use (block_size_for; reserved up to its widest width before the analysis).
    const index_t wanted = window.used ? window.inside() : nev;
    eigen_detail::ShiftInvertShape shape;
    shape.n = n;
    shape.nev = wanted;
    shape.factor_entries = static_cast<double>(fs.factor_entries);
    shape.nnz_b = pencil.b() ? static_cast<double>(pencil.b()->nnz()) : 0.0;
    shape.complex_scalars = is_complex_v<T>;
    shape.hermitian_factors = fs.complex_form == ComplexForm::Hermitian;
    // Candidate block X, AX, BX (3 nev) and the returned vectors (nev) next to the basis. The memory
    // plan reserved the P4 width: an auto width beyond it is halved back to it without a warning.
    const index_t p_rule = block_size_for(c.cfg, shape);
    p = fit_block_size<T>(c, n, wanted, 0, 4 * wanted, p_rule,
                                        c.cfg.block_size > 0 ? p_rule : std::min(p_rule, reserved_block_size(c.cfg)));
    rep.block_size = p;
    index_t probe_restarts = 0, probe_applies = 0;
    if (!window.used && zero_tol >= 0 && std::abs(t.sigma) <= kNearBand * zero_tol) {
      const HermitianEigResult<T> probe =
          rough_run(c, fac, pencil, sigma, Which::LargestMagnitude, 1, p, kNearBandTol, 1);
      // Op has an eigenvalue within estimate[0] of theta[0]: is it in the band wherever it lies?
      const double th = probe.theta.front(), err = probe.estimate.front();
      auto in_band = [&](double x) { return x != 0.0 && std::abs(sigma + 1.0 / x) <= zero_tol; };
      const bool null_space = std::abs(th) > err && in_band(th - err) && in_band(th + err);
      event(c, "null_space_probe",
            {{"sigma", sigma},
             {"nearest", sigma + 1.0 / th},
             {"in_band", null_space},
             {"op_applies", static_cast<std::int64_t>(probe.op_applies)}});
      probe_restarts = probe.restarts;
      probe_applies = probe.op_applies;
      if (null_space) {  // the nearest pair of all: the selection below would drop it and hand over
        run.restarts = probe_restarts;
        run.applies = probe_applies;
        return hand_over();
      }
    }
    const FactorStats before_run = fac.stats();
    DenseMatrix<T> start;  // from the last point of a sweep
    if (Neighbour<T>* last = neighbour<T>(c)) {
      const index_t m = last->vectors.cols();
      if (m > 0) start = start_block(last->vectors, m, std::min(p, m), cfg.seed, kSweepStartNoise);
      rep.sweep.start_vectors = m;
      *last = {};
    }
    lanczos_run(c, fac, pencil, sigma, window.used ? Which::LargestAlgebraic : Which::LargestMagnitude, wanted, p,
                static_cast<const DenseMatrix<T>*>(nullptr), run, 0, true, start.cols() > 0 ? &start : nullptr);
    if (window.used) {
      rep.sweep.predicted_window = true;
      const auto found = std::count_if(run.all.lambda.begin(), run.all.lambda.end(),
                                       [&](double l) { return l > window.a && l < window.b; });
      if (!run.converged || found != window.inside())
        HS_THROW(NotConverged, "the predicted window [" << window.a << ", " << window.b << "] holds " << window.inside()
                                   << " eigenvalues, " << found << " found");  // hs::Sweep solves the point in full
    }
    run.restarts += probe_restarts;
    run.applies += probe_applies;
    if (fac.stats().solves > before_run.solves) {
      const auto calls = static_cast<double>(fac.stats().solves - before_run.solves);
      timings.solve_call_s = (fac.stats().solve_s - before_run.solve_s) / calls;
      timings.rhs_per_call = static_cast<double>(fac.stats().rhs_solved - before_run.rhs_solved) / calls;
    }
    if (!run.converged) warn(c, "Krylov-Schur did not converge all requested pairs within max_restarts");

  } else {
    rep.sigma_used = sigma;
    rep.block_size = 0;
  }

  Block<T> sel;
  std::vector<PairMetrics> metrics;
  bool working_shift_initialized = !structured;
  auto prepare_working_factors = [&]() {
    if (!working_shift_initialized) {
      // Structured candidates skipped the initial factorization. The original target may
      // itself be an eigenvalue, so a later rescue/rerun must establish a usable shift first.
      sigma = factorize_near(c, fac, t.sigma, scale, detection_off);
      rep.sigma_used = sigma;
      working_shift_initialized = true;
    } else {
      refactorize_at(c, fac, sigma, detection_off);
    }
  };
  auto restore_order = [&]() {  // the target's: Rayleigh-Ritz sorts ascending
    index_t zd = 0;
    const auto order = select_nearest(sel.lambda, t.sigma, sel.size(), -1.0, zd);
    std::vector<PairMetrics> m2;
    std::vector<double> l2;
    for (index_t j : order) {
      m2.push_back(metrics[j]);
      l2.push_back(sel.lambda[j]);
    }
    if (static_cast<index_t>(order.size()) == sel.size()) {  // a permutation: reorder in place
      permute_columns(sel.x, order);
      permute_columns(sel.ax, order);
      permute_columns(sel.bx, order);
      sel.lambda = std::move(l2);
    } else {
      sel = take_columns(sel, order);
    }
    metrics = std::move(m2);
  };
  auto select_and_verify = [&]() {
    index_t zero_dropped = 0;
    sel = take_columns(run.all, select_nearest(run.all.lambda, t.sigma, k, zero_tol, zero_dropped));
    rep.zero_modes_filtered = zero_dropped;
    // rescue solves with K(sigma)
    verify_and_rescue(
        c, fac, pencil, sel, metrics, n2a, n2b, [&](double) { return c.cfg.tol; },
        prepare_working_factors);
    restore_order();
  };
  const std::vector<double> b_diag = b_diagonal(pencil);
  // While the factors at sigma are held: an inverse step where the values need it, before the k
  // nearest are chosen by them.
  const auto polish_all = [&](double shift) {
    if (c.held.shift == shift && fac.inertia().valid && !inexact_factor(fac.options()))
      polish(c, fac, pencil, shift, b_diag, std::abs(t.sigma), run.all, run.applies);
  };
  if (!structured) polish_all(sigma);
  select_and_verify();
  if (zero_tol >= 0) {
    double r = 0.0;
    for (double l : sel.lambda) r = std::max(r, std::abs(l - t.sigma));
    if (rep.zero_modes_filtered > 0 || sel.size() < k || std::abs(t.sigma) - r <= zero_tol) return hand_over();
  }

  // Completeness check (DESIGN §3.6-8; method by SolverConfig::certificate, certificate.hpp),
  // with up to two deflated reruns when pairs are missing. The exact certificate's two counts per
  // round come from an InertiaCounter when that pays (counter_pays). The main factors at sigma are
  // released before the counter counts (MainFactors::Release): after the rescue above they are
  // needed only for a rerun, which refactorizes once - as main-object counts would - and the
  // counts never hold both in memory. The randomized check runs on the factors held at sigma.
  const bool want_cert = cfg.inertia_check != Toggle::Off && cfg.certificate != CertificateMode::Off;
  if (want_cert && cfg.certificate_fault_drop > 0) {
    // Fault injection (tests and measurements): the check must find these pairs missing.
    const std::vector<double> removed =
        drop_found_pairs(run.all, run.ritz_hints, sel.lambda, t.sigma, cfg.certificate_fault_drop);
    std::string list;
    for (double l : removed) list += (list.empty() ? "" : ", ") + fmt(l);
    warn(c, "certificate_fault_drop: " + std::to_string(removed.size()) +
                " found pair(s) removed before the completeness check (" + list + ")");
    select_and_verify();
  }
  InertiaCertificate& cert = rep.certificate;
  bool agreed = false;  // the counts and the pairs, or the certifier's check
  const bool count_in_place = cfg.inertia_counter == Toggle::Auto && fac.has_inertia_only_count();
  const bool on_counter =
      want_cert && !count_in_place &&
      counter_pays(cfg, fac.estimate(), mumps_input_size(pencil, fac.stats().complex_form),
                   fac.options().threads, 2);
  // An export keeps the factors of the counts at the final window's ends.
  CountSource<T> counts(fac, pencil, on_counter,
                        c.claim ? MainFactors::KeepWithinCap : MainFactors::Release);
  ClaimWindow claimed;
  CheckedCount at_a, at_b;  // the counts at the window's ends, if made without detection
  NearestCertifier<T> fast(c, pencil, fac, sigma, detection_off, scale, n2a, n2b, timings);
  // A count or rerun factorization that fails (MUMPS out of memory or another MUMPS error) never
  // ends the solve: counts move to the other source (CountSource), and when no count can be made,
  // or the deflated rerun cannot refactorize at sigma, the pairs found so far are returned with
  // the certificate not completed (success = false; DESIGN §3.6-8).
  bool not_completed = false;
  auto found_in = [&](double lo, double hi) {
    index_t found = 0;
    for (double l : run.all.lambda)
      if (std::isfinite(l) && l >= lo && l <= hi && !(zero_tol >= 0 && std::abs(l) <= zero_tol)) ++found;
    return found;
  };
  // A rerun for `missing` pairs, deflated by run.all, with the factors held at `shift`. It asks for
  // two more (below).
  auto deflated_run = [&](double shift, index_t missing) {
    DenseMatrix<T> defl = run.all.x;
    const index_t d = defl.cols(), nev_rerun = std::min<index_t>(n - d, missing + 2);
    const index_t p_rerun = fit_block_size<T>(c, n, nev_rerun, d, 3 * d + 4 * nev_rerun,
                                              rerun_block_size(cfg, p, missing));
    lanczos_run(c, fac, pencil, shift, Which::LargestMagnitude, nev_rerun, p_rerun, &defl, run,
                missing);
    polish_all(shift);
    select_and_verify();
  };
  // At a shift on a multiple eigenvalue, factorized without null-pivot detection (factorize_near),
  // the rounding errors of K^-1 are as large as what it does to the other eigenvectors: a rerun
  // there may return deflated pairs once more, and the count then finds more pairs than
  // eigenvalues. Such a rerun is discarded and done once again at the shift moved by
  // factorize_near's perturbation. Not moved from the start: inside a dense cluster that changes
  // which eigenvalues are nearest (syn-zero-cluster-real-1e5 with one pair removed: the rerun at
  // sigma finds it in 10 of 10 solves, a moved one in none), and copies were not seen there.
  struct {
    Block<T> basis;  ///< the deflated pairs (x and lambda); empty: no rerun to repeat
    index_t missing = 0;
    std::size_t hints = 0;
  } at_eigenvalue;
  auto repeat_rerun_moved = [&]() {
    if (at_eigenvalue.basis.size() == 0) return false;
    const double moved = sigma + 1e-8 * std::max(scale, std::abs(sigma));
    try {
      if (!try_refactorize_at(c, fac, moved, false)) return false;
    } catch (const Error& e) {
      if (!count_failure(e)) throw;
      return false;
    } catch (const std::bad_alloc&) {
      return false;
    }
    warn(c, "certificate: the deflated rerun returned pairs already found (shift " + fmt(sigma) +
                " on a multiple eigenvalue); repeated at shift " + fmt(moved));
    run.all = std::move(at_eigenvalue.basis);
    at_eigenvalue.basis = Block<T>{};
    run.ritz_hints.resize(at_eigenvalue.hints);
    recompute_products(pencil.a(), pencil.b(), run.all);
    deflated_run(moved, at_eigenvalue.missing);
    return true;
  };
  // As in the windowed solve (pairs_inside), the number of pairs in the window proves that none is
  // missing only if each belongs to an eigenvalue inside. The run converges in 1 / (lambda - sigma)
  // and hardly sees components along the eigenvectors of huge eigenvalues; a residual of tol *
  // scale lets them pass, and the Rayleigh-Ritz step on (A, B) then mixes its pairs. 1.1.0, scale
  // 1.7e11, sigma = 53.469, k = 5: 54.856, which is no eigenvalue, and 53.647 missing, with 6 pairs
  // in a window of 6 eigenvalues.
  // {below, above}: how far beyond the ends of [lo, hi] eigenvalues of the pairs there can lie.
  auto reach_beyond = [&](const Block<T>& blk, double lo, double hi) {
    double below = 0.0, above = 0.0;
#pragma omp parallel for reduction(max : below, above) schedule(dynamic)
    for (index_t j = 0; j < blk.size(); ++j) {
      const double l = blk.lambda[static_cast<std::size_t>(j)];
      if (!(l >= lo && l <= hi)) continue;
      double r = residual_reach(n, blk.x.col(j), blk.ax.col(j), blk.bx.col(j), l, b_diag);
      if (!std::isfinite(r)) r = kInf;
      below = std::max(below, r - (l - lo));
      above = std::max(above, r - (hi - l));
    }
    return std::make_pair(below, above);
  };
  bool placed = true;  // false: the counts agree, but pairs may belong to eigenvalues beyond an end
  // The window ends lie mid-way to the nearest Ritz hint beyond the found pairs: wide gaps, which
  // the fast checks need. A hint far out can put many unwanted eigenvalues into the window, though
  // (one count asked for 1041 more pairs where k = 11, results/p34_measurements.md). After such a
  // count the round is redone once on a window whose margin is at most the no-hint default.
  bool tighten_window = false;
  // The window of the last exact counts. A rerun changes the pairs, not the number of eigenvalues
  // there: it is not counted again if it still reaches as far as the pairs do and as many pairs as
  // it has eigenvalues are now found in it. (An export needs the factors of the last round's ends.)
  struct {
    bool valid = false;
    double a = 0.0, b = 0.0;
    index_t nu_a = 0, nu_b = 0;
    bool open_below = false, open_above = false;
  } counted;
  std::string counted_by;
  if (window.used) {
    at_a = {true, window.nu_a, 0.0};
    at_b = {true, window.nu_b, 0.0};
    counted = {true, window.a, window.b, window.nu_a, window.nu_b, false, false};
    counted_by = count_sources(0, false);
  }
  for (int round = 0; want_cert && round < 3; ++round) {
    placed = true;
    agreed = false;
    if (sel.size() == 0) break;
    const double tiny = 1e-12 * std::max(scale, std::abs(t.sigma));
    std::vector<double> hints = run.ritz_hints;
    hints.insert(hints.end(), run.all.lambda.begin(), run.all.lambda.end());
    auto push_out = [&](double edge, double dir) {
      const double nb = nearest_beyond(hints, edge, dir, tiny);
      const double gap_default = std::max(1e-3 * std::abs(edge - t.sigma), 1e-8 * std::max(scale, 1e-300));
      if (!tighten_window) return std::isnan(nb) ? edge + dir * gap_default : 0.5 * (edge + nb);
      // Tightened: the no-hint margin, or the midpoint to a nearer hint.
      const double margin = std::isnan(nb) ? gap_default : std::min(gap_default, 0.5 * std::abs(nb - edge));
      return edge + dir * margin;
    };
    double r = 0.0;
    for (double l : sel.lambda) r = std::max(r, std::abs(l - t.sigma));
    double a_end = push_out(t.sigma - r, -1.0);
    double b_end = push_out(t.sigma + r, +1.0);
    if (zero_tol >= 0 && a_end <= zero_tol && b_end >= -zero_tol) return hand_over();  // window meets the band
    const auto [reach_a, reach_b] = reach_beyond(run.all, a_end, b_end);
    index_t missing = 0;         // pairs the rerun has to find
    index_t window_missing = 0;  // eigenvalues the check finds missing in the window
    std::string rerun_warning;   // issued once the round is not redone on a tightened window
    index_t zd = 0;
    // Fewer than k selected pairs (fault injection, pairs left unconverged, a rescue merging
    // columns): every check covers only the found pairs' window / disc, which may end before the
    // k-th nearest eigenvalue - a passed check then still reruns for the pairs short. Selected
    // pairs above tol after the rescue are short as well: a count that matches does not make them
    // accurate. The checks count them as found, but the rerun's deflation basis leaves them out
    // (below): the rerun recomputes them besides the missing ones.
    const index_t accepted_pairs = static_cast<index_t>(std::count_if(metrics.begin(), metrics.end(),
        [&](const PairMetrics& pm) { return std::isfinite(pm.backward_error) && pm.backward_error <= cfg.tol; }));
    const index_t short_by = std::min<index_t>(k, n) - accepted_pairs;
    const index_t unaccepted = sel.size() - accepted_pairs;
    auto rerun_short = [&]() {
      if (sel.size() < std::min<index_t>(k, n))
        rerun_warning = "certificate: only " + std::to_string(sel.size()) + " of " + std::to_string(k) +
                        " pairs selected; deflated rerun for the nearest ones beyond";
      else
        rerun_warning = "certificate: only " + std::to_string(accepted_pairs) + " of " + std::to_string(k) +
                        " pairs meet the original residual tolerance; deflated rerun for the unaccepted pairs";
      return short_by;
    };
    const RoundPairs<T> pairs{run.all, &sel, select_nearest(run.all.lambda, t.sigma, k, zero_tol, zd)};
    const CheckOutcome quick = reach_a > 0.0 || reach_b > 0.0
                                   ? CheckOutcome{}  // the exact counts decide
                                   : fast.check({t.sigma, r, a_end, b_end}, pairs, round);
    if (quick.verdict == CheckOutcome::Verdict::Passed) {
      agreed = true;
      if (short_by == 0 || round == 2) break;
      missing = rerun_short();
    } else if (quick.verdict == CheckOutcome::Verdict::Missing && round < 2) {
      // Still missing after the last rerun: the exact counts give the final verdict (below).
      window_missing = quick.missing;
      missing = std::max(window_missing + unaccepted, short_by);
      rerun_warning = "certificate: the " + cert.method + " check finds " + std::to_string(quick.missing) +
                      " eigenvalue(s) missing near sigma; deflated rerun";
    } else {
      // Exact counts: on the certifier's InertiaCounter when its single counts built one (no
      // second analysis; a window it counted to check single counts is not counted again).
      index_t nu_a = 0, nu_b = 0;
      bool off_a = false, off_b = false;
      bool on_certifier = false, a_checked = false;
      const index_t helper_counts = c.rep.parallel.helper_counts;
      // A window made for these pairs ends between the last selected pair and the next one found,
      // and its counts tell which is nearer. In an older window that holds both, their values must:
      // farther apart than their residuals reach. Copies (closer than `tiny`) are equally near.
      const auto ranks_certain = [&](double lo, double hi) {
        const auto far = [&](const Block<T>& blk, index_t j, double dir) {
          const double l = blk.lambda[static_cast<std::size_t>(j)];
          return std::abs(l - t.sigma) +
                 dir * residual_reach(n, blk.x.col(j), blk.ax.col(j), blk.bx.col(j), l, b_diag);
        };
        double last = 0.0;
        for (index_t j = 0; j < sel.size(); ++j) last = std::max(last, far(sel, j, 1.0));
        for (index_t j = 0; j < run.all.size(); ++j) {
          const double l = run.all.lambda[static_cast<std::size_t>(j)];
          if (l >= lo && l <= hi && std::abs(l - t.sigma) > r + tiny &&
              !(far(run.all, j, -1.0) > last))
            return false;
        }
        return true;
      };
      const auto complete = [&] {
        if (!(counted.valid && counted.a <= t.sigma - r && counted.b >= t.sigma + r)) return false;
        const auto inside = [&](double l) { return l >= counted.a && l <= counted.b; };
        index_t accurate = 0;
        for (index_t j : converged_columns(run.all, n2a, n2b, cfg.tol))
          accurate += inside(run.all.lambda[static_cast<std::size_t>(j)]) ? 1 : 0;
        if (accurate != counted.nu_b - counted.nu_a || found_in(counted.a, counted.b) != accurate)
          return false;
        const auto [below, above] = reach_beyond(run.all, counted.a, counted.b);
        return !(below > 0.0 || above > 0.0) && ranks_certain(counted.a, counted.b);
      };
      const bool recount = !complete();
      // No count at an end with nothing beyond it: nu(b) pairs that belong to as many different
      // eigenvalues below b are all there are (the verdict looks at that). nu_shift, the number of
      // eigenvalues below sigma, only tells when to expect it: all of them are found. Likewise
      // above. One end is always counted; both are if a pair can reach beyond an end.
      const bool try_open = recount && nu_shift >= 0 && c.helpers == nullptr;
      bool open_below = try_open && !(reach_a > 0.0) && found_in(a_end, sigma) == nu_shift &&
                              found_in(-kInf, sigma) == nu_shift;
      bool open_above = try_open && !open_below && !(reach_b > 0.0) &&
                              found_in(sigma, b_end) == n - nu_shift && found_in(sigma, kInf) == n - nu_shift;
      try {
        if (!recount) {
          a_end = counted.a;
          b_end = counted.b;
          nu_a = counted.nu_a;
          nu_b = counted.nu_b;
          open_below = counted.open_below;
          open_above = counted.open_above;
        } else {
          on_certifier = !open_below && !open_above && fast.exact_counts(a_end, b_end, nu_a, nu_b);
        }
        if (recount && !on_certifier) {
          // The certifier's InertiaCounter (same pivot order) did not fit: neither would another.
          if (fast.counter_memory_failure())
            counts.avoid_counter(c, "the certifier's InertiaCounter on the same pivot order failed (" +
                                        fast.counter_failure() + ")");
          const double step = 1e-9 * std::max(scale, std::abs(t.sigma));
          // Multi-process solves: nu(a) and nu(b) on two helper processes at once (DESIGN §3.9);
          // otherwise both here, one after the other.
          if (open_below || open_above ||
              !concurrent_counts(c, counts, a_end, b_end, step, nu_a, nu_b, timings.factorize_s,
                                 &off_a, &off_b)) {
            // K(sigma) was flagged for two or more eigenvalues close to sigma (detection_off): so
            // will be a K(s) with an eigenvalue as close as the second of those. Not where K(sigma)
            // was factorized in single precision or with BLR, whose threshold is far coarser than
            // that of these counts, nor for one eigenvalue near a sigma that may not move.
            double flagged = 0.0;
            if (detection_off && !inexact_factor(fac.options()) && cfg.max_shift_retries > 0) {
              std::vector<double> d{kInf, kInf};
              for (double l : run.all.lambda) d.push_back(std::abs(l - sigma));
              std::nth_element(d.begin(), d.begin() + 1, d.end());
              if (std::isfinite(d[1])) flagged = d[1];
            }
            const auto unflagged = [&](double s) {
              double d = kInf;
              for (double l : run.all.lambda) d = std::min(d, std::abs(l - s));
              return flagged == 0.0 || !(d <= flagged);
            };
            bool near_a = false, near_b = false;
            if (!open_below) {
              nu_a = count_below(c, counts, a_end, -1.0, step, &off_a, /*s_is_gap=*/true, &near_a, unflagged(a_end));
              if (off_a) {  // checked while its factors are held
                at_a = check_count(c, pencil, fac, a_end, nu_a);
                a_checked = true;
              }
            }
            if (c.claim) {
              c.claim->restart();
              if (!open_below) c.claim->keep(c, fac, a_end);
            }
            if (open_above) nu_b = n;
            else nu_b = count_below(c, counts, b_end, +1.0, step, &off_b, /*s_is_gap=*/true, &near_b, unflagged(b_end));
            claimed = {{open_below ? -kInf : a_end, nu_a, near_a}, {open_above ? kInf : b_end, nu_b, near_b}};
          }
        }
        const auto checked = [&](double s, bool off, index_t nu) {
          return count_needs_check(c, pencil, s, off, b_end - a_end)
                     ? check_count(c, pencil, fac, s, nu)
                     : CheckedCount{true, nu, 0.0};
        };
        if (recount) {  // b first: its factors may still be held
          at_b = open_above ? CheckedCount{true, n, 0.0} : checked(b_end, off_b, nu_b);
          if (!a_checked) at_a = open_below ? CheckedCount{true, 0, 0.0} : checked(a_end, off_a, nu_a);
        }
        claimed.lower.nu = nu_a = at_a.nu;
        claimed.upper.nu = nu_b = at_b.nu;
        counted = {c.claim == nullptr && c.helpers == nullptr && at_a.certain && at_b.certain, a_end, b_end, nu_a, nu_b, open_below, open_above};
      } catch (const CountFailure& e) {
        const index_t found = found_in(a_end, b_end);
        fast.record_not_completed(a_end, b_end, found, e.what());
        not_completed = true;
        event(c, "certificate_counts_failed", {{"round", static_cast<std::int64_t>(round)}, {"lower", a_end},
                                               {"upper", b_end}, {"found", static_cast<std::int64_t>(found)},
                                               {"code", std::string(to_string(e.code()))},
                                               {"reason", std::string(e.what())}});
        warn(c, "certificate not completed: no inertia count possible (" + std::string(e.what()) + "); the " +
                    std::to_string(sel.size()) + " converged pair(s) are returned uncertified");
        break;
      }
      cert.performed = true;
      cert.lower = a_end;
      cert.upper = b_end;
      cert.count_inertia = nu_b - nu_a;
      const index_t found = found_in(a_end, b_end);
      cert.count_found = found;
      agreed = cert.count_inertia == cert.count_found;  // the window stays clear of the zero band
      if (c.claim && agreed && !open_above) c.claim->keep(c, fac, b_end);
      if (agreed) {
        auto [below, above] = reach_beyond(run.all, a_end, b_end);
        const auto [sel_below, sel_above] = reach_beyond(sel, a_end, b_end);
        below = std::max(below, sel_below);
        above = std::max(above, sel_above);
        // Beyond an end the pairs reach over: a count shows whether an eigenvalue lies there.
        // At an end that was not counted, the count is made now.
        const auto clear = [&](double end, double dir, double reach, index_t nu) {
          const bool counted = !(dir < 0 ? open_below : open_above);
          if (!(reach > 0.0) || (counted && nu == (dir < 0 ? 0 : n))) return true;
          if (!std::isfinite(reach)) return false;
          const double at = counted ? end + dir * reach : end;
          double s = at;
          try {
            return count_below(c, counts, s, dir, std::min(reach, 1e-9 * scale), nullptr) == nu &&
                   (counted || s == at);
          } catch (const Error& e) {
            if (e.code() == Error::Code::Internal) throw;
            return false;
          }
        };
        // Not while a rerun for pairs that are short comes next.
        const bool decide = short_by == 0 || round == 2;
        placed = (!(below > 0.0) || (decide && clear(a_end, -1.0, below, nu_a))) &&
                 (!(above > 0.0) || (decide && clear(b_end, +1.0, above, nu_b)));
        if (below > 0.0 || above > 0.0)
          event(c, "pairs_inside",
                {{"lower", a_end},
                 {"upper", b_end},
                 {"reach_below", below},
                 {"reach_above", above},
                 {"inside", placed}});
        agreed = placed;
      }
      const index_t by_helpers = c.rep.parallel.helper_counts - helper_counts;
      if (recount) counted_by = count_sources(by_helpers, on_certifier || counts.uses_counter());
      fast.record_exact(counted_by);
      c.search.not_counted = open_below ? -1 : open_above ? 1 : 0;
      if (open_below || open_above)
        cert.statement += open_below ? "; nu(a) not counted" : "; nu(b) not counted";
      if (by_helpers > 0)
        cert.statement += "; " + std::to_string(by_helpers) + " of the 2 counts made by helper processes (their "
                          "InertiaCounters on the leader's pivot order)";
      event(c, "certificate",
            {{"round", static_cast<std::int64_t>(round)},
             {"lower", a_end},
             {"upper", b_end},
             {"count_inertia", static_cast<std::int64_t>(cert.count_inertia)},
             {"count_found", static_cast<std::int64_t>(found)},
             {"passed", agreed},
             {"short_by", static_cast<std::int64_t>(short_by)},
             {"nu_shift", static_cast<std::int64_t>(nu_shift)},
             {"not_counted", std::string(open_below   ? "lower"
                                         : open_above ? "upper"
                                                      : "")},
             {"counted_before", !recount}});
      if (!placed && (short_by == 0 || round == 2)) break;  // solved again by windows
      if (!(at_a.certain && at_b.certain)) {
        agreed = false;
        break;
      }
      if (cert.count_inertia < cert.count_found && round < 2 && repeat_rerun_moved()) continue;
      if (cert.count_inertia < cert.count_found || round == 2) break;
      if (cert.count_inertia == cert.count_found) {
        if (short_by == 0) break;
        missing = rerun_short();
      } else {
        window_missing = cert.count_inertia - cert.count_found;
        missing = std::max(window_missing + unaccepted, short_by);
        rerun_warning = "certificate: " + std::to_string(window_missing) +
                        " eigenvalue(s) missing in the window; deflated rerun";
      }
    }
    // More eigenvalues missing in the window than another k: the window, not the solve, is the
    // likely cause. Redo the round on the tightened window (above; it stays tightened for the
    // rounds after); no vector changes and no rerun is spent.
    if (!tighten_window && window_missing > std::max<index_t>(k, 1)) {
      tighten_window = true;
      counted.valid = false;
      event(c, "certificate_window_tightened", {{"round", static_cast<std::int64_t>(round)},
                                                {"missing", static_cast<std::int64_t>(window_missing)},
                                                {"requested", static_cast<std::int64_t>(k)}});
      --round;
      continue;
    }
    // Still so many: selected pairs above tol, whose values can be anything, put the window there
    // (sigma on a multiple eigenvalue: 10734 missing for k = 6). The short pairs first; the next
    // round checks the window around them.
    if (short_by > 0 && window_missing > std::max<index_t>(4 * k, 64)) missing = rerun_short();
    if (!rerun_warning.empty()) warn(c, rerun_warning);
    // Deflation basis of the rerun: the converged pairs of run.all (converged_columns, as before)
    // with its selected columns replaced by sel - the rescue corrected sel, not run.all, and the
    // rerun must not deflate the uncorrected copies - of which only the pairs within tol: a selected
    // pair above tol is left for the rerun to recompute (counted in `missing`). Rayleigh-Ritz makes
    // the union B-orthonormal again; a column it leaves unconverged is dropped.
    index_t kept_selected = 0;
    {
      std::vector<char> selected(static_cast<std::size_t>(run.all.size()), 0);
      for (index_t q : pairs.selected_columns) selected[static_cast<std::size_t>(q)] = 1;
      std::vector<index_t> rest;
      for (index_t q : converged_columns(run.all, n2a, n2b, cfg.tol))
        if (!selected[static_cast<std::size_t>(q)]) rest.push_back(q);
      std::vector<index_t> within;
      for (index_t j = 0; j < sel.size(); ++j)
        if (std::isfinite(sel.lambda[j]) && std::isfinite(metrics[j].backward_error) &&
            metrics[j].backward_error <= cfg.tol)
          within.push_back(j);
      kept_selected = static_cast<index_t>(within.size());
      const Block<T> corrected = take_columns(sel, within);
      run.all = take_columns(run.all, rest);
      append_columns(run.all.x, corrected.x);
      append_columns(run.all.ax, corrected.ax);
      append_columns(run.all.bx, corrected.bx);
      run.all.lambda.insert(run.all.lambda.end(), corrected.lambda.begin(), corrected.lambda.end());
      driver::rayleigh_ritz_definite(run.all.x, run.all.ax, run.all.bx, run.all.lambda, kDependentGram);
    }
    keep_converged(run, n2a, n2b, cfg.tol);
    event(c, "rerun_deflation", {{"round", static_cast<std::int64_t>(round)},
                                 {"columns", static_cast<std::int64_t>(run.all.size())},
                                 {"selected", static_cast<std::int64_t>(sel.size())},
                                 {"selected_kept", static_cast<std::int64_t>(kept_selected)}});
    // The missing pairs are the nearest sigma beyond the deflated ones: the rerun asks for two
    // more, which shape its basis and are kept when they converge, but it ends once the missing
    // ones have (lead; the next round checks the window again). A pair beyond them may lie in a
    // cluster wider than the inner tolerance and never converge: yee-pec-box-1e5, k = 10, one
    // copy of the double eigenvalue 59.986 removed - the rerun's third pair is a vector of the
    // 35475-fold curl-curl null space (|theta| = 1/sigma, its Ritz values at lambda ~ 4e-9),
    // whose estimate stalled at 3e-10 |theta| against the inner tolerance 1e-11 at widths 4 and
    // 8 (deterministic run, 4 threads, max_restarts 60: 1236 / 1976 applications; with lead 40 /
    // 72); reruns of width 2 got under it after 154 and 218 applications (with lead: 20). In the
    // measurement slot (16 threads, 5 interleaved runs per width) the rerun now ends after one
    // restart at widths 4 and 8, whole solve 4.65 .. 4.81 s (the review: 1000 restarts, ~200 s).
    if (run.all.size() >= n) break;
    std::string why;
    try {
      if (fault(cfg, kFaultRefactorization))
        throw_injected_fault(cfg, kFaultRefactorization, "refactorization at sigma for the deflated rerun");
      prepare_working_factors();
    } catch (const Error& e) {
      if (!count_failure(e)) throw;
      why = std::string(to_string(e.code())) + ": " + e.what();
    } catch (const std::bad_alloc&) {
      why = "allocation failure (std::bad_alloc)";
    }
    if (!why.empty()) {
      event(c, "rerun_failed", {{"round", static_cast<std::int64_t>(round)}, {"reason", why}});
      warn(c, "certificate: the deflated rerun for " + std::to_string(missing) +
                  " missing pair(s) is not possible (the refactorization at sigma failed: " + why +
                  "); the pairs found so far are returned");
      cert.statement += "; the deflated rerun for the missing pair(s) failed (refactorization at sigma: " + why + ")";
      not_completed = true;
      break;
    }
    if (detection_off) {
      at_eigenvalue.basis.x = run.all.x;
      at_eigenvalue.basis.lambda = run.all.lambda;
      at_eigenvalue.missing = missing;
      at_eigenvalue.hints = run.ritz_hints.size();
    }
    deflated_run(sigma, missing);
  }
  // What the counts say is about numbers; the verdict looks at the pairs themselves, those found in
  // the window beyond k (further copies of a multiple eigenvalue cut by k) included: all of them to
  // the tolerance, none a combination of the others.
  const auto accepted = [&](index_t j) {
    const double e = metrics[static_cast<std::size_t>(j)].backward_error;
    return std::isfinite(e) && e <= cfg.tol;
  };
  bool changed = false;
  std::vector<char> in_window(static_cast<std::size_t>(run.all.size()), 0);
  if (cert.performed && agreed) {
    index_t zd = 0;
    std::vector<char> chosen(static_cast<std::size_t>(run.all.size()), 0);
    for (index_t j : select_nearest(run.all.lambda, t.sigma, k, zero_tol, zd))
      chosen[static_cast<std::size_t>(j)] = 1;
    std::vector<index_t> extra;
    for (index_t j = 0; j < run.all.size(); ++j) {
      const double l = run.all.lambda[static_cast<std::size_t>(j)];
      if (!chosen[static_cast<std::size_t>(j)] && std::isfinite(l) && l >= cert.lower &&
          l <= cert.upper) {
        extra.push_back(j);
        in_window[static_cast<std::size_t>(j)] = 1;
      }
    }
    if (!extra.empty()) {
      const Block<T> more = take_columns(run.all, extra);
      append_columns(sel.x, more.x);
      append_columns(sel.ax, more.ax);
      append_columns(sel.bx, more.bx);
      sel.lambda.insert(sel.lambda.end(), more.lambda.begin(), more.lambda.end());
      const auto m = block_metrics(more, n2a, n2b);
      metrics.insert(metrics.end(), m.begin(), m.end());
      for (index_t j = sel.size() - more.size(); j < sel.size(); ++j)
        changed = changed || !accepted(j);
      if (changed)
        verify_and_rescue(
            c, fac, pencil, sel, metrics, n2a, n2b, [&](double) { return cfg.tol; },
            prepare_working_factors);
    }
  }
  Orthonormality ortho =
      orthonormalize_b(pencil.b(), sel.x, by_accuracy(metrics), kOrthonormal, kDependentPart);
  if (ortho.changed) {
    changed = true;
    const index_t before = sel.size();
    std::vector<index_t> all(static_cast<std::size_t>(before));
    std::iota(all.begin(), all.end(), index_t{0});
    all = kept_of(std::move(all), ortho.dropped);
    if (!ortho.dropped.empty()) sel = take_columns(sel, all);
    all.resize(static_cast<std::size_t>(sel.size()));
    std::iota(all.begin(), all.end(), index_t{0});
    ritz_vectors_b(pencil.a(), sel.x, all);
    ortho.left = orthonormalize_b(pencil.b(), sel.x, all, kInf, kDependentPart).left;
    recompute_products(pencil.a(), pencil.b(), sel);
    for (index_t j = 0; j < sel.size(); ++j)
      sel.lambda[static_cast<std::size_t>(j)] =
          rayleigh_quotient(n, sel.x.col(j), sel.ax.col(j), sel.bx.col(j));
    metrics = block_metrics(sel, n2a, n2b);
    event(c, "orthonormalize",
          {{"pairs", static_cast<std::int64_t>(before)},
           {"loss", ortho.loss},
           {"left", ortho.left},
           {"dropped", static_cast<std::int64_t>(ortho.dropped.size())}});
  }
  if (changed) restore_order();
  if (!(ortho.left <= kOrthonormalLimit)) doubt(c, not_orthonormal(ortho.left));
  const bool certain = cert.count_inertia < 0 || (at_a.certain && at_b.certain);
  if (cert.performed && !agreed && !not_completed) {
    if (!placed)
      doubt(c, kNotPlaced);
    else if (!certain)
      doubt(c, unsure_count(at_a.certain ? cert.upper : cert.lower));
    else if (cert.count_inertia < 0)
      doubt(c, "certificate failed: the " + cert.method +
                   " check still finds eigenvalues missing near sigma");
    else if (cert.count_inertia < cert.count_found)
      doubt(c,
            "certificate: more computed eigenvalues than inertia allows (duplicates/ghosts) in [" +
                fmt(cert.lower) + ", " + fmt(cert.upper) + "]");
    else
      doubt(c, "certificate failed: inertia " + std::to_string(cert.count_inertia) + " vs found " +
                   std::to_string(cert.count_found));
  }
  if (!want_cert) cert.note = "disabled by configuration";
  c.search.gave_up = not_completed;
  c.search.complete = cert.performed && agreed;
  if (c.search.complete) {
    // The window of the subspace bound (DESIGN §3.6-8c): counted, or the radius that the randomized
    // check cleared (every eigenvalue in it is among the found pairs).
    c.search.windows = {{CertifiedWindow{
        cert.lower, cert.upper, cert.count_inertia >= 0 ? cert.count_inertia : cert.count_found}}};
    if (c.claim)
      c.search.claim = [&c, claimed, count = cert.count_inertia] {
        c.claim->set_windows({claimed}, count);
      };
  }
  // Whatever else was found is evidence as well.
  const index_t returned = std::min(sel.size(), k);
  if (Neighbour<T>* next = neighbour<T>(c)) {  // all of the window, and what was seen outside
    std::vector<index_t> inside;
    for (index_t j = 0; j < run.all.size(); ++j)
      if (run.all.lambda[j] >= cert.lower && run.all.lambda[j] <= cert.upper) inside.push_back(j);
    if (cert.performed && !inside.empty()) next->vectors = take_columns(run.all, inside).x;
    const double width = cert.upper - cert.lower;
    for (double l : run.ritz_hints)
      if ((l < cert.lower && l > cert.lower - width) || (l > cert.upper && l < cert.upper + width)) next->beyond.push_back(l);
  }
  {
    index_t zd = 0;
    std::vector<char> chosen = in_window;
    for (const index_t j : select_nearest(run.all.lambda, t.sigma, k, zero_tol, zd))
      chosen[static_cast<std::size_t>(j)] = 1;
    std::vector<index_t> others;
    // The randomized check has counted all of them by its own values.
    if (!c.search.complete || c.evidence.cleared)
      for (const index_t j : converged_columns(run.all, n2a, n2b, cfg.tol))
        if (!chosen[static_cast<std::size_t>(j)]) others.push_back(j);
    const Block<T> rest = take_columns(run.all, others);
    DenseMatrix<T>& vectors = unreturned_vectors<T>(c);
    vectors.resize(n, sel.size() - returned);
    std::copy(sel.x.data() + n * returned, sel.x.data() + n * sel.size(), vectors.data());
    c.unreturned_lambda.assign(sel.lambda.begin() + returned, sel.lambda.end());
    append_columns(vectors, rest.x);
    c.unreturned_lambda.insert(c.unreturned_lambda.end(), rest.lambda.begin(), rest.lambda.end());
  }
  sel.x.resize_cols(returned);
  sel.lambda.resize(static_cast<std::size_t>(returned));

  Solution<T> sol;
  sol.eigenvalues = sel.lambda;
  sol.eigenvectors = std::move(sel.x);
  rep.restarts = run.restarts;
  rep.op_applies = run.applies;
  // Should the verdict refuse: windows see more where the spectrum's scale hides the distances
  // between its eigenvalues.
  const bool known =
      certain && cert.count_inertia >= k && cert.count_inertia <= 2 * k + kWindowExtra;
  over = BandHandOver{false,
                      true,
                      run.ritz_hints,
                      run.all.lambda,
                      known ? cert.lower : -kInf,
                      known ? cert.upper : kInf};
  return sol;
}

// ======================================================================== windows and slices

/// A point with its exact Sylvester count nu(s) = #{eigenvalues < s}; s = -inf (nu = 0) and
/// s = +inf (nu = n) stand for open window ends. A point inside a certified gap (between two
/// counted points with equal counts) carries that count without a factorization of its own.
struct CountPoint {
  double s = 0.0;
  index_t nu = 0;
  bool detection_off = false;  ///< counted without null-pivot detection (dense cluster)
  bool near = false;           ///< K(s) was singular before s moved off an eigenvalue (or s hugs an
                               ///< unsplittable cluster): a valid count, but no place for a shift
  bool inferred = false;       ///< not counted: known counts on both sides of s agree
};

enum class Anchor { Centre, Lower, Upper };

/// Part of a target window with exact counts at both ends. want >= 0: the slice is a cluster of
/// numerically equal eigenvalues (smallest / largest k ending inside it) of which any `want`
/// are a valid answer; focus is a point of the cluster's tight bracket.
struct Slice {
  CountPoint lo, hi;
  index_t want = -1;
  double focus = std::numeric_limits<double>::quiet_NaN();
  /// >= 0: counts have shown that all of the cluster lies in focus -+ proven, as narrow a bracket
  /// as the factorization resolves; < 0: the run's copies have to show it (check_cluster).
  double proven = -1.0;
  /// Shift where neither end of the slice calls for one of its own (anchor_of).
  Anchor inner = Anchor::Centre;
  /// Part of a group of close eigenvalues that was cut: solved as a whole if this slice fails.
  bool cut = false;
  /// The whole of such a group.
  bool whole = false;
  index_t count() const { return hi.nu - lo.nu; }
  index_t required() const { return want >= 0 ? want : count(); }
};

/// Result of an inertia search. cluster: eigenvalues too close to be split by counts straddle the
/// requested count range; (cl_lo, cl_hi) is their tight bracket (cl_lo.nu < g_lo, cl_hi.nu > g_hi,
/// every eigenvalue counted between them lies in (cl_lo.s, cl_hi.s)) and p lies in the gap beside
/// the cluster on the requested side.
struct Search {
  CountPoint p;
  bool cluster = false;
  CountPoint cl_lo, cl_hi;
  static Search at(const CountPoint& q) {
    Search r;
    r.p = q;
    return r;
  }
};

/// Side of an unsplittable cluster an inertia search returns: Above (the window must contain the
/// cluster: smallest k, slice cuts) or Below (largest k).
enum class Side { Above, Below };

/// Bracket of a cluster that counts cannot split: narrower than this fraction of the bracket in
/// which the same two counts were first seen (the eigenvalues between them are then >= 32x
/// denser than that bracket suggested; five bisections), or than width_min().
constexpr double kClusterShrink = 1.0 / 32.0;
/// Smallest / largest: a cluster at the k-th position with more than max(this, k) copies beyond
/// the k needed is solved partially (any `want` copies of numerically equal eigenvalues).
constexpr index_t kPartialClusterMin = 16;
/// A partial cluster whose eigenvalues differ is solved in full when that costs less than this many
/// counts (what a cut inside it usually takes) ...
constexpr double kSplitCounts = 8.0;
/// ... unless its slice is wider than this times the spread of the eigenvalues found: they are then
/// too close together, seen from a shift at the slice's centre, for a run to tell apart.
constexpr double kFarCentre = 1e7;
/// Counts beside eigenvalues that are not equal: this part of their mean spacing away from them.
constexpr double kBesideSpacing = 0.4;
/// Restarts of a run on a cluster or on a slice cut from one. Copies converge in a few, seen from
/// the cluster (else they are none); eigenvalues hardly farther apart than the factorization
/// resolves can keep a slice from converging, and all of them together are solved then.
constexpr index_t kCutRestarts = 100;
/// Backward error to which the pairs of such a slice, and those next to an end of any slice, are
/// corrected where that is possible.
constexpr double kCloseTol = 1e-14;
/// The ends of a cut cluster's slices, and of the whole cluster in a slice that is wider than
/// kFarCentre allows: this many times as far from its centre as the nearest count that shows no
/// more eigenvalues on that side.
constexpr double kCutReach = 2.0;
constexpr double kWholeReach = 1e4;
/// Deflated reruns of a slice: at most this many beyond the initial deficit, and stop after
/// kStallRounds rounds without a new pair.
constexpr int kExtraRerunRounds = 4;
constexpr int kMaxRerunRounds = 32;
constexpr int kStallRounds = 2;
/// Rerun shift of a multiple eigenvalue: this fraction of the gap to its nearest neighbour away.
constexpr double kMultipletOffset = 0.01;
/// The short run at an edge of the zero band (edge_run): pairs to this relative residual, in at
/// most this many restarts. Its Ritz values only place the first radius (a residual of 5% leaves an
/// error well below that in theta), and its vectors start the run of the slice. Where k takes
/// several slices they help none of them: the run then finds only this many pairs, for the radius.
constexpr index_t kEdgeRunPairs = 32;
constexpr double kEdgeRunTol = 0.05;
constexpr index_t kEdgeRunRestarts = 3;
/// Random part of the start block made from an edge run's vectors: eigenvectors that run missed
/// must not have to grow from rounding.
constexpr double kStartNoise = 0.05;
/// A shift inside a slice moves off an eigenvalue by at most this fraction of the slice's width,
/// by a tenth of it if K is regular there, and away from the zero band: 115 zeros just above a
/// slice, nearer to the shift than the eigenvalues at its lower end after a step up, hid two of
/// those.
constexpr double kShiftRoom = 0.01;
/// A shift whose rounding errors, u |shift - centre|, are more than this part of the resolution
/// measured with it is too far from the centre to measure it.
constexpr double kFarShift = 0.125;
/// The shift for the copies of a proven cluster: at most this part of its half width from its focus
/// (2 resolutions where that is kEqualResolutions of them). At the edge, eigenvalues 16 resolutions
/// from those of the check were returned.
constexpr double kProvenRoom = 2.0 / kEqualResolutions;
/// Multi-process solves: the smallest slice a window is cut into so that every helper gets one
/// (the cost model's own minimum, steps.cpp kMinSlice).
constexpr index_t kHelperMinSlice = 16;

/// Pairs accepted from all slices, eigenvalue order maintained per slice.
template <class T>
struct Pool {
  DenseMatrix<T> x;  ///< n x capacity, the first `used` columns hold the pairs
  index_t used = 0;
  std::vector<double> lambda;
  std::vector<PairMetrics> metrics;
  std::vector<index_t> slice;  ///< producing slice of each pair
};

/// A target window: [lo, hi] with exact counts; want >= 0 marks a partial cluster (see Slice).
using Window = Slice;

/// What a run on a partial cluster showed. equal: all of its eigenvalues lie in centre -+ width;
/// otherwise centre is the mean of the eigenvalues found, spread how far they are apart, and width
/// half the width below which eigenvalues there count as equal.
struct ClusterCheck {
  bool equal = false;
  double centre = 0.0, width = 0.0, spread = 0.0;
};

template <class T>
class WindowSolver {
 public:
  WindowSolver(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac, double n2a, double n2b,
               double scale, const SpectrumEstimate& est)
      : c_(c),
        pencil_(pencil),
        fac_(fac),
        counts_(fac, pencil, c.cfg.inertia_counter == Toggle::On),
        n2a_(n2a),
        n2b_(n2b),
        scale_(scale),
        est_(est),
        n_(pencil.order()) {
    cost_ = make_cost_model(fac.estimate(), mumps_input_size(pencil, fac.stats().complex_form), n_,
                            fac.options().threads, is_complex_v<T>);
    diag_ = b_diagonal(pencil_);
    least_diag_ = *std::min_element(diag_.begin(), diag_.end());
  }

  Solution<T> solve();
  /// Before solve(): see width_of().
  void set_by_scale() { by_scale_ = true; }
  /// Nearest target with a zero band, or whose plain run got no certificate: the k nearest sigma
  /// (outside the band), from windows [sigma - r, sigma + r] (minus the band). plain: what the
  /// plain run found, if there was one.
  void set_nearest(const BandHandOver& plain) { plain_ = plain; }
  /// Helper process side (slice_on_helper, DESIGN §3.9): one slice the leader planned, solved on
  /// this object's factorization by run_slice; its pairs, report and warnings.
  SliceReply<T> run_remote(const SliceTask& t);

 private:
  // ---- counts and cuts
  /// max_step bounds the first moves of a point where K is singular (count_below); in_gap: s was
  /// placed between eigenvalues, and is counted there without null-pivot detection before it moves.
  CountPoint count(double s, double outward, double max_step = kInf, bool in_gap = false);
  /// An end of the interval, or a point beyond it from which one count settles what is inside.
  double beyond_error(double end, double outward) const;
  /// The count at s itself, without null-pivot detection: exact unless an eigenvalue lies within a
  /// few resolutions of the factorization (cluster_split.hpp) of s. For points among eigenvalues
  /// closer than the detection threshold. Exactly singular K: at another point within |room| of s,
  /// and where all of them are, as count(), outward in the direction of room.
  CountPoint count_inside(double s, double room);
  /// count(), but without a factorization where known counts on both sides of s agree.
  CountPoint count_or_infer(double s, double outward, double max_step = kInf, bool in_gap = false);
  void remember(const CountPoint& p);
  /// Checks the counts at the ends of the windows where rounding errors can have changed them
  /// (count_needs_check), and corrects them (check_count). false: one of them stays open. around:
  /// the width of the group of eigenvalues that the windows are parts of.
  bool check_ends(std::vector<Window>& windows, double around = 0.0);
  CountPoint minus_inf() const { return {-kInf, 0, false, false}; }
  CountPoint plus_inf() const { return {kInf, n_, false, false}; }
  double width_min(double x, double y) const {
    return 1e-8 * std::max({scale_, std::abs(x), std::abs(y)});
  }
  double expansion_step() const;
  Search find_count(const CountPoint& a, const CountPoint& b, index_t g_lo, index_t g, index_t g_hi, double start,
                    Side side, double guess = std::numeric_limits<double>::quiet_NaN());
  CountPoint gap_point(const CountPoint& p, double dir, const CountPoint& limit);
  // ---- the export of the certificate (Ctx::claim)
  void keep_factors(const CountPoint& p) {
    if (c_.claim) c_.claim->keep(c_, fac_, p.s);
  }
  void claim_windows(const std::vector<Window>& windows, const std::vector<double>& lambda);
  /// What the search says of its result (SearchNote); lambda: the pairs found in the windows.
  void note_search(bool agreed, const std::vector<Window>& windows,
                   const std::vector<double>& lambda);
  std::vector<Slice> plan(const Window& w);
  /// Eigenvalues beyond k that cost less than one more count.
  index_t cut_slack() const;
  /// The windows for `need` eigenvalues above a (smallest k) or below b (largest k) when the search
  /// for the cut ended at r.
  std::vector<Window> end_windows(const CountPoint& a, const CountPoint& b, const Search& r,
                                  index_t need);
  /// The windows that replace a partial cluster whose eigenvalues are not all equal; empty: solve
  /// all of them.
  std::vector<Window> split_cluster(const Window& w, const ClusterCheck& c);
  /// Whether the pairs of the pool in w (from the slices `from`; empty: all) belong to eigenvalues
  /// in w - the condition under which their number proves that none is missing.
  /// corrections: how often pairs that fail may be corrected (correct_at): they are then no longer
  /// orthogonal to the others (make_independent()).
  bool pairs_inside(const Window& w, const std::vector<std::size_t>& from = {},
                    int corrections = 2);
  /// How far from l an eigenvalue can be, by the residual of the pair (l, x).
  double reach_of(const T* x, const T* ax, const T* bx, double l) const {
    return residual_reach(n_, x, ax, bx, l, diag_);
  }
  /// One application of K(end)^-1 B to these columns of the pool, all with eigenvalues near `end`;
  /// kept if none of them leaves w. False: they are as before.
  bool correct_at(const CountPoint& end, const Window& w, const std::vector<index_t>& cols);
  bool apply_inverse(double shift, const DenseMatrix<T>& x, Block<T>& blk) {
    return inverse_step(c_, fac_, pencil_, shift, x, blk);
  }
  /// w with its ends moved towards `centre`, where known counts allow it, to `reach` times the
  /// distance of the nearest point that has the end's count.
  Window drawn_in(const Window& w, double centre, double reach);
  /// The nearest target's window ends sigma -+ r around the zero band [neg, pos] (both counted), or
  /// without a band.
  std::pair<CountPoint, CountPoint> nearest_ends(const CountPoint& neg, const CountPoint& pos);
  std::pair<CountPoint, CountPoint> nearest_ends();
  void edge_run(const CountPoint& edge, double dir, index_t beyond);
  Anchor anchor_of(const Slice& s) const;
  /// How far from zero the factorization at `edge`, next to it, moves eigenvalues that are zero.
  double zero_resolution(const CountPoint& edge);
  /// The shift of a slice solved from its centre.
  double centre_of(const Slice& s) const;
  // ---- runs
  bool run_slice(const Slice& s, index_t id, ClusterCheck* cluster = nullptr);
  /// Every slice of slices_: by solve_here(i) on the leader, and - in a multi-process solve
  /// - by the helpers that the memory budget leaves room for (DESIGN §3.9).
  template <class Here>
  void solve_slices(Here& solve_here);
  /// Helpers that may take slices now (0: none), and the memory one helper's slice may take.
  int slice_helpers(double& need_bytes, double& share_bytes);
  /// Usable helpers when there are at least two and the options allow slices on them (else 0).
  int slice_helpers_usable() const;
  /// The cost rule of slices on helpers (Toggle::Auto): one slice of c pairs (the slicing cost
  /// model) outweighs a helper's preparation; otherwise false and why.
  bool helper_slices_pay(index_t c, std::string& why) const;
  /// Memory one helper's slice of at most cmax pairs needs (bytes; slice_helpers()).
  double helper_slice_bytes(index_t cmax) const;
  /// Memory of the leader's main factors if it holds them (bytes; released before helpers work).
  double main_factor_bytes() const;
  void parallel_note(const std::string& why);
  SliceTask task_of(std::size_t i, double need_bytes, double share_bytes) const;
  void merge_remote(std::size_t i, int h, SliceReply<T>& r);
  /// Computed eigenvalues of slice s within this distance of one near l are taken for its copies.
  double copy_width(double l, const Slice& s) const {
    return std::min(kEqualWidth * std::max(scale_, std::abs(l)), kCopyFraction * width_of(s));
  }
  /// Width of a slice for the distances that must be small against it (steps of a shift or a count,
  /// the resolution of an end); infinite: they follow the scale of the spectrum alone.
  double width_of(const Slice& s) const { return by_scale_ ? kInf : s.hi.s - s.lo.s; }
  double multiplet_shift(const Block<T>& sel, const Slice& s, std::vector<double>& tried) const;
  double multiplet_rerun_shift(double mean, const Block<T>& sel, const Slice& s) const;
  ClusterCheck check_cluster(const Slice& s, const Block<T>& sel,
                             const std::vector<index_t>& copies);
  void reserve_pool(index_t pairs);
  void append_to_pool(const Block<T>& blk, const std::vector<PairMetrics>& m, index_t id);
  void compact_pool(const std::vector<char>& drop);
  index_t deduplicate();
  /// Makes these pairs of the pool B-orthonormal if their loss exceeds `allowed`
  /// (orthonormalize_b); those that depend on more accurate ones are removed. True: the pool has
  /// changed.
  bool make_independent(const std::vector<index_t>& pairs, double allowed, double& loss);
  bool in_band(double l) const { return band_ >= 0.0 && l > band_lo_ && l < band_hi_; }
  double factorize_anchor(const CountPoint& p, bool& detection_off);

  Ctx& c_;
  const ShiftedPencil<T>& pencil_;
  SparseFactorization<T>& fac_;
  /// Counts on the main object by default: a count point can then serve as a one-sided shift
  /// without refactorization (anchors), which an InertiaCounter count cannot.
  CountSource<T> counts_;
  double n2a_, n2b_, scale_;
  SpectrumEstimate est_;
  index_t n_;
  CostModel cost_;
  index_t c_target_ = 0, c_max_ = 0;
  bool by_scale_ = false;             ///< see width_of()
  double band_ = -1.0;                ///< zero band half-width (zero_filter_tol * scale), < 0: none
  double band_lo_ = 0.0, band_hi_ = 0.0;  ///< the band as counted: (band_lo_, band_hi_) is excluded
  std::vector<double> diag_;              ///< diag(B)
  double least_diag_ = 1.0;               ///< its smallest entry
  std::vector<CountPoint> known_;     ///< every count evaluated (or certified), ascending in s
  std::vector<Slice> slices_;
  std::vector<SliceReport> reports_;  ///< per slice
  Pool<T> pool_;
  index_t restarts_ = 0, applies_ = 0;
  BandHandOver plain_;                 ///< nearest target: see set_nearest()
  std::vector<EdgeRun<T>> edge_runs_;  ///< nearest target: the runs at the band's edges
  std::vector<std::pair<double, CheckedCount>> checked_;  ///< the ends that check_ends() checked
  std::vector<double> sound_;  ///< the ends that it takes as they were counted
  /// Smallest / largest: the two ends of the zero band where the target reaches across it.
  std::vector<CountPoint> band_ends_;
};

template <class T>
void WindowSolver<T>::remember(const CountPoint& p) {
  auto it = std::lower_bound(known_.begin(), known_.end(), p.s, [](const CountPoint& q, double v) { return q.s < v; });
  if (it != known_.end() && it->s == p.s) {
    *it = p;
  } else {
    known_.insert(it, p);
  }
}

template <class T>
CountPoint WindowSolver<T>::count(double s, double outward, double max_step, bool in_gap) {
  for (const auto& p : known_)
    if (p.s == s) return p;
  const double step = std::min(1e-10 * std::max(scale_, std::abs(s)), max_step);
  bool off = false, near = false;
  const index_t nu = count_below(c_, counts_, s, outward, step, &off, in_gap, &near);
  const CountPoint p{s, nu, off, near};
  remember(p);
  event(c_, "count", {{"s", s}, {"nu", static_cast<std::int64_t>(nu)}, {"near_eigenvalue", near}});
  return p;
}

template <class T>
CountPoint WindowSolver<T>::count_inside(double s, double room) {
  for (const auto& p : known_)
    if (p.s == s) return p;
  for (const double part : {0.0, 0.37, -0.41, 0.83}) {  // an exactly zero pivot: beside it
    const double x = s + part * room;
    const Inertia in = counts_.count(c_, x, /*detection=*/false);
    if (!in.valid) continue;
    const CountPoint p{x, in.neg, true, false};
    remember(p);
    event(c_, "count",
          {{"s", x}, {"nu", static_cast<std::int64_t>(p.nu)}, {"near_eigenvalue", false}});
    return p;
  }
  return count(s, room < 0 ? -1.0 : +1.0, std::abs(room));
}

// A count says nothing of the eigenvalues within its error. Where that is more than the verdict
// leaves open at an end of the interval, the end is counted farther outside, so that one count will
// do: what lies between is found with the others and not returned. Not far, else it could be many,
// and at most half of the way to zero, where a null space may lie that the end is to leave out.
template <class T>
double WindowSolver<T>::beyond_error(double end, double outward) const {
  const Target& t = c_.cfg.target;
  const Proofs& p = proofs(c_, pencil_.a(), pencil_.b());
  const double error = p.errors(end), width = t.upper - t.lower;
  const double open =
      std::min(std::max(kVerdictTie * std::abs(end), p.zero_unit), kVerdictOpen * width);
  const double step = 4.0 * error, moved = end + outward * step;
  const bool into_band = std::abs(end) > band_ && std::abs(moved) <= band_;
  return p.weight.proven && error > 0.9 * open &&
                 step <= std::min(0.5 * std::abs(end), kEndFraction * width) && !into_band
             ? moved
             : end;
}

// nu does not decrease with s, so two known counts that agree fix it between them (0 and n beyond
// the ends of the spectrum). A count is wrong only about eigenvalues within rounding of its point
// (steps.cpp count_below), and the same holds for what follows from it. For a semidefinite A the
// count below the band says that nothing is there: no second count further out is needed.
template <class T>
CountPoint WindowSolver<T>::count_or_infer(double s, double outward, double max_step, bool in_gap) {
  index_t below = 0, above = n_;
  for (const auto& p : known_) {
    if (p.s == s) return p;
    if (p.s < s) below = std::max(below, p.nu);
    if (p.s > s) above = std::min(above, p.nu);
  }
  if (below != above) return count(s, outward, max_step, in_gap);
  const CountPoint p{s, below, false, false, true};
  remember(p);
  event(c_, "count_inferred", {{"s", s}, {"nu", static_cast<std::int64_t>(below)}});
  return p;
}

/// check_ends(): this part of a negligible error (count_needs_check) is roundoff.
constexpr double kSpreadCopies = 1e-6;

template <class T>
bool WindowSolver<T>::check_ends(std::vector<Window>& windows, double around) {
  bool certain = true;
  // The count at s if checked counts prove it: none below or all below, or the same on both sides.
  const auto proven = [&](double s) {
    CheckedCount below{true, 0, 0.0}, above{true, n_, 0.0};
    for (const auto& [at, k] : checked_) {
      if (!k.certain) continue;
      if (at < s && k.nu >= below.nu) below = k;
      if (at > s && k.nu <= above.nu) above = k;
    }
    return CheckedCount{below.nu == above.nu, below.nu, std::max(below.error, above.error)};
  };
  const auto check_end = [&](CountPoint p, double width) {
    const auto known = std::find_if(checked_.begin(), checked_.end(),
                                    [&](const auto& q) { return q.first == p.s; });
    CheckedCount k;
    if (known != checked_.end()) {
      k = known->second;
    } else {
      if (std::find(sound_.begin(), sound_.end(), p.s) != sound_.end()) return;
      bool sound = !count_needs_check(c_, pencil_, p.s, p.detection_off, width);
      if (!sound) {
        k = proven(p.s);
        if (!k.certain) k = check_count(c_, pencil_, fac_, p.s, p.nu);
        // Among copies that rounding has spread nothing tells which are on which side, and nothing
        // needs to if the errors are at the level of roundoff, seen from the group.
        sound = !k.certain && around > 0.0 &&
                !count_needs_check(c_, pencil_, p.s, false, kSpreadCopies * around);
      }
      if (sound) {
        sound_.push_back(p.s);
        return;
      }
      checked_.emplace_back(p.s, k);
    }
    if (!k.certain) {
      const std::string why = unsure_count(p.s);
      const auto& said = c_.search.doubts;
      if (std::find(said.begin(), said.end(), why) == said.end()) doubt(c_, why);
      certain = false;
    }
    if (k.nu == p.nu) return;
    for (CountPoint& q : known_)
      if (q.s == p.s) q.nu = k.nu;
    for (CountPoint& q : band_ends_)
      if (q.s == p.s) q.nu = k.nu;
    for (Window& w : windows)
      for (CountPoint* q : {&w.lo, &w.hi})
        if (q->s == p.s) q->nu = k.nu;
  };
  std::vector<std::pair<CountPoint, double>> ends, outer;  // with the width of the window
  const bool smallest = c_.cfg.target.mode == TargetMode::Smallest;
  double reach = 0.0;
  for (const Window& w : windows) {
    for (const double s : {w.lo.s, w.hi.s})
      if (std::isfinite(s)) reach = std::max(reach, std::abs(s));
    if (w.want >= 0) {
      // The near end of a cluster says that nothing lies between it and the window or the zero band
      // before it. Where it is the end of that window as well, the narrower of the two decides.
      const CountPoint& p = smallest ? w.lo : w.hi;
      if (std::isfinite(p.s)) outer.emplace_back(p, std::abs(p.s));
      continue;
    }
    // An open window: its eigenvalues reach as far as its one end is from zero.
    const double lo = w.lo.s, hi = w.hi.s;
    const double width = std::isfinite(hi - lo) ? hi - lo
                         : std::isfinite(lo)    ? std::abs(lo)
                                                : std::abs(hi);
    for (const CountPoint& p : {w.lo, w.hi})
      if (std::isfinite(p.s)) ends.emplace_back(p, width);
  }
  // Eigenvalues on the wrong side of an end of the zero band would pass for zeros.
  for (const CountPoint& p : band_ends_) outer.emplace_back(p, std::max(reach, std::abs(p.s)));
  ends.insert(ends.end(), outer.begin(), outer.end());
  // First the end whose factors are held, last those whose counts follow from others.
  const double held = c_.held.shift;
  const auto rank = [&](const CountPoint& p) { return p.s == held ? 0 : p.inferred ? 2 : 1; };
  std::stable_sort(ends.begin(), ends.end(), [&](const auto& p, const auto& q) {
    return rank(p.first) < rank(q.first);
  });
  for (const auto& [p, width] : ends) check_end(p, width);
  for (Window& w : windows)
    if (w.count() < std::max<index_t>(w.want, 0)) {  // the other end of a cluster is not checked
      certain = false;
      w.hi.nu = w.lo.nu + std::max<index_t>(w.want, 0);
    }
  return certain;
}

template <class T>
double WindowSolver<T>::expansion_step() const {
  double d = 1e-6 * std::max(scale_, 1e-300);
  if (est_.valid) {
    d = std::max({d, est_.lo2 - est_.lo1, est_.hi1 - est_.hi2, 1e-3 * (est_.hi1 - est_.lo1)});
  }
  return d;
}

// A point p in (a, b) with g_lo <= nu(p) <= g_hi, aiming at g (a.nu < g_lo <= g <= g_hi < b.nu).
// Brackets from the known counts are narrowed by count interpolation (regula falsi with the
// Illinois modification: the end retained twice in a row gets half the weight; steps kept 5%
// inside the bracket) - by bisection after a count that equals one of the bracket's end counts,
// a sign that the eigenvalues between are not spread as interpolation assumes; an open end is
// found by geometric expansion from the finite point (start, or the bracket end that overshot).
// Eigenvalues too close together to be split by counts (the bracket of the same two counts shrank
// by kClusterShrink, or to width_min) end the search: the result is then a point in the gap
// beside that cluster on the requested side (gap_point), never one hugging it - such a point
// would be a poor shift, and reaching it took ~20 more counts.
template <class T>
Search WindowSolver<T>::find_count(const CountPoint& a, const CountPoint& b, index_t g_lo, index_t g, index_t g_hi,
                                   double start, Side side, double guess) {
  int same_side = 0, last_side = 0;
  double lft_weight = 1.0, rgt_weight = 1.0;  // Illinois weights of the retained ends
  index_t expansions = 0;
  index_t pair_lo = -1, pair_hi = -1;
  double pair_width = kInf;  // bracket width when its two end counts were first seen
  bool bisect = false;       // the last count repeated an end count of the bracket
  CountPoint lft = a, rgt = b;
  auto bracket = [&]() -> const CountPoint* {
    lft = a;
    rgt = b;
    const CountPoint* best = nullptr;
    for (const auto& p : known_) {
      if (!(p.s > a.s && p.s < b.s)) continue;
      if (p.nu >= g_lo && p.nu <= g_hi) {
        if (!best || std::abs(p.nu - g) < std::abs(best->nu - g)) best = &p;
      } else if (p.nu < g_lo) {
        lft = p;  // ascending: the last one is the largest
      } else if (rgt.s == b.s) {
        rgt = p;  // the first one above g_hi
      }
    }
    return best;
  };
  auto beside_cluster = [&]() {
    Search r;
    r.cluster = true;
    r.cl_lo = lft;
    r.cl_hi = rgt;
    r.p = side == Side::Above ? gap_point(rgt, +1.0, b) : gap_point(lft, -1.0, a);
    event(c_, "count_cluster", {{"lower", lft.s}, {"upper", rgt.s},
                                {"eigenvalues", static_cast<std::int64_t>(rgt.nu - lft.nu)}, {"point", r.p.s}});
    return r;
  };
  for (int it = 0; it < 40; ++it) {
    if (const CountPoint* best = bracket()) return Search::at(*best);
    const bool lf = std::isfinite(lft.s), rf = std::isfinite(rgt.s);
    if (lf && rf) {
      if (lft.nu != pair_lo || rgt.nu != pair_hi) {
        pair_lo = lft.nu;
        pair_hi = rgt.nu;
        pair_width = rgt.s - lft.s;
      }
      if (rgt.s - lft.s <= std::max(width_min(lft.s, rgt.s), kClusterShrink * pair_width)) return beside_cluster();
    }
    double s = 0.0;
    const double d = expansion_step() * std::pow(4.0, static_cast<double>(expansions));
    if (std::isfinite(guess) && guess > lft.s && guess < rgt.s) {
      s = guess;  // caller's estimate (local eigenvalue density), tried once
      guess = std::numeric_limits<double>::quiet_NaN();
    } else if (!lf && !rf) {
      s = start;
    } else if (!lf) {  // expand downward from the point that overshot
      s = rgt.s - d;
      ++expansions;
    } else if (!rf) {
      s = lft.s + d;
      ++expansions;
    } else if (bisect) {
      s = 0.5 * (lft.s + rgt.s);
    } else {
      const double fl = lft_weight * (static_cast<double>(lft.nu) - static_cast<double>(g));  // < 0
      const double fr = rgt_weight * (static_cast<double>(rgt.nu) - static_cast<double>(g));  // > 0
      const double frac = std::clamp(-fl / (fr - fl), 0.05, 0.95);
      s = lft.s + frac * (rgt.s - lft.s);
    }
    const CountPoint p = count(s, +1.0);
    bisect = lf && rf && (p.nu == lft.nu || p.nu == rgt.nu);
    const int sd = p.nu < g_lo ? -1 : (p.nu > g_hi ? +1 : 0);
    same_side = (sd != 0 && sd == last_side) ? same_side + 1 : 1;
    last_side = sd;
    // Illinois: a new left end twice in a row halves the weight of the retained right end, and
    // vice versa; a switch of sides resets both.
    if (same_side >= 2 && sd < 0) rgt_weight *= 0.5;
    if (same_side >= 2 && sd > 0) lft_weight *= 0.5;
    if (same_side == 1) lft_weight = rgt_weight = 1.0;
  }
  if (const CountPoint* best = bracket()) return Search::at(*best);
  if (!std::isfinite(lft.s) || !std::isfinite(rgt.s))
    HS_THROW(NotConverged, "inertia search found no point with " << g << " eigenvalues below it");
  return beside_cluster();  // out of iterations: treat the bracket as unsplittable
}

// A point beside p on side dir (+1: above p, -1: below), in the same spectral gap (count p.nu),
// strictly between p and limit: the middle of the part of the gap that known counts certify (they
// share p's count, so no eigenvalue lies between them). Without such a point, up to three counts
// at p + dir * delta (delta: half the distance to the next known count, else the expansion step,
// quartered while the count differs) certify one. Each half of a certified gap keeps the point
// away from both the eigenvalues at p's side and the next ones beyond. If no gap is found, p is
// returned flagged near.
template <class T>
CountPoint WindowSolver<T>::gap_point(const CountPoint& p, double dir, const CountPoint& limit) {
  CountPoint far = p, next = limit;
  auto consider = [&](const CountPoint& q) {  // q beyond p, in order of distance; false: stop
    if (q.nu != p.nu) {
      next = q;
      return false;
    }
    far = q;
    return true;
  };
  if (dir > 0) {
    for (const auto& q : known_)
      if (q.s > p.s && q.s < limit.s && !consider(q)) break;
  } else {
    for (auto it = known_.rbegin(); it != known_.rend(); ++it)
      if (it->s < p.s && it->s > limit.s && !consider(*it)) break;
  }
  if (next.s == limit.s && std::isfinite(limit.s) && limit.nu == p.nu) far = limit;  // the gap reaches limit
  auto middle = [&](const CountPoint& q) {
    const CountPoint m{0.5 * (p.s + q.s), p.nu, p.detection_off || q.detection_off, false};
    remember(m);
    return m;
  };
  if (far.s != p.s) return middle(far);
  double delta = std::isfinite(next.s) ? 0.5 * std::abs(next.s - p.s) : expansion_step();
  for (int t = 0; t < 3; ++t) {
    const CountPoint q = count(p.s + dir * delta, dir, delta);
    if (q.nu == p.nu && dir * (q.s - p.s) > 0) return middle(q);
    delta *= 0.25;
  }
  CountPoint out = p;
  out.near = true;
  return out;
}

// The windows as the export claims them. An end of a one-ended target with nothing beyond it is
// open, and so is an inferred one of a nearest target: the counts it was inferred from say that no
// eigenvalue lies beyond. Any other inferred end gets a factorization of its own (ClaimExport). A
// partial cluster is left out: its eigenvalues are counted by nobody; what the claim says is that
// all others before it are there (an empty window if there are none). lambda: the pairs found in
// the windows.
template <class T>
void WindowSolver<T>::claim_windows(const std::vector<Window>& windows,
                                    const std::vector<double>& lambda) {
  if (!c_.claim) return;
  const TargetMode mode = c_.cfg.target.mode;
  auto end = [&](const CountPoint& p, double width) {
    const bool at_cluster = std::any_of(windows.begin(), windows.end(), [&](const Window& w) {
      return w.want >= 0 && (w.lo.s == p.s || w.hi.s == p.s);
    });
    const double d = 2.0 * end_resolution(scale_, p.s, width);
    const bool pair =
        std::any_of(lambda.begin(), lambda.end(), [&](double l) { return std::abs(l - p.s) <= d; });
    return ClaimEnd{p.s, p.nu, p.near || p.detection_off || pair, at_cluster};
  };
  auto claim = [&](const CountPoint& lo, const CountPoint& hi) {
    const bool nothing_below = lo.nu == 0 && (mode == TargetMode::Smallest || lo.inferred);
    const bool nothing_above = hi.nu == n_ && (mode == TargetMode::Largest || hi.inferred);
    const CountPoint a = nothing_below ? minus_inf() : lo, b = nothing_above ? plus_inf() : hi;
    const double width = by_scale_ ? kInf : b.s - a.s;
    return ClaimWindow{end(a, width), end(b, width)};
  };
  std::vector<ClaimWindow> claims;
  std::string note;
  for (const Window& w : windows)
    if (w.want < 0) claims.push_back(claim(w.lo, w.hi));
  for (const Window& w : windows) {
    if (w.want < 0) continue;
    note = "the cluster [" + fmt(w.lo.s) + ", " + fmt(w.hi.s) +
           "], in which the target ends, is outside the window";
    // The claim ends below the cluster, or above it.
    const bool below = mode != TargetMode::Largest;
    if (std::any_of(windows.begin(), windows.end(),
                    [&](const Window& v) { return below ? v.hi.s == w.lo.s : v.lo.s == w.hi.s; }))
      continue;
    const double edge = below ? band_hi_ : band_lo_;
    CountPoint stop = below ? w.lo : w.hi;
    if (!(band_ >= 0 && (below ? stop.s >= edge : stop.s <= edge))) {
      claims.push_back(below ? claim(minus_inf(), stop) : claim(stop, plus_inf()));
      continue;
    }
    if (stop.s == edge) {
      // No count separates the cluster's window from the band. Those that proved the cluster to lie
      // in focus -+ proven also show that nothing lies between the band and there: half of that.
      const double near = below ? w.focus - w.proven : w.focus + w.proven;
      if (!(w.proven >= 0 && (below ? near > edge : near < edge))) continue;
      stop = {0.5 * (edge + near), stop.nu, false, false, true};
    }
    const CountPoint beside = count(edge, below ? -1.0 : +1.0);  // known: no factorization
    claims.push_back(below ? claim(beside, stop) : claim(stop, beside));
  }
  std::sort(claims.begin(), claims.end(),
            [](const ClaimWindow& p, const ClaimWindow& q) { return p.lower.s < q.lower.s; });
  // Windows with no eigenvalue between them are one (beside a zero band without eigenvalues, or
  // where a cluster was cut), and so are those that overlap: a cluster whose ends were drawn in no
  // longer begins where the window before it ends.
  std::vector<ClaimWindow> merged;
  for (const ClaimWindow& w : claims) {
    if (merged.empty() || merged.back().upper.nu < w.lower.nu)
      merged.push_back(w);
    else if (merged.back().upper.s < w.upper.s)
      merged.back().upper = w.upper;
  }
  c_.search.claim = [this_claim = c_.claim, merged, note,
                     pairs = static_cast<index_t>(lambda.size())] {
    this_claim->set_windows(merged, pairs, note);
  };
}

// Cuts window w into slices of at most c_max_ eigenvalues (aiming at c_target_), marching upward
// from the finite lower end (an open lower end first gets its own leftmost slice). A partial
// cluster window is one slice.
template <class T>
std::vector<Slice> WindowSolver<T>::plan(const Window& w) {
  const CountPoint& a = w.lo;
  const CountPoint& b = w.hi;
  if (w.want >= 0) return {w};
  std::vector<CountPoint> cuts{a};
  CountPoint cur = a;
  auto next_cut = [&](index_t remaining) {
    const index_t step = remaining <= 2 * c_target_ ? (remaining + 1) / 2 : c_target_;
    const index_t g_lo = cur.nu + std::max<index_t>(1, step / 2);
    const index_t g_hi = cur.nu + std::min(c_max_, remaining - 1);
    const double start = std::isfinite(cur.s) ? cur.s : (est_.valid ? est_.lo1 : b.s);
    // First guess from the local eigenvalue density: that of the previous slice, else the average
    // over what is left of the window (open ends: up to the estimated end of the spectrum).
    double guess = std::numeric_limits<double>::quiet_NaN();
    const double from = std::isfinite(cur.s) ? cur.s : (est_.valid ? est_.lo1 : kInf);
    const double to = std::isfinite(b.s) ? b.s : (est_.valid ? est_.hi1 : kInf);
    if (cuts.size() >= 2 && std::isfinite(cuts[cuts.size() - 2].s) && std::isfinite(cur.s) &&
        cur.nu > cuts[cuts.size() - 2].nu) {
      const CountPoint& prev = cuts[cuts.size() - 2];
      guess = cur.s + (cur.s - prev.s) * static_cast<double>(step) / static_cast<double>(cur.nu - prev.nu);
    } else if (std::isfinite(from) && std::isfinite(to) && to > from) {
      guess = from + (to - from) * static_cast<double>(step) / static_cast<double>(b.nu - cur.nu);
    }
    return find_count(cur, b, g_lo, cur.nu + step, std::max(g_lo, g_hi), start, Side::Above, guess).p;
  };
  while (b.nu - cur.nu > c_max_) {
    const CountPoint p = next_cut(b.nu - cur.nu);
    if (p.nu <= cur.nu || !(p.s < b.s)) break;
    cuts.push_back(p);
    cur = p;
  }
  cuts.push_back(b);
  std::vector<Slice> out;
  for (std::size_t i = 0; i + 1 < cuts.size(); ++i)
    if (cuts[i + 1].nu > cuts[i].nu) out.push_back({cuts[i], cuts[i + 1]});
  // Only the slice at the window's far end can reach across an empty gap.
  if (!out.empty() && w.inner == Anchor::Upper) out.front().inner = w.inner;
  if (!out.empty() && w.inner == Anchor::Lower) out.back().inner = w.inner;
  for (Slice& s : out) s.cut = w.cut;
  return out;
}

template <class T>
index_t WindowSolver<T>::cut_slack() const {
  const index_t k = c_.cfg.target.k;
  return std::clamp<index_t>(
      static_cast<index_t>(cost_.t_factor /
                           std::max(cost_.marginal_pair(std::min(k, c_target_)), 1e-300)),
      1, std::max<index_t>(16, k));
}

// One window up to (from) the cut r.p - or, where the k-th eigenvalue lies in a cluster with many
// more copies than needed, a window for what lies before the cluster and a partial cluster window.
template <class T>
std::vector<Window> WindowSolver<T>::end_windows(const CountPoint& a, const CountPoint& b,
                                                 const Search& r, index_t need) {
  const index_t enough = std::max(kPartialClusterMin, need);
  std::vector<Window> out;
  if (c_.cfg.target.mode == TargetMode::Smallest) {
    const index_t g = a.nu + need;  // nu(U) >= g
    if (!(r.cluster && r.cl_hi.nu - g > enough)) return {Window{a, r.p}};
    const CountPoint below = gap_point(r.cl_lo, -1.0, a);
    if (below.nu > a.nu) out.push_back({a, below});
    out.push_back({below, r.p, g - below.nu, 0.5 * (r.cl_lo.s + r.cl_hi.s)});
  } else {
    const index_t g = b.nu - need;  // nu(L) <= g
    if (!(r.cluster && g - r.cl_lo.nu > enough)) return {Window{r.p, b}};
    const CountPoint above = gap_point(r.cl_hi, +1.0, b);
    if (b.nu > above.nu) out.push_back({above, b});
    out.push_back({r.p, above, above.nu - g, 0.5 * (r.cl_lo.s + r.cl_hi.s)});
  }
  return out;
}

template <class T>
Window WindowSolver<T>::drawn_in(const Window& w, double centre, double reach) {
  Window out = w;
  for (const double dir : {-1.0, 1.0}) {
    CountPoint& end = dir < 0 ? out.lo : out.hi;
    double nearest = dir * (end.s - centre);
    for (const auto& q : known_)
      if (q.nu == end.nu && dir * (q.s - centre) > 0)
        nearest = std::min(nearest, dir * (q.s - centre));
    if (!(nearest > 0 && reach * nearest < dir * (end.s - centre))) continue;
    end = {centre + dir * reach * nearest, end.nu, false, false, true};
    remember(end);
  }
  return out;
}

// As many orthonormal vectors with Ritz values in w as w has eigenvalues do not prove that all of
// them are found: a vector accepted with a residual of tol * scale can belong to an eigenvalue just
// beyond an end of w and have its Ritz value just inside. Ends in a wide gap leave no room for
// that, ends between close eigenvalues do (scale 4e7, a cut 1e-9 from the next eigenvalues: 8 of 28
// pairs were theirs, and 8 eigenvalues of the window were missing). An eigenvalue lies within the
// residual of each pair, measured in the norm of B^-1 (here diag(B)^-1, with kResidualReach). Where
// that reaches beyond an end, a count there has to show that no eigenvalue lies between.
// If it does not, the pairs next to that end are corrected with the factorization there: among
// eigenvalues that are close together, seen from the slice's own shift, the run cannot separate
// them any better.
template <class T>
bool WindowSolver<T>::pairs_inside(const Window& w, const std::vector<std::size_t>& from,
                                   int corrections) {
  constexpr index_t kChunk = 32;
  for (int round = 0;; ++round) {
    // The residuals known already, with the smallest entry of diag(B), settle most pairs (x is
    // B-normalized); only the others are looked at closer.
    std::vector<index_t> cols;
    for (index_t j = 0; j < pool_.used; ++j) {
      const auto q = static_cast<std::size_t>(j);
      const double l = pool_.lambda[q];
      const auto id = static_cast<std::size_t>(pool_.slice[q]);
      if (l < w.lo.s || l > w.hi.s ||
          (!from.empty() && std::find(from.begin(), from.end(), id) == from.end()))
        continue;
      const double reach = kResidualReach * pool_.metrics[q].abs_residual / std::sqrt(least_diag_);
      if (!(reach <= l - w.lo.s && reach <= w.hi.s - l)) cols.push_back(j);
    }
    if (cols.empty()) return true;
    double below = 0.0, above = 0.0;  // how far beyond the ends an eigenvalue can lie
    std::vector<index_t> at_lo, at_hi;
    for (std::size_t first = 0; first < cols.size(); first += kChunk) {
      const auto m = static_cast<index_t>(std::min<std::size_t>(kChunk, cols.size() - first));
      DenseMatrix<T> x(n_, m), ax, bx;
      for (index_t j = 0; j < m; ++j) std::copy_n(pool_.x.col(cols[first + j]), n_, x.col(j));
      apply_block(&pencil_.a(), x, ax);
      apply_block(pencil_.b(), x, bx);
      for (index_t j = 0; j < m; ++j) {
        const index_t col = cols[first + static_cast<std::size_t>(j)];
        const double l = pool_.lambda[static_cast<std::size_t>(col)];
        const double reach = reach_of(x.col(j), ax.col(j), bx.col(j), l);
        if (!std::isfinite(reach)) return false;
        if (reach > l - w.lo.s) at_lo.push_back(col);
        if (reach > w.hi.s - l) at_hi.push_back(col);
        below = std::max(below, reach - (l - w.lo.s));
        above = std::max(above, reach - (w.hi.s - l));
      }
    }
    const auto clear = [&](const CountPoint& end, double dir, double reach) {
      if (!(reach > 0.0) || end.nu == (dir < 0 ? 0 : n_)) return true;
      for (const auto& q : known_)
        if (q.nu == end.nu && dir * (q.s - end.s) >= reach) return true;
      try {
        return count(end.s + dir * reach, dir, reach).nu == end.nu;
      } catch (const Error& e) {
        if (e.code() == Error::Code::Internal) throw;
        return false;
      }
    };
    const bool lo = clear(w.lo, -1.0, below), hi = clear(w.hi, +1.0, above);
    event(c_, "pairs_inside",
          {{"lower", w.lo.s},
           {"upper", w.hi.s},
           {"pairs", static_cast<std::int64_t>(cols.size())},
           {"reach_below", below},
           {"reach_above", above},
           {"inside", lo && hi}});
    if (lo && hi) return true;
    if (round >= corrections || (!lo && !correct_at(w.lo, w, at_lo)) ||
        (!hi && !correct_at(w.hi, w, at_hi)))
      return false;
  }
}

template <class T>
bool WindowSolver<T>::correct_at(const CountPoint& end, const Window& w,
                                 const std::vector<index_t>& cols) {
  const auto m = static_cast<index_t>(cols.size());
  Block<T> blk;
  blk.x.resize(n_, m);
  std::vector<PairMetrics> metrics;
  try {
    bool off = false;
    const double s = factorize_anchor(end, off);
    PhaseScope phase(c_.clock, Phase::Verify);
    DenseMatrix<T> x(n_, m);
    for (index_t j = 0; j < m; ++j) std::copy_n(pool_.x.col(cols[j]), n_, x.col(j));
    if (!apply_inverse(s, x, blk)) return false;
    metrics = block_metrics(blk, n2a_, n2b_);
  } catch (const Error& e) {
    if (e.code() == Error::Code::Internal) throw;
    return false;
  }
  applies_ += m;
  for (index_t j = 0; j < m; ++j)
    if (!(blk.lambda[j] >= w.lo.s && blk.lambda[j] <= w.hi.s) || in_band(blk.lambda[j]) ||
        !(metrics[j].backward_error <= c_.cfg.tol))
      return false;
  for (index_t j = 0; j < m; ++j) {
    const auto q = static_cast<std::size_t>(cols[j]);
    std::copy_n(blk.x.col(j), n_, pool_.x.col(cols[j]));
    pool_.lambda[q] = blk.lambda[j];
    pool_.metrics[q] = metrics[j];
  }
  return true;
}

// find_count takes eigenvalues for a cluster after a few bisections that do not split them. If the
// run on the cluster finds that they differ, the cut is searched between them, down to the width
// that the factorization resolves (split_search). It starts from every count made so far, among
// them the two that check_cluster placed around the eigenvalues found. What cannot be split at that
// width is a cluster after all, now with the bracket that proves it.
template <class T>
std::vector<Window> WindowSolver<T>::split_cluster(const Window& given, const ClusterCheck& c) {
  const Window w = drawn_in(given, c.centre, kCutReach);
  const bool smallest = c_.cfg.target.mode == TargetMode::Smallest;
  const index_t extra = w.count() - w.want;
  const bool far = given.hi.s - given.lo.s > kFarCentre * c.spread;
  const double in_full =
      static_cast<double>(extra) * cost_.marginal_pair(std::min(w.count(), c_target_));
  if (!far && in_full < kSplitCounts * cost_.t_factor) return {};
  SplitProblem p;
  const index_t slack = cut_slack();
  if (smallest) {
    p.g_lo = w.lo.nu + w.want;
    p.g_hi = std::min(p.g_lo + slack, w.hi.nu - 1);
  } else {
    p.g_hi = w.hi.nu - w.want;
    p.g_lo = std::max(p.g_hi - slack, w.lo.nu + 1);
  }
  p.centre = c.centre;
  p.width = 2.0 * c.width;
  // No more counts than what solving the whole group costs, where that is a way out.
  if (!far)
    p.max_counts = static_cast<int>(
        std::min<double>(in_full / std::max(cost_.t_factor, 1e-300), kMaxSplitCounts));
  CountPoint lo = w.lo, hi = w.hi, cut;
  bool found = false;
  for (const auto& q : known_) {
    if (!(q.s > w.lo.s && q.s < w.hi.s)) continue;
    if (q.nu < p.g_lo) {
      lo = q;
    } else if (q.nu <= p.g_hi) {
      // The point nearest to the rest of the group: farthest from the eigenvalues of the window.
      if (!found || smallest) cut = q;
      found = true;
    } else {
      hi = q;
      break;
    }
  }
  // A cut that check_cluster placed right beside an eigenvalue is a poor shift: a better one is
  // searched between it and the rest of the group.
  const bool beside = found && std::abs(cut.s - c.centre) <= 1.5 * c.width;
  int counts = 0;
  if (!found || beside) {
    if (beside) (smallest ? lo : hi) = cut;
    p.lo = {lo.s, lo.nu};
    p.hi = {hi.s, hi.nu};
    std::vector<CountPoint> made{lo, hi};
    const SplitResult r = split_search(p, [&](double s, double room) {
      made.push_back(count_inside(s, room));
      return SplitPoint{made.back().s, made.back().nu};
    });
    counts = r.counts;
    const auto point = [&](const SplitPoint& q) {
      return *std::find_if(made.begin(), made.end(),
                           [&](const CountPoint& m) { return m.s == q.s && m.nu == q.nu; });
    };
    if (r.split) {
      found = true;
      cut = point(r.cut);
    } else if (!found) {
      lo = point(r.lo);
      hi = point(r.hi);
    }
  }
  event(c_, "cluster_split",
        {{"lower", w.lo.s},
         {"upper", w.hi.s},
         {"eigenvalues", static_cast<std::int64_t>(w.count())},
         {"centre", c.centre},
         {"spread", c.spread},
         {"equal_width", p.width},
         {"split", found},
         {"cut", found ? cut.s : 0.5 * (lo.s + hi.s)},
         {"counts", static_cast<std::int64_t>(counts)}});
  std::vector<Window> out;
  if (found) {
    // The shift at the cut: its factorization is there, and only the slice's side of it is asked
    // for.
    out.push_back(smallest ? Window{w.lo, cut} : Window{cut, w.hi});
    out.back().inner = smallest ? Anchor::Upper : Anchor::Lower;
    out.back().cut = true;
    return out;
  }
  if (hi.s - lo.s > p.width) return {};  // out of counts
  Search r;
  r.cluster = true;
  r.cl_lo = lo;
  r.cl_hi = hi;
  r.p = smallest ? gap_point(hi, +1.0, w.hi) : gap_point(lo, -1.0, w.lo);
  out = end_windows(w.lo, w.hi, r, w.want);
  for (Window& q : out) {
    if (q.want >= 0) q.proven = 0.5 * (hi.s - lo.s);
    if (q.want < 0) q.inner = smallest ? Anchor::Upper : Anchor::Lower;
    q.cut = true;
  }
  return out;
}

// Measured on random combinations of the eigenvectors with eigenvalues near zero
// (factor_resolution).
template <class T>
double WindowSolver<T>::zero_resolution(const CountPoint& edge) {
  constexpr index_t kVectors = 4;
  constexpr std::uint64_t kSeed = 20261224;
  if (c_.held.shift != edge.s && !try_refactorize_at(c_, fac_, edge.s, edge.detection_off) &&
      !try_refactorize_at(c_, fac_, edge.s, true))
    return 0.0;
  const index_t m = std::min(n_, kVectors);
  DenseMatrix<T> x(n_, m);
  for (index_t j = 0; j < m; ++j)
    linalg::fill_random(x.col(j), n_, kSeed, static_cast<std::uint64_t>(j));
  DenseMatrix<T> y = x;
  fac_.solve(y.data(), m, n_);
  for (index_t j = 0; j < m; ++j) {
    const double f = 1.0 / std::sqrt(std::real(linalg::dot(n_, y.col(j), y.col(j))));
    if (!std::isfinite(f)) return 0.0;
    for (index_t i = 0; i < n_; ++i) y(i, j) *= T(f);
  }
  std::vector<index_t> all(static_cast<std::size_t>(m));
  std::iota(all.begin(), all.end(), index_t{0});
  return factor_resolution<T>(pencil_, &fac_, edge.s, y, all);
}

// The middle of the slice - but for a nearest target that is solved again (BandHandOver::in_doubt)
// the middle is sigma, where the plain run had its shift: on an eigenvalue, K^-1 turns every vector
// into that eigenvector, and neither the run nor a correction gets the others accurate. There: the
// point about the middle, within one mean distance of the eigenvalues, that is farthest from sigma
// and from the values that the plain run found.
template <class T>
double WindowSolver<T>::centre_of(const Slice& s) const {
  constexpr int kSteps = 8;
  const double centre = 0.5 * (s.lo.s + s.hi.s);
  if (!plain_.in_doubt || s.count() == 0) return centre;
  const double spacing = (s.hi.s - s.lo.s) / static_cast<double>(s.count() + 1);
  const auto clearance = [&](double x) {
    double d = std::abs(x - c_.cfg.target.sigma);
    for (double l : plain_.computed)
      if (std::isfinite(l)) d = std::min(d, std::abs(x - l));
    return d;
  };
  double best = centre;
  for (int j = -kSteps; j <= kSteps; ++j) {
    const double x = centre + spacing * static_cast<double>(j) / kSteps;
    if (clearance(x) > clearance(best)) best = x;
  }
  return best;
}

// Shift placement (see the file comment): one-sided toward the side that holds nothing or borders
// the zero band, else the centre. A finite end flagged near (an eigenvalue on it, e.g. a user
// bound) is no anchor: such a slice takes the centre shift; an open slice moves its shift into the
// gap beside that end (run_slice).
template <class T>
Anchor WindowSolver<T>::anchor_of(const Slice& s) const {
  if (!std::isfinite(s.hi.s)) return Anchor::Lower;  // windows have at least one finite end
  if (!std::isfinite(s.lo.s)) return Anchor::Upper;
  // Next to the band: the shift at the far end, away from the band's cluster.
  if (band_ >= 0 && s.hi.s == band_lo_) return s.lo.near ? Anchor::Centre : Anchor::Lower;
  if (band_ >= 0 && s.lo.s == band_hi_) return s.hi.near ? Anchor::Centre : Anchor::Upper;
  // Nothing below (above): a centre shift could be far from all of the slice's eigenvalues.
  if (s.lo.nu == 0) return s.hi.near ? Anchor::Centre : Anchor::Upper;
  if (s.hi.nu == n_) return s.lo.near ? Anchor::Centre : Anchor::Lower;
  if ((s.inner == Anchor::Upper && s.hi.near) || (s.inner == Anchor::Lower && s.lo.near))
    return Anchor::Centre;
  return s.inner;
}

template <class T>
void WindowSolver<T>::reserve_pool(index_t pairs) {
  pool_.x.resize(n_, std::max<index_t>(pairs, 1));
  pool_.used = 0;
}

template <class T>
void WindowSolver<T>::append_to_pool(const Block<T>& blk, const std::vector<PairMetrics>& m, index_t id) {
  for (index_t j = 0; j < blk.size(); ++j) {
    if (pool_.used == pool_.x.cols()) pool_.x.resize_cols(std::max<index_t>(2 * pool_.used, pool_.used + 16));
    std::copy(blk.x.col(j), blk.x.col(j) + n_, pool_.x.col(pool_.used));
    ++pool_.used;
    pool_.lambda.push_back(blk.lambda[j]);
    pool_.metrics.push_back(m[j]);
    pool_.slice.push_back(id);
  }
}

// Removes the flagged pool columns (keeps the column order of the survivors).
template <class T>
void WindowSolver<T>::compact_pool(const std::vector<char>& drop) {
  index_t w = 0;
  for (index_t q = 0; q < pool_.used; ++q) {
    if (drop[q]) continue;
    if (w != q) {
      std::copy(pool_.x.col(q), pool_.x.col(q) + n_, pool_.x.col(w));
      pool_.lambda[w] = pool_.lambda[q];
      pool_.metrics[w] = pool_.metrics[q];
      pool_.slice[w] = pool_.slice[q];
    }
    ++w;
  }
  pool_.used = w;
  pool_.lambda.resize(static_cast<std::size_t>(w));
  pool_.metrics.resize(static_cast<std::size_t>(w));
  pool_.slice.resize(static_cast<std::size_t>(w));
}

// A multiple eigenvalue among the pairs found inside the slice (two or more within copy_width(),
// not tried before): its copies sit at one theta, and a single-vector Krylov run at a shift next to
// it - where it dominates the operator - recovers the missing copies through rounding, while a run
// at a distant shift does not (multiplet_rerun_shift). Returns its mean, or NaN.
template <class T>
double WindowSolver<T>::multiplet_shift(const Block<T>& sel, const Slice& s, std::vector<double>& tried) const {
  std::vector<double> l;
  for (double x : sel.lambda)
    if (x >= s.lo.s && x <= s.hi.s) l.push_back(x);
  std::sort(l.begin(), l.end());
  double best = std::numeric_limits<double>::quiet_NaN();
  std::size_t best_size = 1;
  for (std::size_t i = 0; i < l.size();) {
    std::size_t j = i + 1;
    while (j < l.size() && l[j] - l[j - 1] <= copy_width(l[j], s)) ++j;
    const double mean = std::accumulate(l.begin() + static_cast<std::ptrdiff_t>(i),
                                        l.begin() + static_cast<std::ptrdiff_t>(j), 0.0) /
                        static_cast<double>(j - i);
    bool seen = false;
    for (double t : tried) seen = seen || std::abs(t - mean) <= copy_width(mean, s);
    if (j - i > best_size && !seen) {
      best_size = j - i;
      best = mean;
    }
    i = j;
  }
  return best;
}

// The shift of a multiplet's rerun: kMultipletOffset of the way from the multiplet (mean) to its
// nearest other found eigenvalue (or the slice end) on the side with the larger gap. There the
// multiplet dominates the operator ~1/kMultipletOffset times, so rounding supplies its missing
// copies; a shift right on it (1e-8 relative) also resolves the spread of a numerically multiple
// cluster (a null space: eigenvalues ~1e-14 scale apart) into distinct theta that must converge
// one by one - measured on yee-pec-box-1e4 smallest 10: 215 solves on the multiplet, 87 at 1%;
// exact multiplets (bench_slicing_fix_probe lap4, cluster_mid, mult) took +3..8% solves.
template <class T>
double WindowSolver<T>::multiplet_rerun_shift(double mean, const Block<T>& sel, const Slice& s) const {
  double gl = kInf, gr = kInf;
  for (double x : sel.lambda) {
    const double d = x - mean;
    if (std::abs(d) <= copy_width(mean, s)) continue;  // a copy
    if (d > 0) {
      gr = std::min(gr, d);
    } else {
      gl = std::min(gl, -d);
    }
  }
  if (!std::isfinite(gl) && std::isfinite(s.lo.s)) gl = mean - s.lo.s;
  if (!std::isfinite(gr) && std::isfinite(s.hi.s)) gr = s.hi.s - mean;
  const double gap = std::isfinite(gr) && (gr >= gl || !std::isfinite(gl)) ? gr : -gl;
  return std::isfinite(gap) ? mean + kMultipletOffset * gap : mean;
}

// Whether all eigenvalues of a partial cluster slice are numerically equal - then any `want` of
// them are a valid answer. The copies found (columns `copies` of sel, on the factorization of their
// run) tell how close eigenvalues here are once rounding decides about them: kEqualResolutions
// times factor_resolution(). They must lie within that width of their mean, and so must every other
// eigenvalue of the slice, by two counts at its ends. More than one eigenvalue per resolution leave
// no place for a cut, whatever their width: such a group is equal up to kDenseResolutions (the
// copies of an eigenvalue in a matrix whose entries were computed: 100 lay 46 roundoffs apart, 34
// resolutions of a factorization in 4 x 4 blocks). A cluster that the search for a cut has
// bracketed (s.proven) is judged again, with its own eigenvectors: the bracket ends at the
// resolution seen from elsewhere in the group, 2e-4 at 24 for eigenvalues at 0.001 that are
// resolved to 1e-16. A width relative to the scale of the spectrum would not do: 300 eigenvalues
// from 0.3 to 3.3 beside four of 1e9 lie within 1e-9 of it, and five arbitrary ones were returned
// for the five smallest (1.1.0). The two counts are made where the copies differ, too: they bound
// the search for the cut then (split_cluster).
template <class T>
ClusterCheck WindowSolver<T>::check_cluster(const Slice& s, const Block<T>& sel,
                                            const std::vector<index_t>& copies) {
  ClusterCheck c;
  c.centre = s.focus;
  double lo = kInf, hi = -kInf;
  if (!copies.empty()) {
    double sum = 0.0;
    for (index_t j : copies) {
      lo = std::min(lo, sel.lambda[j]);
      hi = std::max(hi, sel.lambda[j]);
      sum += sel.lambda[j];
    }
    c.centre = sum / static_cast<double>(copies.size());
    c.spread = hi - lo;
  }
  constexpr double kEps = std::numeric_limits<double>::epsilon();
  const auto resolution = [&] {
    PhaseScope phase(c_.clock, Phase::Certificate);
    const bool held =
        std::isfinite(c_.held.shift) && fac_.inertia().valid && !inexact_factor(fac_.options());
    const double r = factor_resolution<T>(pencil_, held ? &fac_ : nullptr,
                                          held ? c_.held.shift : c.centre, sel.x, copies);
    return r > 0.0 ? r : kEps * std::max(scale_, std::abs(c.centre));
  };
  double rho = resolution();
  // Rounding errors of the size u |shift| are those of a shift far from the group, not of the
  // group: measured again with a factorization beside it.
  if (!copies.empty() && kEps * std::abs(c_.held.shift - c.centre) > kFarShift * rho) {
    try {
      bool off = false;
      factorize_near(c_, fac_, c.centre, scale_, off, /*on_eigenvalue=*/true, rho);
      rho = std::min(rho, resolution());
    } catch (const Error& e) {
      if (e.code() != Error::Code::Singular) throw;
    }
  }
  const double most = kEqualWidth * std::max(scale_, std::abs(c.centre));
  c.width = std::min(kEqualResolutions * rho, most);
  const double dense =
      std::min(std::min(static_cast<double>(s.count()), kDenseResolutions) * rho, most);
  event(c_, "cluster_check",
        {{"centre", c.centre}, {"spread", c.spread}, {"resolution", rho}, {"width", c.width}});
  if (s.proven >= 0 && s.proven <= 2.0 * std::max(c.width, dense)) return {true, s.focus, s.proven};
  if (copies.empty()) return c;
  const auto all_within = [&](double width) {
    const CountPoint l = count_inside(c.centre - width, 0.5 * width);
    const CountPoint u = count_inside(c.centre + width, 0.5 * width);
    const double shown = std::max(c.centre - l.s, u.s - c.centre);  // a singular K moves a point
    c.equal = l.nu == s.lo.nu && u.nu == s.hi.nu && shown <= 2.0 * width;
    if (c.equal) c.width = shown;
    return c.equal;
  };
  if (c.spread <= c.width && all_within(c.width)) return c;
  if (dense > c.width && c.spread <= dense) {
    all_within(dense);
  } else if (c.spread > c.width) {
    // Just beside the pairs found, by a part of their spacing: a multiple of it would put the
    // counts, and with them a shift, on the next eigenvalue of an evenly spaced spectrum.
    const double d =
        std::max(c.width, kBesideSpacing * c.spread / static_cast<double>(copies.size() - 1));
    count_inside(lo - d, 0.5 * d);
    count_inside(hi + d, 0.5 * d);
  }
  return c;
}

// One slice: shift, Krylov run for exactly its count (or the copies wanted of a partial cluster),
// verification, certificate with deflated reruns. Pairs within an ambiguity margin delta outside
// the slice are kept too (an eigenvalue that close to a cut may be computed on the other side of
// it); deduplicate() resolves them. Returns false only for a partial cluster that turned out not
// to be numerically equal (*cluster then says what was seen, for split_cluster).
template <class T>
bool WindowSolver<T>::run_slice(const Slice& s, index_t id, ClusterCheck* cluster) {
  const SolverConfig& cfg = c_.cfg;
  const index_t count = s.count();
  const bool partial = s.want >= 0;
  double sigma = 0.0;
  bool detection_off = false;
  Which which = Which::LargestMagnitude;
  // A proven cluster: hardly farther than its eigenvalues can be placed, for those at focus.
  const double room =
      s.proven >= 0 ? kProvenRoom * s.proven : kShiftRoom * width_of(s);  // infinite: open slice
  if (partial) {  // a shift at the cluster's bracket: the cluster dominates, rounding brings out copies
    sigma = factorize_near(c_, fac_, s.focus, scale_, detection_off, /*on_eigenvalue=*/true, room);
  } else {
    switch (anchor_of(s)) {
      case Anchor::Centre:
        sigma = factorize_near(c_, fac_, centre_of(s), scale_, detection_off, false,
                               band_ >= 0 && s.hi.s == band_lo_ ? -room : room);
        break;
      case Anchor::Upper: {  // eigenvalues below the shift: theta < 0, most negative = nearest below
        const CountPoint p = s.hi.near ? gap_point(s.hi, +1.0, plus_inf()) : s.hi;
        sigma = factorize_anchor(p, detection_off);
        which = Which::SmallestAlgebraic;
        break;
      }
      case Anchor::Lower: {  // eigenvalues above the shift: theta > 0, largest = nearest above
        const CountPoint p = s.lo.near ? gap_point(s.lo, -1.0, minus_inf()) : s.lo;
        sigma = factorize_anchor(p, detection_off);
        which = Which::LargestAlgebraic;
        break;
      }
    }
  }
  if (static_cast<index_t>(reports_.size()) <= id) reports_.resize(static_cast<std::size_t>(id + 1));
  SliceReport& sr = reports_[static_cast<std::size_t>(id)];
  sr = SliceReport{};
  sr.lower = s.lo.s;
  sr.upper = s.hi.s;
  sr.sigma = sigma;
  sr.which = which_name(which);
  sr.count_inertia = count;

  const double d_lo = end_resolution(scale_, s.lo.s, width_of(s));
  const double d_hi = end_resolution(scale_, s.hi.s, width_of(s));
  // Next to an end of the slice, a residual of tol * scale may not say on which side of it the
  // eigenvalue lies (pairs_inside): such a pair is corrected until it does. to_end: the distance;
  // placing_tol: the backward error that is small against it, whatever diag(B).
  const auto to_end = [&](double l) {
    double d = kInf;
    if (s.lo.nu > 0) d = std::min(d, std::abs(l - s.lo.s));
    if (s.hi.nu < n_) d = std::min(d, std::abs(l - s.hi.s));
    return d;
  };
  const auto placing_tol = [&](double l) {
    return 0.5 * to_end(l) * least_diag_ / (kResidualReach * scale_ * n2b_);
  };
  const PairTolerance pair_tol = [&](double l) {
    return std::min(cfg.tol, s.cut ? kCloseTol : std::max(kCloseTol, placing_tol(l)));
  };
  // How far the pairs of the slice are from the accuracy that tells them apart: the largest ratio
  // of their error to it, over those that may need more than tol; 0: none does.
  const auto excess = [&](const Block<T>& blk) {
    double worst = 0.0;
    for (index_t j = 0; j < blk.size(); ++j) {
      const double l = blk.lambda[j];
      if (!std::isfinite(l) || l < s.lo.s - d_lo || l > s.hi.s + d_hi || in_band(l)) continue;
      const bool among_close = s.cut || s.whole;
      if (!among_close && placing_tol(l) >= cfg.tol) continue;
      const T *x = blk.x.col(j), *ax = blk.ax.col(j), *bx = blk.bx.col(j);
      worst = std::max(worst, reach_of(x, ax, bx, l) / std::max(0.5 * to_end(l), 1e-300));
      if (among_close)
        worst =
            std::max(worst, pair_metrics(ax, bx, x, n_, l, n2a_, n2b_).backward_error / kCloseTol);
    }
    return worst;
  };
  DefiniteRun<T> run;
  // The Krylov run converges in theta = 1 / (lambda - shift) and hardly sees components along the
  // eigenvectors of huge eigenvalues, whose theta is almost 0: 6e-8 of them passed at a scale of
  // 1.8e11, a residual of 1e4, and the Rayleigh-Ritz step on (A, B) then mixed eigenvalues of -2 to
  // -3 and lost one. One more application of K^-1 B removes them (purification). The factors are
  // still those of the run's shift.
  const auto purify = [&](double shift) {
    const double before = excess(run.all);
    if (!(before > 1.0)) {
      if (!partial && !inexact_factor(fac_.options()))
        polish(c_, fac_, pencil_, shift, diag_, 0.0, run.all, applies_);
      return;
    }
    const index_t m = run.all.size();
    Block<T> blk;
    double after = kInf;
    {
      PhaseScope phase(c_.clock, Phase::Verify);
      if (apply_inverse(shift, run.all.x, blk)) after = excess(blk);
    }
    event(c_, "purify",
          {{"slice", static_cast<std::int64_t>(id)},
           {"pairs", static_cast<std::int64_t>(m)},
           {"before", before},
           {"after", after},
           {"kept", after < before}});
    applies_ += m;
    if (after < before) run.all = std::move(blk);
  };
  if (s.cut || partial || plain_.in_doubt) run.max_restarts = kCutRestarts;
  Block<T> sel;
  std::vector<PairMetrics> metrics;
  // Accepted pairs of the slice, and those of them within delta of its ends. A pair above the
  // tolerance (loose) may be a combination of others: it is recomputed as a missing one is, and
  // returned (not accepted) only if that finds nothing better.
  index_t inside = 0, near_in = 0, near_out = 0, loose = 0;
  const auto accepted = [&](index_t j) {
    return metrics[static_cast<std::size_t>(j)].backward_error <= cfg.tol;
  };
  // Within delta outside the slice there may be other eigenvalues (copies next to a cut, small ones
  // where a few huge ones give the scale): a pair there is one of the slice's own only if its
  // residual, or the rounding of the count at that end, reaches as far as the end.
  const auto may_be_inside = [&](index_t j) {
    const double l = sel.lambda[static_cast<std::size_t>(j)];
    const double beyond = l < s.lo.s ? s.lo.s - l : l - s.hi.s;
    return beyond <= kCountRounding * std::max(scale_, std::abs(l)) ||
           beyond <= reach_of(sel.x.col(j), sel.ax.col(j), sel.bx.col(j), l);
  };
  const auto keep_pairs = [&](const std::vector<index_t>& keep) {
    std::vector<PairMetrics> mk;
    for (index_t j : keep) mk.push_back(metrics[static_cast<std::size_t>(j)]);
    sel = take_columns(sel, keep);
    metrics = std::move(mk);
  };
  auto select = [&]() {
    std::vector<index_t> idx;
    for (index_t j = 0; j < run.all.size(); ++j) {
      const double l = run.all.lambda[j];
      if (std::isfinite(l) && l >= s.lo.s - d_lo && l <= s.hi.s + d_hi && !in_band(l)) idx.push_back(j);
    }
    sel = take_columns(run.all, idx);
    verify_and_rescue(c_, fac_, pencil_, sel, metrics, n2a_, n2b_, pair_tol,
                      [&]() { refactorize_at(c_, fac_, sigma, detection_off); });
    // Drop ghosts (Ritz pairs that are no eigenpairs at all) and count.
    std::vector<index_t> keep;
    inside = near_in = near_out = loose = 0;
    for (index_t j = 0; j < sel.size(); ++j) {
      if (!(metrics[j].backward_error <= std::max(kTrustworthy, cfg.tol))) continue;  // ghost / NaN
      const double l = sel.lambda[j];
      if (l < s.lo.s - d_lo || l > s.hi.s + d_hi || in_band(l)) continue;  // moved away by the rescue
      keep.push_back(j);
      if (!accepted(j)) {
        ++loose;
        continue;
      }
      if (l >= s.lo.s && l <= s.hi.s) {
        ++inside;
        if (l < s.lo.s + d_lo || l > s.hi.s - d_hi) ++near_in;
      } else if (may_be_inside(j)) {
        ++near_out;
      }
    }
    keep_pairs(keep);
  };
  // Pairs still missing by the slice's count (partial cluster: by its want), up to the pairs
  // within delta of its ends. Loose copies are good enough to tell whether a cluster is one.
  bool one_cluster = !partial;
  auto missing = [&]() {
    return partial ? std::max<index_t>(0, s.want - inside - (one_cluster ? 0 : loose))
                   : count - inside - near_out;
  };
  // A shift beside the middle (centre_of) is nearer to an eigenvalue or two beyond one end than to
  // the last ones before the other.
  const bool beside = plain_.in_doubt && !partial && anchor_of(s) == Anchor::Centre;
  sr.nev = std::min(n_, s.required() + (beside ? 2 : 0));
  const DenseMatrix<T>* start = nullptr;
  index_t start_columns = 0;
  for (const auto& e : edge_runs_) {
    start_columns += e.start.cols();
    if ((e.dir < 0 ? s.hi.s : s.lo.s) == e.s) start = &e.start;
  }
  // Block width: the slice rule on the entries of this shift's factorization. As for nearest
  // targets, an automatic width beyond the reserved one is halved back to it without a warning.
  eigen_detail::ShiftInvertShape shape;
  shape.n = n_;
  shape.nev = sr.nev;
  shape.factor_entries = static_cast<double>(fac_.stats().factor_entries);
  shape.nnz_b = pencil_.b() ? static_cast<double>(pencil_.b()->nnz()) : 0.0;
  shape.complex_scalars = is_complex_v<T>;
  shape.hermitian_factors = fac_.stats().complex_form == ComplexForm::Hermitian;
  const index_t p_rule = slice_block_size_for(cfg, shape);
  const index_t p =
      fit_block_size<T>(c_, n_, sr.nev, 0, 4 * sr.nev + start_columns, p_rule,
                        cfg.block_size > 0 ? p_rule : std::min(p_rule, reserved_block_size(cfg)));
  if (id == 0) c_.rep.block_size = p;
  lanczos_run(c_, fac_, pencil_, sigma, which, sr.nev, p,
              static_cast<const DenseMatrix<T>*>(nullptr), run, 0, false, start);
  purify(sigma);
  select();
  // Certificate of the slice: deflated reruns while pairs are missing and the reruns find new
  // ones. A multiple eigenvalue among the found pairs gets its own shift (multiplet_shift).
  std::vector<double> tried;
  const auto complete = [&]() {
    int stalls = 0;
    const int max_rounds =
        static_cast<int>(std::min<index_t>(kMaxRerunRounds, missing() + kExtraRerunRounds));
    for (int round = 0; missing() > 0 && round < max_rounds && stalls < kStallRounds; ++round) {
      const index_t miss = missing();
      keep_converged(run, n2a_, n2b_, cfg.tol);
      const index_t nev_rerun = std::min<index_t>(n_ - run.all.size(), miss + 2);
      if (nev_rerun < 1) break;
      // For better copies only (none is missing) no more than what a slice usually takes.
      if (miss <= loose) run.max_restarts = kCutRestarts;
      const double m_sigma = multiplet_shift(sel, s, tried);
      event(c_, "slice_rerun",
            {{"slice", static_cast<std::int64_t>(id)},
             {"missing", static_cast<std::int64_t>(miss)},
             {"multiplet", m_sigma}});
      DenseMatrix<T> defl = run.all.x;
      const index_t d = defl.cols();
      const index_t p_rerun = fit_block_size<T>(c_, n_, nev_rerun, d, 3 * d + 4 * nev_rerun,
                                                rerun_block_size(cfg, p, miss));
      if (std::isfinite(m_sigma)) {
        tried.push_back(m_sigma);
        bool off = false;
        const double ms =
            factorize_near(c_, fac_, multiplet_rerun_shift(m_sigma, sel, s), scale_, off,
                           /*on_eigenvalue=*/true, room);
        lanczos_run(c_, fac_, pencil_, ms, Which::LargestMagnitude, nev_rerun, p_rerun, &defl, run);
        purify(ms);
      } else {
        refactorize_at(c_, fac_, sigma, detection_off);
        lanczos_run(c_, fac_, pencil_, sigma, which, nev_rerun, p_rerun, &defl, run);
        purify(sigma);
      }
      ++sr.reruns;
      select();
      stalls = missing() < miss ? 0 : stalls + 1;
    }
  };
  complete();
  const auto drop_loose = [&]() {
    if (missing() > 0 || loose == 0) return;
    std::vector<index_t> keep;
    for (index_t j = 0; j < sel.size(); ++j)
      if (accepted(j)) keep.push_back(j);
    keep_pairs(keep);
  };
  if (!partial) drop_loose();
  if (partial) {
    // Any `want` copies of a numerically equal cluster: verified by two counts, then trimmed.
    std::vector<index_t> in_cl;
    const auto copies = [&]() {
      in_cl.clear();
      for (index_t j = 0; j < sel.size(); ++j)
        if (sel.lambda[j] >= s.lo.s && sel.lambda[j] <= s.hi.s) in_cl.push_back(j);
    };
    copies();
    const ClusterCheck check = check_cluster(s, sel, in_cl);
    if (cluster) *cluster = check;
    if (check.equal && loose > 0) {
      one_cluster = true;
      complete();
      drop_loose();
      copies();
    }
    if (!check.equal || (s.proven < 0 && inside < s.want)) {
      restarts_ += run.restarts;
      applies_ += run.applies;
      return false;
    }
    if (inside >= s.want)
      warn(c_, "the target ends inside a cluster of " + std::to_string(count) +
                   " numerically equal eigenvalues " + fmt_exact(check.centre) + " +- " +
                   fmt_bound(check.width) + ": " + std::to_string(s.want) +
                   " of its copies are returned (a null space? see zero_filter_tol)");
    in_cl.resize(std::min(in_cl.size(), static_cast<std::size_t>(s.want)));
    keep_pairs(in_cl);
    inside = std::min(inside, s.want);
    near_in = near_out = 0;
  }
  sr.count_found = inside;
  sr.passed = partial ? inside == s.want : (inside - near_in <= count && count <= inside + near_out);
  sr.restarts = run.restarts;
  sr.op_applies = run.applies;
  restarts_ += run.restarts;
  applies_ += run.applies;
  event(c_, "slice", {{"slice", static_cast<std::int64_t>(id)}, {"lower", s.lo.s}, {"upper", s.hi.s}, {"sigma", sigma},
                      {"which", std::string(sr.which)}, {"count", static_cast<std::int64_t>(count)},
                      {"want", static_cast<std::int64_t>(s.want)}, {"found", static_cast<std::int64_t>(inside)},
                      {"passed", sr.passed}, {"reruns", static_cast<std::int64_t>(sr.reruns)},
                      {"restarts", static_cast<std::int64_t>(run.restarts)},
                      {"op_applies", static_cast<std::int64_t>(run.applies)}});
  if (!sr.passed)
    warn(c_, "slice [" + fmt(s.lo.s) + ", " + fmt(s.hi.s) + "]: inertia " + std::to_string(s.required()) +
                 " vs found " + std::to_string(inside));
  append_to_pool(sel, metrics, id);
  return true;
}

// Factorization at a slice end used as a one-sided shift: the count's own factorization when the
// object still holds it, else a refactorization with the same null-pivot setting; if that is
// flagged singular now (last-bit differences of the parallel factorization, or a point whose count
// was inferred), without detection: counts have placed the point between eigenvalues, a step away
// from it could cross some. Only an exactly singular K moves the shift.
template <class T>
double WindowSolver<T>::factorize_anchor(const CountPoint& p, bool& detection_off) {
  detection_off = p.detection_off;
  if (try_refactorize_at(c_, fac_, p.s, p.detection_off)) return p.s;
  if (!p.detection_off && try_refactorize_at(c_, fac_, p.s, true)) {
    detection_off = true;
    return p.s;
  }
  warn(c_, "one-sided shift " + fmt(p.s) + " refactorized as a near-singular shift");
  return factorize_near(c_, fac_, p.s, scale_, detection_off);
}

// Pairs from different slices with eigenvalues within 2 delta of each other may be the same
// eigenvector found twice (near a cut). Such a group is replaced by a B-orthonormal basis of its
// span (eigenvalues of the B-Gram matrix below 1e-4 of the largest: dependent copies) followed
// by Rayleigh-Ritz. Returns the number of pairs removed.
template <class T>
index_t WindowSolver<T>::deduplicate() {
  const index_t m = pool_.used;
  std::vector<index_t> order(static_cast<std::size_t>(m));
  std::iota(order.begin(), order.end(), index_t{0});
  std::stable_sort(order.begin(), order.end(), [&](index_t p, index_t q) { return pool_.lambda[p] < pool_.lambda[q]; });
  std::vector<char> drop(static_cast<std::size_t>(m), 0);
  index_t removed = 0;
  for (index_t i = 0; i < m;) {
    index_t j = i + 1;
    bool multi = false;  // members from more than one slice
    while (j < m) {
      const double l0 = pool_.lambda[order[j - 1]], l1 = pool_.lambda[order[j]];
      if (l1 - l0 > 2e-9 * std::max({scale_, std::abs(l0), std::abs(l1)})) break;
      for (index_t q = i; q < j && !multi; ++q) multi = pool_.slice[order[q]] != pool_.slice[order[j]];
      ++j;
    }
    if (multi) {
      const index_t g = j - i;
      Block<T> grp;
      grp.x.resize(n_, g);
      for (index_t q = 0; q < g; ++q) {
        std::copy(pool_.x.col(order[i + q]), pool_.x.col(order[i + q]) + n_, grp.x.col(q));
        grp.lambda.push_back(pool_.lambda[order[i + q]]);
      }
      recompute_products(pencil_.a(), pencil_.b(), grp);
      const index_t r = driver::rayleigh_ritz_definite(grp.x, grp.ax, grp.bx, grp.lambda, 1e-4);
      if (r < g) {
        const auto mr = block_metrics(grp, n2a_, n2b_);
        for (index_t q = 0; q < g; ++q) {
          const index_t col = order[i + q];
          if (q < r) {
            std::copy(grp.x.col(q), grp.x.col(q) + n_, pool_.x.col(col));
            pool_.lambda[col] = grp.lambda[q];
            pool_.metrics[col] = mr[q];
          } else {
            drop[col] = 1;
          }
        }
        removed += g - r;
      }
    }
    i = j;
  }
  if (removed > 0) compact_pool(drop);
  return removed;
}

// deduplicate() compares pairs whose eigenvalues agree. The vectors of different slices, and those
// that correct_at() replaced, are orthogonal only up to their errors, and a copy that has not
// converged lies anywhere.
template <class T>
bool WindowSolver<T>::make_independent(const std::vector<index_t>& pairs, double allowed,
                                       double& loss) {
  constexpr index_t kChunk = 32;
  std::vector<PairMetrics> metrics;
  for (index_t q : pairs) metrics.push_back(pool_.metrics[static_cast<std::size_t>(q)]);
  std::vector<index_t> order = by_accuracy(metrics);
  for (index_t& j : order) j = pairs[static_cast<std::size_t>(j)];
  const Orthonormality o = orthonormalize_b(pencil_.b(), pool_.x, order, allowed, kDependentPart);
  loss = o.left;
  if (!o.changed) return false;
  event(c_, "orthonormalize",
        {{"pairs", static_cast<std::int64_t>(pairs.size())},
         {"loss", o.loss},
         {"left", o.left},
         {"dropped", static_cast<std::int64_t>(o.dropped.size())}});
  ritz_vectors_b(pencil_.a(), pool_.x, kept_of(order, o.dropped));
  Block<T> blk;
  for (std::size_t first = 0; first < order.size(); first += kChunk) {
    const auto m = static_cast<index_t>(std::min<std::size_t>(kChunk, order.size() - first));
    blk.x.resize(n_, m);
    for (index_t j = 0; j < m; ++j) std::copy_n(pool_.x.col(order[first + j]), n_, blk.x.col(j));
    recompute_products(pencil_.a(), pencil_.b(), blk);
    for (index_t j = 0; j < m; ++j) {
      const T *x = blk.x.col(j), *ax = blk.ax.col(j), *bx = blk.bx.col(j);
      const auto q = static_cast<std::size_t>(order[first + static_cast<std::size_t>(j)]);
      pool_.lambda[q] = rayleigh_quotient(n_, x, ax, bx);
      pool_.metrics[q] = pair_metrics(ax, bx, x, n_, pool_.lambda[q], n2a_, n2b_);
    }
  }
  if (!o.dropped.empty()) {
    std::vector<char> drop(static_cast<std::size_t>(pool_.used), 0);
    for (index_t q : o.dropped) drop[static_cast<std::size_t>(q)] = 1;
    compact_pool(drop);
  }
  return true;
}

// ---- multi-process solves (DESIGN §3.9): slices on helper processes

template <class T>
int WindowSolver<T>::slice_helpers_usable() const {
  if (!c_.helpers || !c_.helpers->shared() || c_.helpers->options().helper_slices == Toggle::Off) return 0;
  int usable = 0;
  for (int h = 1; h <= c_.helpers->size(); ++h) usable += c_.helpers->usable(h) ? 1 : 0;
  return usable >= 2 ? usable : 0;
}

// One slice's predicted work (the slicing cost model: its factorization and pairs) must outweigh
// what a helper needs before it can start (its analysis and the messages).
template <class T>
bool WindowSolver<T>::helper_slices_pay(index_t c, std::string& why) const {
  if (c_.helpers->options().helper_slices != Toggle::Auto) return true;
  const index_t cc = std::max<index_t>(1, c);
  const double work = cost_.t_factor + static_cast<double>(cc) * cost_.per_pair(cc);
  const double prep = helper_preparation_s(mumps_input_size(pencil_, fac_.stats().complex_form),
                                           fac_.estimate(), 1);
  if (work >= prep) return true;
  why = "spectrum slices on the leader: too small for the helpers (a slice ~" + fmt(work) + " s, their preparation ~" +
        fmt(prep) + " s)";
  return false;
}

// A helper's slice: its factorization (the main analysis' in-core estimate - a helper analyses the
// same pivot order), MUMPS' analysis data (~15% of it) and its Krylov work of up to cmax pairs
// (slice_work_bytes, as the leader's own slice plan, solve() step 2).
template <class T>
double WindowSolver<T>::helper_slice_bytes(index_t cmax) const {
  return 1.15 * fac_.estimate().incore_mb * 1e6 + slice_work_bytes<T>(n_, cmax);
}

template <class T>
double WindowSolver<T>::main_factor_bytes() const {
  return fac_.inertia().valid ? fac_.stats().factor_mb_used * 1e6 : 0.0;
}

template <class T>
void WindowSolver<T>::parallel_note(const std::string& why) {
  auto& notes = c_.rep.parallel.notes;
  if (std::find(notes.begin(), notes.end(), why) == notes.end()) notes.push_back(why);
}

// Helpers that take slices, and the memory one helper's slice may take (helper_slice_bytes). As many
// helpers as such slices fit in what the budget leaves once the leader's main factors are released
// (it computes nothing while helpers work, and refactorizes if it must solve a slice itself) - at
// least two: one helper alone, on its socket's cores, would be slower than the leader on all of them.
// The fit is predicted before anything is sent (the helpers' copies of the problem:
// helper_footprint_bytes), and checked again once they have the problem (memory_in_use counts what
// they then hold); declined then, the helpers drop it and the leader keeps its factors. Each helper
// gets an equal share of what is left (share_bytes): its slices' Krylov bases need the room the
// leader's would have had (yee-pec-cube-32 [40, 400], slices of 104 and 167 pairs: with just
// need_bytes the helper halved its block width to 1 and missed 4 pairs).
template <class T>
int WindowSolver<T>::slice_helpers(double& need_bytes, double& share_bytes) {
  need_bytes = share_bytes = 0.0;
  if (slices_.size() < 2) return 0;
  if (plain_.in_doubt) return 0;  // the shifts depend on the plain run's values (centre_of)
  int usable = slice_helpers_usable();
  if (usable == 0) return 0;
  std::string why;
  if (!helper_slices_pay(c_target_, why)) {
    parallel_note(why);
    return 0;
  }
  Helpers& hp = *c_.helpers;
  const double need = helper_slice_bytes(c_max_);
  const double main = main_factor_bytes();
  auto fit_note = [&](int take, int of, double avail, const char* how) {
    parallel_note("spectrum slices: " + std::to_string(take) + " of " + std::to_string(of) +
                  " helper(s) used - a helper's slice needs " + fmt(need / 1e6) + " MB, the budget leaves " +
                  fmt(std::max(avail, 0.0) / 1e6) + " MB" + how);
  };
  {
    const double avail = 0.9 * (budget_left(c_) + main - usable * helper_footprint_bytes(pencil_));
    if (slice_helpers_fitting(avail, need, usable) == 0) {
      fit_note(0, usable, avail, " (predicted; nothing sent)");
      return 0;
    }
  }
  {
    PhaseScope phase(c_.clock, Phase::Iterate);
    hp.prepare(c_);  // the helpers get the problem now (the leader waits)
  }
  usable = slice_helpers_usable();
  double avail = 0.9 * (budget_left(c_) + main);  // charged with what the helpers now hold
  int take = slice_helpers_fitting(avail, need, usable);
  if (take > 0 && fac_.inertia().valid && fac_.release_factors()) {
    c_.held = FactorHeld{};
    avail = 0.9 * budget_left(c_);
    take = slice_helpers_fitting(avail, need, take);
  }
  if (take < usable) fit_note(take, usable, avail, "");
  if (take == 0) {
    PhaseScope phase(c_.clock, Phase::Iterate);
    hp.drop(c_, "slices on the leader");
    return 0;
  }
  need_bytes = need;
  share_bytes = avail / take;
  return take;
}

template <class T>
SliceTask WindowSolver<T>::task_of(std::size_t i, double need_bytes, double share_bytes) const {
  const Slice& s = slices_[i];
  SliceTask t;
  t.id = static_cast<index_t>(i);
  t.lo_s = s.lo.s;
  t.lo_nu = s.lo.nu;
  t.lo_off = s.lo.detection_off;
  t.lo_near = s.lo.near;
  t.hi_s = s.hi.s;
  t.hi_nu = s.hi.nu;
  t.hi_off = s.hi.detection_off;
  t.hi_near = s.hi.near;
  t.want = s.want;
  t.focus = s.focus;
  t.band = band_;
  t.band_lo = band_lo_;
  t.band_hi = band_hi_;
  // MUMPS' working memory: the share less the slice's Krylov work, at least the factorization's need.
  const double krylov = slice_work_bytes<T>(n_, c_max_);
  t.cap_mb = std::max(need_bytes - krylov, share_bytes - krylov) / 1e6;
  const double cap = fac_.options().max_memory_mb;
  if (cap > 0) t.cap_mb = std::min(t.cap_mb, cap);
  t.budget_gb = std::max(need_bytes, share_bytes) / 1073741824.0;  // beside what the helper holds
  return t;
}

template <class T>
void WindowSolver<T>::merge_remote(std::size_t i, int h, SliceReply<T>& r) {
  if (reports_.size() <= i) reports_.resize(i + 1);
  reports_[i] = r.report;
  Block<T> blk;
  blk.lambda = r.lambda;
  blk.x = std::move(r.x);
  append_to_pool(blk, r.metrics, static_cast<index_t>(i));
  restarts_ += r.restarts;
  applies_ += r.applies;
  if (i == 0 && r.block_size > 0) c_.rep.block_size = r.block_size;
  for (const std::string& w : r.warnings) warn(c_, "helper " + std::to_string(h) + ": " + w);
  ++c_.rep.parallel.helper_slices;
  event(c_, "helper_slice", {{"helper", static_cast<std::int64_t>(h)}, {"slice", static_cast<std::int64_t>(i)},
                             {"found", static_cast<std::int64_t>(r.report.count_found)}, {"passed", r.report.passed},
                             {"seconds", r.seconds}, {"helper_rss_mb", r.rss_bytes / 1e6}});
}

// The helpers - one per socket, each on its socket's cores - solve the slices, as many at once as
// slice_helpers() allows, each getting the next slice when it is done; the leader, whose threads
// span every socket, only waits meanwhile (charged to Iterate): nothing runs on oversubscribed
// cores. A helper that fails is not used again and its slice, like a helper's partial cluster that
// is not numerically equal (the leader finds the same and cuts it, as the single-process path
// would), is solved by the leader once the helpers are done. Without two helpers for it the leader
// solves every slice itself. The pool keeps every pair with its slice id, so deduplicate() and the
// certificate see what the single-process path sees.
template <class T>
template <class Here>
void WindowSolver<T>::solve_slices(Here& solve_here) {
  double need = 0.0, share = 0.0;
  const int take = slice_helpers(need, share);
  auto* hp = dynamic_cast<HelpersOf<T>*>(c_.helpers);
  if (take == 0 || hp == nullptr) {
    const std::size_t planned =
        slices_.size();  // solve_here() may add slices, which it solves itself
    for (std::size_t i = 0; i < planned; ++i) solve_here(i);
    return;
  }
  std::deque<std::size_t> queue;
  for (std::size_t i = 0; i < slices_.size(); ++i) queue.push_back(i);
  std::vector<std::ptrdiff_t> on_helper(static_cast<std::size_t>(hp->size()) + 1, -1);
  std::vector<std::size_t> leader;  // slices left to the leader
  int handed = 0;
  auto active = [&]() {
    int k = 0;
    for (std::ptrdiff_t v : on_helper) k += v >= 0 ? 1 : 0;
    return k;
  };
  auto hand_out = [&]() {
    for (int h = 1; h <= hp->size() && !queue.empty() && active() < take; ++h) {
      if (!hp->usable(h) || on_helper[static_cast<std::size_t>(h)] >= 0) continue;
      const std::size_t i = queue.front();
      queue.pop_front();
      hp->post_slice(c_, h, task_of(i, need, share));
      on_helper[static_cast<std::size_t>(h)] = static_cast<std::ptrdiff_t>(i);
      ++handed;
    }
  };
  hand_out();
  while (active() > 0) {
    SliceReply<T> r;
    int h = 0;
    {
      PhaseScope phase(c_.clock, Phase::Iterate);
      h = hp->wait_slice(c_, r);
    }
    const auto i = static_cast<std::size_t>(on_helper[static_cast<std::size_t>(h)]);
    on_helper[static_cast<std::size_t>(h)] = -1;
    if (!r.error.ok) {
      const std::string why = std::string(to_string(r.error.code)) + ": " + r.error.what;
      hp->abandon(h, "slice failed: " + why);
      ++c_.rep.parallel.fallbacks;
      warn(c_, "multi-process solve: helper " + std::to_string(h) + " could not solve slice [" + fmt(slices_[i].lo.s) +
                   ", " + fmt(slices_[i].hi.s) + "] (" + why + "); the leader solves it");
      leader.push_back(i);
    } else if (!r.completed) {
      leader.push_back(i);  // a partial cluster that is not numerically equal
    } else {
      merge_remote(i, h, r);
    }
    hand_out();
  }
  // The helpers' batch is done: they drop the problem and their last factors before the leader
  // solves what is left (or goes on), which then has the budget hs::solve would have.
  {
    PhaseScope phase(c_.clock, Phase::Iterate);
    hp->drop(c_, "helper slices done");
  }
  // Slices no helper could take (all failed) and those handed back.
  leader.insert(leader.end(), queue.begin(), queue.end());
  for (std::size_t i : leader) solve_here(i);
  event(c_, "slices_parallel", {{"slices", static_cast<std::int64_t>(slices_.size())},
                                {"on_helpers", static_cast<std::int64_t>(handed)},
                                {"on_leader", static_cast<std::int64_t>(leader.size())},
                                {"helpers", static_cast<std::int64_t>(take)}, {"need_mb", need / 1e6},
                                {"share_mb", share / 1e6}});
}

template <class T>
SliceReply<T> WindowSolver<T>::run_remote(const SliceTask& t) {
  band_ = t.band;
  band_lo_ = t.band_lo;
  band_hi_ = t.band_hi;
  const Slice s{{t.lo_s, t.lo_nu, t.lo_off, t.lo_near}, {t.hi_s, t.hi_nu, t.hi_off, t.hi_near}, t.want, t.focus};
  // The slice's ends are certified counts (the leader's): gap_point and the anchors use them.
  if (std::isfinite(s.lo.s)) remember(s.lo);
  if (std::isfinite(s.hi.s)) remember(s.hi);
  c_max_ = std::max<index_t>(c_max_, s.count());
  reserve_pool(s.count() + 12);
  const std::size_t warned = c_.rep.warnings.size();
  SliceReply<T> r;
  r.completed = run_slice(s, t.id);
  if (r.completed) {
    r.report = reports_[static_cast<std::size_t>(t.id)];
    r.lambda.assign(pool_.lambda.begin(), pool_.lambda.begin() + pool_.used);
    r.metrics.assign(pool_.metrics.begin(), pool_.metrics.begin() + pool_.used);
    pool_.x.resize_cols(pool_.used);
    r.x = std::move(pool_.x);
  }
  r.restarts = restarts_;
  r.applies = applies_;
  r.block_size = c_.rep.block_size;
  r.warnings.assign(c_.rep.warnings.begin() + static_cast<std::ptrdiff_t>(warned), c_.rep.warnings.end());
  return r;
}

// ---- nearest target beside the zero band

/// Eigenvalues in [lo, hi] outside the band [neg, pos].
index_t outside_band(const CountPoint& lo, const CountPoint& hi, const CountPoint& neg,
                     const CountPoint& pos) {
  const CountPoint& bl = lo.s > neg.s ? lo : neg;
  const CountPoint& bh = hi.s < pos.s ? hi : pos;
  return hi.nu - lo.nu - (bh.s > bl.s ? bh.nu - bl.nu : 0);
}

// Ritz values and vectors of the eigenvalues beyond an edge of the band (dir = -1: below it, +1:
// above), from a short run on the factorization the edge's count left. In exact arithmetic the j-th
// nearest Ritz value beyond the edge is no nearer than the j-th nearest eigenvalue. The null space
// lies on the other side of theta = 0: it costs the run basis vectors - rounding brings in copy
// after copy - but cannot pass for an eigenvalue beyond the edge. The shift is too close to it for
// accurate pairs, so the run ends early and the slice's own run, whose shift is at its far end,
// starts from these vectors.
template <class T>
void WindowSolver<T>::edge_run(const CountPoint& edge, double dir, index_t beyond) {
  const index_t k = c_.cfg.target.k;
  const index_t nev = std::min(k <= c_target_ ? k : std::min(kEdgeRunPairs, c_target_), beyond);
  if (nev < 1 || c_.held.shift != edge.s || inexact_factor(fac_.options())) return;
  const index_t p = fit_block_size<T>(c_, n_, nev, 0, 2 * nev, block_size_for(c_.cfg, nev));
  HermitianEigResult<T> res;
  EdgeRun<T> run;
  run.s = edge.s;
  run.dir = dir;
  std::string why;
  try {
    res = rough_run(c_, fac_, pencil_, edge.s,
                    dir < 0 ? Which::SmallestAlgebraic : Which::LargestAlgebraic, nev, p,
                    kEdgeRunTol, kEdgeRunRestarts);
    PhaseScope phase(c_.clock, Phase::Iterate);
    run.start = start_block(res.vectors, nev, std::min(p, nev), c_.cfg.seed, kStartNoise);
  } catch (const Error& e) {
    why = e.what();
  } catch (const std::bad_alloc&) {
    why = "allocation failure (std::bad_alloc)";
  }
  if (!why.empty()) {  // only a help: the search does without
    event(c_, "edge_run",
          {{"edge", edge.s}, {"nev", static_cast<std::int64_t>(nev)}, {"failed", why}});
    return;
  }
  restarts_ += res.restarts;
  applies_ += res.op_applies;
  for (double th : res.ritz_all)
    if (dir * th > 0) run.ritz.push_back(edge.s + 1.0 / th);
  std::sort(run.ritz.begin(), run.ritz.end(),
            [&](double x, double y) { return dir * x < dir * y; });
  // With fewer pairs than k asked for, the Ritz values behind them are far too large to stand for
  // the k-th: the power law of first_radius does better.
  const index_t keep = nev < k ? nev : beyond;
  if (static_cast<index_t>(run.ritz.size()) > keep) run.ritz.resize(static_cast<std::size_t>(keep));
  event(c_, "edge_run",
        {{"edge", edge.s},
         {"nev", static_cast<std::int64_t>(nev)},
         {"nconv", static_cast<std::int64_t>(res.nconv)},
         {"ritz", static_cast<std::int64_t>(run.ritz.size())},
         {"block_size", static_cast<std::int64_t>(p)},
         {"restarts", static_cast<std::int64_t>(res.restarts)},
         {"op_applies", static_cast<std::int64_t>(res.op_applies)}});
  edge_runs_.push_back(std::move(run));
}

// The search of radius_search.hpp on this problem's counts. Hints come from the plain run or from
// the edges' runs, whichever puts its k-th nearer; never from both, which would list an eigenvalue
// twice. More hints on a side of the band than the counts leave eigenvalues there are copies of the
// null space.
template <class T>
std::pair<CountPoint, CountPoint> WindowSolver<T>::nearest_ends(const CountPoint& neg,
                                                                const CountPoint& pos) {
  const double sigma = c_.cfg.target.sigma;
  RadiusProblem p;
  p.k = c_.cfg.target.k;
  p.total = neg.nu + (n_ - pos.nu);
  // The disk reaches past the band on both sides of zero (also where the band is only {0}).
  p.least = std::max({std::abs(sigma) + 2.0 * band_, 4.0 * band_, 1e-12 * scale_, 4.0 * neg.s,
                      -4.0 * neg.s, 4.0 * pos.s, -4.0 * pos.s});
  p.reach = std::abs(sigma) + scale_;  // scale_ is an estimate: may be too small or too large
  const double sides = neg.nu > 0 && pos.nu < n_ ? 2.0 : 1.0;  // factorizations per radius
  p.slack = std::max(1.0, sides * cost_.t_factor /
                              std::max(cost_.marginal_pair(std::min(p.k, c_target_)), 1e-300));
  const auto want = static_cast<std::size_t>(std::min(p.k, p.total));
  auto distances = [&](const std::vector<double>& ritz) {
    std::vector<double> below, above;
    for (double l : ritz)
      if (std::isfinite(l) && (l <= neg.s || l >= pos.s))
        (l <= neg.s ? below : above).push_back(std::abs(l - sigma));
    std::sort(below.begin(), below.end());
    std::sort(above.begin(), above.end());
    below.resize(std::min(below.size(), static_cast<std::size_t>(neg.nu)));
    above.resize(std::min(above.size(), static_cast<std::size_t>(n_ - pos.nu)));
    below.insert(below.end(), above.begin(), above.end());
    std::sort(below.begin(), below.end());
    return below;
  };
  std::vector<double> edge_ritz;
  for (const auto& e : edge_runs_) edge_ritz.insert(edge_ritz.end(), e.ritz.begin(), e.ritz.end());
  p.hints = distances(edge_ritz);
  std::vector<double> plain = distances(plain_.ritz);
  auto kth = [&](const std::vector<double>& d) {
    return want > 0 && d.size() >= want ? d[want - 1] : kInf;
  };
  if (kth(plain) < kth(p.hints) || (!(kth(p.hints) < kInf) && plain.size() > p.hints.size()))
    p.hints = std::move(plain);
  struct Ends {
    double r;
    CountPoint lo, hi;
  };
  std::vector<Ends> tried;
  auto ends = [&](double r) -> const Ends& {
    for (const Ends& e : tried)
      if (e.r == r) return e;
    // The upper end last: its factorization is the one held afterwards and can serve as a shift.
    const CountPoint lo = count_or_infer(sigma - r, -1.0);
    tried.push_back({r, lo, count_or_infer(sigma + r, +1.0)});
    return tried.back();
  };
  const RadiusChoice c = search_radius(p, [&](double r) {
    const Ends& e = ends(r);
    return outside_band(e.lo, e.hi, neg, pos);
  });
  event(c_, "radius_search",
        {{"r", c.r},
         {"inside", static_cast<std::int64_t>(c.inside)},
         {"outside_band", static_cast<std::int64_t>(p.total)},
         {"hints", static_cast<std::int64_t>(p.hints.size())},
         {"first", first_radius(p)},
         {"radii", static_cast<std::int64_t>(c.radii)},
         {"slack", p.slack}});
  const Ends& e = ends(c.r);
  return {e.lo, e.hi};
}

// Without a band every eigenvalue counts, and the pairs of the plain run are the hints: their
// values are roughly right even where their residuals prove nothing. The ends lie mid-way between
// two of them or a little beyond the k-th, at a distance that says nothing about the scale of the
// spectrum: they are counted where they are.
template <class T>
std::pair<CountPoint, CountPoint> WindowSolver<T>::nearest_ends() {
  const double sigma = c_.cfg.target.sigma;
  if (plain_.has_window()) {
    const double step = kEndFraction * (plain_.upper - plain_.lower);
    const CountPoint lo = count(plain_.lower, -1.0, step, true);
    return {lo, count(plain_.upper, +1.0, step, true)};
  }
  RadiusProblem p;
  p.k = c_.cfg.target.k;
  p.total = n_;
  p.least =
      std::max({1e-12 * std::abs(sigma), std::numeric_limits<double>::epsilon() * scale_, 1e-300});
  p.reach = std::abs(sigma) + scale_;
  p.slack = std::max(
      1.0, 2.0 * cost_.t_factor / std::max(cost_.marginal_pair(std::min(p.k, c_target_)), 1e-300));
  const std::vector<double>& hints =
      static_cast<index_t>(plain_.computed.size()) >= p.k ? plain_.computed : plain_.ritz;
  for (double l : hints)
    if (std::isfinite(l)) p.hints.push_back(std::abs(l - sigma));
  std::vector<std::pair<double, std::pair<CountPoint, CountPoint>>> tried;
  const auto ends = [&](double r) {
    for (const auto& e : tried)
      if (e.first == r) return e.second;
    const double step = kEndFraction * r;
    const CountPoint lo = count_or_infer(sigma - r, -1.0, step, true);
    tried.push_back({r, {lo, count_or_infer(sigma + r, +1.0, step, true)}});
    return tried.back().second;
  };
  const RadiusChoice c = search_radius(p, [&](double r) {
    const auto [lo, hi] = ends(r);
    return hi.nu - lo.nu;
  });
  event(c_, "radius_search",
        {{"r", c.r},
         {"inside", static_cast<std::int64_t>(c.inside)},
         {"hints", static_cast<std::int64_t>(p.hints.size())},
         {"first", first_radius(p)},
         {"radii", static_cast<std::int64_t>(c.radii)},
         {"slack", p.slack}});
  return ends(c.r);
}

template <class T>
void WindowSolver<T>::note_search(bool agreed, const std::vector<Window>& windows,
                                  const std::vector<double>& lambda) {
  c_.search.complete = agreed;
  if (!agreed) return;
  for (const Window& w : windows)
    c_.search.windows.push_back({{w.lo.s, w.hi.s, w.count()}, w.want >= 0});
  claim_windows(windows, lambda);
}

template <class T>
Solution<T> WindowSolver<T>::solve() {
  const SolverConfig& cfg = c_.cfg;
  SolveReport& rep = c_.rep;
  const Target& t = cfg.target;
  const TargetMode mode = t.mode;
  band_ = cfg.zero_filter_tol >= 0 ? cfg.zero_filter_tol * scale_ : -1.0;
  band_lo_ = -band_;
  band_hi_ = band_;
  if (mode != TargetMode::Interval && t.k > n_)
    HS_THROW(InvalidInput, "target.k = " << t.k << " exceeds the matrix order " << n_);

  // Slice size: the cost model's optimum (or the user's), capped below by the memory budget.
  c_target_ = cfg.slice_size > 0 ? cfg.slice_size : cost_.best_slice();
  c_max_ = cfg.slice_size > 0 ? cfg.slice_size : c_target_ + c_target_ / 4;
  event(c_, "slicing_model", {{"t_factor_s", cost_.t_factor}, {"t_solve_s", cost_.t_solve},
                              {"slice_target", static_cast<std::int64_t>(c_target_)},
                              {"slice_max", static_cast<std::int64_t>(c_max_)}});

  // ---- 1. Target windows with exact counts at their ends. The zero band (|lambda| <= band) is
  //         cut out between two counted points, so filtering and counting agree exactly.
  std::vector<Window> windows;
  std::pair<bool, bool> beyond{false, false};  // nearest: eigenvalues below, above the window
  bool certain = true;                         // the counts at the ends of the windows (check_ends)
  const index_t k = t.k;
  bool short_warned = false;  // "fewer eigenvalues than k" already explained
  std::string inferred_note;  // nearest: window ends without a factorization of their own
  bool widened = false;       // the zero band is wider than asked for: K is singular across that
  std::string band_doubt;     // ... and leaves out eigenvalues that are not zero
  // A one-ended target has no window beyond an edge with nothing there; the others claim that too.
  const bool two_sided = mode == TargetMode::Interval || mode == TargetMode::Nearest;
  // at_edge(p, dir): called right after each edge is counted; the eigenvalues in direction dir of p
  // lie outside the band.
  auto band_edges = [&](const std::function<void(const CountPoint&, double)>& at_edge = nullptr) {
    // Where K is singular an edge moves into the band, by a tenth of its half-width at most: a band
    // thinner than the usual step (few huge eigenvalues raise the scale) must not turn inside out.
    // One that crosses zero moves out of the band instead, which must hold the zeros.
    const double max_step = band_ > 0 ? band_ : kInf;
    const auto edge = [&](double side) {
      const CountPoint p = count(side * band_, -side, max_step);
      return band_ > 0 && side * p.s <= 0 ? count(side * band_, side, max_step) : p;
    };
    CountPoint pos = edge(+1.0);
    if (two_sided || pos.nu < n_) keep_factors(pos);
    if (at_edge && pos.s >= 0) at_edge(pos, +1.0);
    CountPoint neg = edge(-1.0);
    if (two_sided || neg.nu > 0) keep_factors(neg);
    if (neg.s > pos.s) {
      // The band is {0} and K(0) singular: the two points enclose what no count can tell from zero.
      std::swap(neg, pos);
      if (at_edge) at_edge(pos, +1.0);
    } else if (at_edge) {
      at_edge(neg, -1.0);
    }
    if (neg.s < -band_ || pos.s > band_) {
      widened = true;
      warn(c_, "A - sigma B is singular across the zero band |lambda| <= " + fmt(band_) +
                   ": the band is widened to (" + fmt(neg.s) + ", " + fmt(pos.s) + ")");
      // Its width follows the scale of the spectrum. Where a few huge eigenvalues give the scale,
      // others lie in it that are not zero: counts next to what the factorization resolves tell.
      // The resolution is an average over the zeros; one of them may lie at the rounding of the
      // counts.
      const index_t dropped = pos.nu - neg.nu;
      const double zero =
          std::max({band_, kCountRounding * scale_, kEqualResolutions * zero_resolution(pos)});
      CountPoint below = neg, above = pos;
      try {
        if (-zero > neg.s) below = count_inside(-zero, -0.5 * zero);
        if (zero < pos.s) above = count_inside(zero, 0.5 * zero);
      } catch (const Error& e) {  // singular there, too: nothing tells them from zero
        if (e.code() != Error::Code::Singular) throw;
        below = neg, above = pos;
      }
      const index_t zeros = above.nu - below.nu;
      event(c_, "zero_band_widened",
            {{"lower", neg.s},
             {"upper", pos.s},
             {"excluded", static_cast<std::int64_t>(dropped)},
             {"zero_lower", below.s},
             {"zero_upper", above.s},
             {"zeros", static_cast<std::int64_t>(zeros)}});
      if (zeros < dropped)
        band_doubt = "the zero band, widened to (" + fmt(neg.s) + ", " + fmt(pos.s) +
                     "), leaves out " + std::to_string(dropped) + " eigenvalues, of which only " +
                     std::to_string(zeros) + " lie in (" + fmt(below.s) + ", " + fmt(above.s) +
                     "): the others are not zero (set zero_filter_tol to a width that separates " +
                     "them, or a negative one to keep them all)";
    }
    band_lo_ = neg.s;
    band_hi_ = pos.s;
    c_.evidence.band = ZeroBand{neg.s, pos.s};
    rep.zero_modes_filtered = pos.nu - neg.nu;
    return std::make_pair(neg, pos);
  };
  if (mode == TargetMode::Interval) {
    // An end on an eigenvalue moves outward by a tenth of this at first: no farther than a small
    // part of the interval, where a few huge eigenvalues make the usual step longer than that.
    const double max_step =
        by_scale_ ? kInf : std::max(kEndFraction * (t.upper - t.lower), 10.0 * kEndFloor * scale_);
    const CountPoint lo = count(beyond_error(t.lower, -1.0), -1.0, max_step);
    keep_factors(lo);
    const CountPoint hi = count(beyond_error(t.upper, +1.0), +1.0, max_step);
    keep_factors(hi);
    if (band_ >= 0 && lo.s < band_ && hi.s > -band_) {
      const auto [neg, pos] = band_edges();
      if (lo.s < neg.s) windows.push_back({lo, neg});
      if (hi.s > pos.s) windows.push_back({pos, hi});
      rep.zero_modes_filtered = std::min(pos.nu, hi.nu) - std::max(neg.nu, lo.nu);
    } else {
      windows.push_back({lo, hi});
    }
    rep.certificate.lower = lo.s;
    rep.certificate.upper = hi.s;
  } else if (mode == TargetMode::Nearest) {
    // The k nearest sigma outside the band lie in [sigma - r, sigma + r] once that disk holds k
    // eigenvalues outside the band. The factorizations at its edges serve a short run each, unless
    // the plain run found k pairs.
    CountPoint lo, hi;
    index_t tot = 0;
    // A plain run in doubt has shown that its window is clear of the band (else:
    // BandHandOver::taken).
    if (plain_.in_doubt) std::tie(lo, hi) = nearest_ends();
    if (plain_.in_doubt && (band_ < 0 || lo.s > band_ || hi.s < -band_)) {
      tot = hi.nu - lo.nu;
      windows.push_back({lo, hi});
    } else {
      const auto [neg, pos] = band_edges([&](const CountPoint& p, double dir) {
        const auto outside = std::count_if(
            plain_.computed.begin(), plain_.computed.end(),
            [&](double l) { return std::isfinite(l) && std::abs(l) >= std::abs(p.s); });
        if (outside < k) edge_run(p, dir, dir < 0 ? p.nu : n_ - p.nu);
      });
      std::tie(lo, hi) = nearest_ends(neg, pos);
      tot = outside_band(lo, hi, neg, pos);
      if (lo.s < neg.s) windows.push_back({lo, hi.s < neg.s ? hi : neg});
      if (hi.s > pos.s) windows.push_back({lo.s > pos.s ? lo : pos, hi});
      if (windows.empty())
        HS_THROW(Internal, "windowed nearest: the disk lies inside the zero band");
      rep.zero_modes_filtered = tot >= 0 ? (hi.nu - lo.nu) - tot : 0;
    }
    rep.certificate.lower = lo.s;
    rep.certificate.upper = hi.s;
    beyond = {lo.nu > 0, hi.nu < n_};
    for (const CountPoint* p : {&lo, &hi})
      if (p->inferred)
        inferred_note += "; nu(" + fmt(p->s) + ") = " + std::to_string(p->nu) +
                         " follows from equal counts around it";
    if (tot < k) {
      warn(c_, "only " + std::to_string(tot) + " eigenvalues lie " +
                   (band_ >= 0 ? "outside the zero band" : "in the window") +
                   " (k = " + std::to_string(k) + ")");
      short_warned = true;
    }
  } else {
    // Smallest: window (-inf, U] with nu(U) >= k; largest: [L, +inf) with n - nu(L) >= k. The
    // search stops refining once the extra pairs cost less than another count (slack). When the
    // k-th eigenvalue belongs to a cluster that counts cannot split, the window takes the whole
    // cluster - or, for a large cluster of numerically equal eigenvalues, a partial cluster
    // window that asks only for the copies still needed (any of them is a valid answer).
    const bool smallest = mode == TargetMode::Smallest;
    const index_t slack = cut_slack();
    CountPoint a = minus_inf(), b = plus_inf();
    index_t need = k;
    if (band_ >= 0) {
      const auto [neg, pos] = band_edges();
      if (smallest) {
        if (neg.nu >= k) {
          b = neg;
        } else {  // all eigenvalues below the band, the rest from above it
          if (neg.nu > 0) windows.push_back({minus_inf(), neg});
          a = pos;
          need = k - neg.nu;
          band_ends_ = {neg, pos};
        }
      } else {
        const index_t above = n_ - pos.nu;
        if (above >= k) {
          a = pos;
        } else {
          if (above > 0) windows.push_back({pos, plus_inf()});
          b = neg;
          need = k - above;
          band_ends_ = {neg, pos};
        }
      }
      if (need > b.nu - a.nu) {
        warn(c_, "only " + std::to_string(b.nu - a.nu + k - need) + " eigenvalues lie outside the zero band");
        short_warned = true;
        need = b.nu - a.nu;
      }
    }
    if (need > 0 && smallest) {
      const index_t g_lo = a.nu + need;
      const index_t g_hi = std::min(g_lo + slack, std::max(g_lo, b.nu - 1));
      Search r = Search::at(b);
      if (!(std::isfinite(b.s) && b.nu <= g_lo + slack))
        r = find_count(a, b, g_lo, std::min(g_lo + slack / 2, g_hi), g_hi,
                       std::isfinite(a.s) ? a.s : (est_.valid ? est_.lo1 : 0.0), Side::Above);
      for (const Window& w : end_windows(a, b, r, need)) windows.push_back(w);
    } else if (need > 0) {
      const index_t g_hi = b.nu - need;  // nu(L) <= n - need
      const index_t g_lo = std::max(g_hi - slack, std::min(g_hi, a.nu + 1));
      Search r = Search::at(a);
      if (!(std::isfinite(a.s) && a.nu >= g_hi - slack))
        r = find_count(a, b, g_lo, std::max(g_hi - slack / 2, g_lo), g_hi,
                       std::isfinite(b.s) ? b.s : (est_.valid ? est_.hi1 : 0.0), Side::Below);
      for (const Window& w : end_windows(a, b, r, need)) windows.push_back(w);
    }
    // A window from -inf up to the band (or from the band to +inf) would put a one-sided shift
    // next to the zero cluster; close it at a point beyond the end of the spectrum instead.
    for (auto& w : windows) {
      if (!std::isfinite(w.lo.s) && w.hi.s == band_lo_)
        w.lo = find_count(minus_inf(), w.hi, 0, 0, 0, est_.valid ? est_.lo1 : w.hi.s, Side::Below).p;
      if (!std::isfinite(w.hi.s) && w.lo.s == band_hi_)
        w.hi = find_count(w.lo, plus_inf(), n_, n_, n_, est_.valid ? est_.hi1 : w.lo.s, Side::Above).p;
    }
  }
  index_t total = 0, required = 0;
  auto tally_windows = [&]() {
    std::sort(windows.begin(), windows.end(),
              [](const Window& p, const Window& q) { return p.lo.s < q.lo.s; });
    total = required = 0;
    for (const auto& w : windows) {
      total += w.count();
      required += w.required();
    }
  };
  tally_windows();
  const index_t planned = required;
  certain = check_ends(windows);
  tally_windows();
  if (band_ >= 0 && windows.size() == 2 && windows[0].hi.s == band_lo_ &&
      windows[1].lo.s == band_hi_)
    rep.zero_modes_filtered = windows[1].lo.nu - windows[0].hi.nu;
  // Counted anew, the window may hold fewer than k: then it is too small, not the spectrum.
  if (mode != TargetMode::Interval && required < std::min(planned, k)) certain = false;
  for (const auto& w : windows) {  // whichever end the main object still holds
    keep_factors(w.lo);
    keep_factors(w.hi);
  }
  event(c_, "windows",
        {{"windows", static_cast<std::int64_t>(windows.size())}, {"count", static_cast<std::int64_t>(total)},
         {"required", static_cast<std::int64_t>(required)}});

  InertiaCertificate& cert = rep.certificate;
  cert.performed = true;
  if (band_ >= 0)
    cert.note = "zero band (" + fmt(band_lo_) + ", " + fmt(band_hi_) +
                ") excluded: " + std::to_string(rep.zero_modes_filtered) +
                " eigenvalue(s) by inertia" + inferred_note;
  // What the certificate covers: a partial cluster that is cut (split_cluster) changes it.
  const std::string note_before_clusters = cert.note;
  bool clusters_noted = false;
  auto describe_windows = [&]() {
    if (mode == TargetMode::Smallest) {
      cert.lower = -kInf;
      cert.upper = windows.empty() ? -kInf : windows.back().hi.s;
    } else if (mode == TargetMode::Largest) {
      cert.lower = windows.empty() ? kInf : windows.front().lo.s;
      cert.upper = kInf;
    }
    cert.count_inertia = required;
    std::string clusters;
    for (const auto& w : windows)
      if (w.want >= 0)
        clusters +=
            (clusters.empty() ? "" : "; ") + std::string("cluster [") + fmt_exact(w.lo.s) + ", " +
            fmt_exact(w.hi.s) + "] of " + std::to_string(w.count()) +
            " numerically equal eigenvalues" +
            (w.proven >= 0 ? " (all in " + fmt_exact(w.focus) + " +- " + fmt_bound(w.proven) + ")"
                           : "") +
            ": " + std::to_string(w.want) + " required";
    if (!clusters.empty()) {
      cert.note = note_before_clusters.empty() ? clusters : note_before_clusters + "; " + clusters;
    } else if (clusters_noted) {
      cert.note = note_before_clusters;
    }
    clusters_noted = !clusters.empty();
  };
  describe_windows();
  if (!band_doubt.empty()) doubt(c_, band_doubt);
  if (rep.zero_modes_filtered > 0 && widened && band_doubt.empty())
    warn(c_, std::to_string(rep.zero_modes_filtered) + " eigenvalues in (" + fmt(band_lo_) + ", " +
                 fmt(band_hi_) + ") filtered: the factorizations do not tell them from zero");
  else if (rep.zero_modes_filtered > 0 && !widened)
    warn(c_, std::to_string(rep.zero_modes_filtered) + " zero modes filtered (|lambda| <= zero_filter_tol*scale)");
  if (mode != TargetMode::Interval && required < k && !short_warned)
    warn(c_, "the target window holds only " + std::to_string(required) + " eigenvalue(s), fewer than k = " +
                 std::to_string(k));

  Solution<T> sol;
  if (total == 0) {
    sol.eigenvectors.resize(n_, 0);
    c_.unreturned_lambda.clear();  // those of an earlier search
    unreturned_vectors<T>(c_) = DenseMatrix<T>{};
    cert.count_found = 0;
    if (cert.note.empty()) cert.note = "window is empty";
    note_search(band_doubt.empty() && certain, windows, {});
    return sol;
  }

  // ---- 2. Memory: the n x required output plus one slice's working set must fit the budget.
  const double vec = static_cast<double>(n_) * sizeof(T);
  // + up to 4 pairs per slice found just outside it (see step 3)
  const double out_bytes = vec * static_cast<double>(required + 4 * (total / std::max<index_t>(c_target_, 1) + 2) + 8);
  {
    const double avail = budget_left(c_);
    if (out_bytes > 0.9 * avail)
      HS_THROW(OutOfMemoryBudget, "the target holds " << required << " eigenvalues: their eigenvectors need "
                                                      << out_bytes / 1073741824.0 << " GiB, "
                                                      << std::max(avail, 0.0) / 1073741824.0
                                                      << " GiB of the memory budget remain");
    const index_t fit = slice_pairs_fitting<T>(n_, 0.9 * avail - out_bytes);
    if (fit < c_max_) {
      c_max_ = std::max<index_t>(1, fit);
      c_target_ = std::max<index_t>(1, std::min(c_target_, c_max_));
      warn(c_, "slice size capped at " + std::to_string(c_max_) + " pairs by the memory budget");
    }
  }

  // Multi-process solves (DESIGN §3.9): with two or more helpers to solve slices at once, a window
  // of at least two minimum slices is cut into at least as many slices as there are helpers - the
  // sequential cost model's optimum would leave helpers idle (yee-pec-box-1e5 [40, 400], 108
  // eigenvalues: one slice). Only when the helpers will take those slices, as slice_helpers()
  // decides it later - the cost rule, and two of them at once in what the budget leaves, predicted
  // here: less the output pool reserved below and the helpers' copies of the problem, plus the
  // leader's main factors -; otherwise the sequential model's slices stay, and the leader solves
  // them as hs::solve would (no extra cut, no extra slice).
  if (cfg.slice_size == 0) {
    const int usable = slice_helpers_usable();
    if (usable >= 2 && total >= 2 * kHelperMinSlice) {
      const index_t per = std::max<index_t>(kHelperMinSlice, (total + usable - 1) / usable);
      if (per < c_target_) {
        const index_t per_max = std::min(c_max_, per + per / 4);
        const double need = helper_slice_bytes(per_max);
        const double avail =
            0.9 * (budget_left(c_) - out_bytes + main_factor_bytes() - usable * helper_footprint_bytes(pencil_));
        std::string why;
        if (!helper_slices_pay(per, why)) {
          parallel_note(why);
        } else if (slice_helpers_fitting(avail, need, usable) == 0) {
          parallel_note("spectrum slices on the leader, as for one process: two helpers' slices of " +
                        std::to_string(per_max) + " pairs (" + fmt(need / 1e6) + " MB each) would exceed the " +
                        fmt(std::max(avail, 0.0) / 1e6) + " MB the budget leaves (predicted)");
          event(c_, "slice_size_helpers_skipped",
                {{"helpers", static_cast<std::int64_t>(usable)}, {"target", static_cast<std::int64_t>(per)},
                 {"need_mb", need / 1e6}, {"avail_mb", avail / 1e6}});
        } else {
          event(c_, "slice_size_helpers", {{"helpers", static_cast<std::int64_t>(usable)},
                                           {"model_target", static_cast<std::int64_t>(c_target_)},
                                           {"target", static_cast<std::int64_t>(per)}});
          c_target_ = per;
          c_max_ = per_max;
        }
      }
    }
  }

  // ---- 3. Slices, runs, merge. The pool holds the output plus the few pairs per slice found just
  //         outside it (resolved by deduplicate()), reserved once: growing it would copy it.
  for (const auto& w : windows) {
    const auto s = plan(w);
    slices_.insert(slices_.end(), s.begin(), s.end());
  }
  reserve_pool(required + 4 * static_cast<index_t>(slices_.size()) + 8);
  event(c_, "slices", {{"slices", static_cast<std::int64_t>(slices_.size())}});
  counts_.arm_late_faults();
  // From here on a count that no source can make (CountFailure: the gap point of a one-sided
  // anchor, the verification of a partial cluster) ends only the slice that needs it: the other
  // slices are solved, the report says which were not completed (DESIGN §3.6-8).
  std::string not_completed, count_failure;
  // `with` in place of the partial cluster s, which is slice i: the numbers of its slices (new ones
  // are added at the end).
  auto replace_cluster = [&](std::size_t i, const Slice& s, const std::vector<Window>& with) {
    windows.erase(std::find_if(windows.begin(), windows.end(), [&](const Window& w) {
      return w.lo.s == s.lo.s && w.hi.s == s.hi.s;
    }));
    windows.insert(windows.end(), with.begin(), with.end());
    tally_windows();
    describe_windows();
    std::vector<Slice> parts;
    for (const Window& w : with) {
      const auto cuts = w.cut ? plan(w) : std::vector<Slice>{w};
      parts.insert(parts.end(), cuts.begin(), cuts.end());
    }
    std::vector<std::size_t> ids{i};
    slices_[i] = parts.front();
    for (std::size_t j = 1; j < parts.size(); ++j) {
      ids.push_back(slices_.size());
      slices_.push_back(parts[j]);
    }
    return ids;
  };
  // Solves cluster slice i (s) as `parts` instead. If one of them fails, or its pairs do not prove
  // that it is complete, everything is as before the call, and the result is false: the caller has
  // a safer way. No such way is left where s as a whole (need_bytes) does not fit the budget.
  std::function<void(std::size_t)> solve_here;
  const auto solve_parts = [&](std::size_t i, const Slice& s, const std::vector<Window>& parts,
                               double need_bytes) {
    const std::vector<Window> windows_before = windows;
    const std::size_t slices_before = slices_.size();
    const std::string not_completed_before = not_completed;
    const std::size_t warned = c_.rep.warnings.size();
    // The slices look for as many as the checked counts at the cuts say.
    std::vector<Window> counted = parts;
    double lo = kInf, hi = -kInf;
    for (const Window& w : counted) lo = std::min(lo, w.lo.s), hi = std::max(hi, w.hi.s);
    bool sure = check_ends(counted, hi - lo);
    index_t holds = 0;
    for (const Window& w : counted) {
      holds += w.required();
      // Nor may an eigenvalue lie between the near end of the cluster and that of the parts.
      if (mode == TargetMode::Smallest ? w.lo.s == lo && w.lo.nu != s.lo.nu
                                       : w.hi.s == hi && w.hi.nu != s.hi.nu)
        sure = false;
    }
    if (holds < s.required() || (!sure && need_bytes <= 0.9 * budget_left(c_))) {
      c_.rep.warnings.resize(warned);
      return false;
    }
    const std::vector<std::size_t> ids = replace_cluster(i, s, counted);
    // Of the parts, and of theirs if one was itself solved in parts.
    const auto of_the_parts = [&](index_t q) {
      const auto id = static_cast<std::size_t>(pool_.slice[q]);
      return id == i || id >= slices_before;
    };
    bool found_all = true;
    for (std::size_t j : ids) {
      try {
        solve_here(j);
      } catch (const Error& e) {
        // A shift among such eigenvalues can be singular or cost a run its orthogonality.
        const auto code = e.code();
        const bool of_the_cut = code == Error::Code::InvalidInput ||
                                code == Error::Code::Singular || code == Error::Code::NotConverged;
        if (!of_the_cut || need_bytes > 0.9 * budget_left(c_)) throw;
        event(c_, "cluster_part_failed",
              {{"slice", static_cast<std::int64_t>(j)}, {"why", std::string(e.what())}});
        found_all = false;
      }
      found_all =
          found_all && reports_[j].passed && reports_[j].count_found == slices_[j].required();
    }
    for (index_t q = 0; q < pool_.used; ++q)
      if (of_the_parts(q)) found_all = found_all && pool_.metrics[q].backward_error <= c_.cfg.tol;
    std::vector<std::size_t> solved{i};
    for (std::size_t j = slices_before; j < slices_.size(); ++j) solved.push_back(j);
    for (const Window& w : counted) found_all = found_all && pairs_inside(w, solved);
    if (found_all || not_completed != not_completed_before || need_bytes > 0.9 * budget_left(c_))
      return true;
    std::vector<char> drop(static_cast<std::size_t>(pool_.used), 0);
    for (index_t q = 0; q < pool_.used; ++q) drop[static_cast<std::size_t>(q)] = of_the_parts(q);
    compact_pool(drop);
    c_.rep.warnings.resize(warned);  // about results that are not kept
    windows = windows_before;
    slices_.resize(slices_before);
    slices_[i] = s;
    if (reports_.size() > slices_before) reports_.resize(slices_before);
    return false;
  };
  // One slice on the leader. A partial cluster whose eigenvalues are not all equal is cut
  // (split_cluster); its eigenvalues are all computed where a cut does not pay or its slices do not
  // find what they should.
  solve_here = [&](std::size_t i) {
    try {
      ClusterCheck check;
      const bool done = run_slice(slices_[i], static_cast<index_t>(i), &check);
      const Slice s = slices_[i];
      if (done) {
        if (!check.equal) return;
        for (Window& w : windows)  // the certificate states the interval that the counts proved
          if (w.lo.s == s.lo.s && w.hi.s == s.hi.s) w.focus = check.centre, w.proven = check.width;
        describe_windows();
        return;
      }
      // The whole cluster is one slice, whose output and working set must fit the budget.
      const double need_bytes = 8.0 * static_cast<double>(n_) * sizeof(T) * static_cast<double>(s.count());
      const std::vector<Window> split = split_cluster(s, check);
      if (!split.empty() && solve_parts(i, s, split, need_bytes)) return;
      const double avail = budget_left(c_);
      if (need_bytes > 0.9 * avail)
        HS_THROW(OutOfMemoryBudget, "the target ends inside a cluster of "
                                        << s.count() << " eigenvalues in [" << s.lo.s << ", " << s.hi.s
                                        << "] that are not numerically equal: " << need_bytes / 1073741824.0
                                        << " GiB needed (zero_filter_tol?)");
      warn(c_, "cluster [" + fmt(s.lo.s) + ", " + fmt(s.hi.s) + "] is not numerically multiple: all " +
                   std::to_string(s.count()) + " of its eigenvalues computed");
      Window whole{s.lo, s.hi};
      whole.whole = true;
      {
        std::vector<Window> counted{whole};
        if (check_ends(counted) && counted.front().count() >= s.required()) whole = counted.front();
      }
      if (s.hi.s - s.lo.s > kFarCentre * check.spread &&
          solve_parts(i, s, {drawn_in(whole, check.centre, kWholeReach)}, need_bytes))
        return;
      replace_cluster(i, s, {whole});
      run_slice(slices_[i], static_cast<index_t>(i));
    } catch (const CountFailure& e) {
      const Slice& s = slices_[i];
      if (static_cast<index_t>(reports_.size()) <= static_cast<index_t>(i)) reports_.resize(i + 1);
      SliceReport& sr = reports_[i];
      sr.lower = s.lo.s;
      sr.upper = s.hi.s;
      sr.count_inertia = s.count();
      sr.count_found = 0;
      sr.passed = false;
      const std::string range = "[" + fmt(s.lo.s) + ", " + fmt(s.hi.s) + "]";
      not_completed += (not_completed.empty() ? "" : ", ") + range;
      count_failure = e.what();
      event(c_, "slice_not_completed", {{"slice", static_cast<std::int64_t>(i)}, {"lower", s.lo.s}, {"upper", s.hi.s},
                                        {"required", static_cast<std::int64_t>(s.required())},
                                        {"code", std::string(to_string(e.code()))}, {"reason", count_failure}});
      warn(c_, "slice " + range + " not completed: no inertia count possible (" + count_failure + "); its " +
                   std::to_string(s.required()) + " eigenvalue(s) are not returned");
    }
  };
  solve_slices(solve_here);
  // The cuts of a partial cluster are ends as well. All have been looked at by now, unless a
  // cluster was not solved here; an end that stays open makes the certificate fail.
  certain = check_ends(windows) && certain;
  tally_windows();
  if (mode != TargetMode::Interval && required < std::min(planned, k)) certain = false;
  // Smallest / largest: from that end of the spectrum to the last window, every eigenvalue lies in a
  // window or in the zero band, by the corrected counts too.
  if (mode == TargetMode::Smallest || mode == TargetMode::Largest) {
    std::vector<Window> covered = windows;
    if (!band_ends_.empty()) covered.push_back({band_ends_.front(), band_ends_.back()});
    std::sort(covered.begin(), covered.end(),
              [](const Window& p, const Window& q) { return p.lo.s < q.lo.s; });
    const bool low = mode == TargetMode::Smallest;
    if (!low) std::reverse(covered.begin(), covered.end());
    index_t nu = low ? 0 : n_, left_out = 0;
    for (const Window& w : covered) {
      left_out += std::abs((low ? w.lo.nu : w.hi.nu) - nu);
      nu = low ? w.hi.nu : w.lo.nu;
    }
    if (left_out > 0) {
      certain = false;
      doubt(c_, "certificate: by the checked counts " + std::to_string(left_out) +
                    " eigenvalue(s) lie outside the windows, " + (low ? "below" : "above") +
                    " the last of them, and are not returned");
    }
  }
  describe_windows();
  if (mode != TargetMode::Nearest && cfg.certificate_fault_drop > 0 && pool_.used > 0) {
    // Fault injection (tests): pairs that the slices found and lost; the check must see it.
    const index_t lost = std::min(cfg.certificate_fault_drop, pool_.used);
    std::vector<char> drop(static_cast<std::size_t>(pool_.used), 0);
    std::fill(drop.end() - lost, drop.end(), 1);
    compact_pool(drop);
    warn(c_, "certificate_fault_drop: " + std::to_string(lost) +
                 " found pair(s) of the slices removed");
  }
  const index_t removed = deduplicate();
  if (removed > 0) event(c_, "deduplicate", {{"removed", static_cast<std::int64_t>(removed)}});
  std::stable_sort(reports_.begin(), reports_.end(),
                   [](const SliceReport& p, const SliceReport& q) { return p.lower < q.lower; });
  rep.slices = reports_;

  // ---- 4. Global certificate: distinct pairs per window vs its inertia count (partial cluster:
  //         at least the copies required, of which exactly that many are kept). A pair whose
  //         eigenvalue lies numerically on a window end counts on the side the end's count put
  //         it (assign_to_windows): from outside only where a count at 2 d beyond the end shows no
  //         further eigenvalue there (d = end_resolution); a count that cannot be made confirms
  //         nothing, and the certificate then fails rather than claim a pair it cannot place.
  //         The numbers prove something only about distinct eigenpairs: every pair counted has
  //         to meet the tolerance, belong to an eigenvalue inside (pairs_inside) and be orthogonal
  //         to the others; one that was corrected for the second or third is counted again.
  std::vector<WindowTally> tally;
  tally.reserve(windows.size());
  for (const Window& w : windows) tally.push_back({w.lo.s, w.hi.s, w.required(), w.want >= 0});
  auto end_is_clear = [&](std::size_t w, bool upper) {
    const CountPoint& end = upper ? windows[w].hi : windows[w].lo;
    const double dir = upper ? 1.0 : -1.0;
    const double beyond = end.s + dir * 2.0 * end_resolution(scale_, end.s, width_of(windows[w]));
    index_t nu = -1;
    try {
      nu = count(beyond, dir).nu;
    } catch (const Error& e) {
      if (e.code() == Error::Code::Internal) throw;
      warn(c_, "no inertia count possible beyond the window end " + fmt(end.s) + " (" + e.what() +
                   "): a pair computed just outside it does not count for the window");
    }
    const bool clear = nu == end.nu;
    event(c_, "window_end_check", {{"window", static_cast<std::int64_t>(w)}, {"end", end.s}, {"beyond", beyond},
                                   {"nu_end", static_cast<std::int64_t>(end.nu)},
                                   {"nu_beyond", static_cast<std::int64_t>(nu)}, {"clear", clear}});
    return clear;
  };
  std::vector<index_t> found, in;
  bool placed = true, agreed = true;
  double loss = 0.0;
  const auto assign = [&] {
    const std::vector<double> lambda(pool_.lambda.begin(), pool_.lambda.begin() + pool_.used);
    std::vector<char> in_zero_band(static_cast<std::size_t>(pool_.used), 0);
    for (index_t j = 0; j < pool_.used; ++j)
      in_zero_band[static_cast<std::size_t>(j)] = in_band(lambda[static_cast<std::size_t>(j)]);
    in = assign_to_windows(lambda, in_zero_band, tally, scale_, end_is_clear, found);
    agreed = true;
    for (std::size_t w = 0; w < windows.size(); ++w)
      agreed = agreed && found[w] == windows[w].required();
  };
  constexpr int kRounds = 4, kCorrecting = 2;
  for (int round = 0; round < kRounds; ++round) {
    assign();
    placed = true;
    for (const Window& w : windows)
      placed = placed && (!agreed || pairs_inside(w, {}, round < kCorrecting ? 2 : 0));
    if (!make_independent(in, round == 0 ? kOrthonormal : kOrthonormalLimit, loss)) break;
    if (round + 1 == kRounds) {  // changed once more: not checked again
      assign();
      placed = false;
    }
  }
  const auto loose = std::count_if(in.begin(), in.end(), [&](index_t j) {
    return !(pool_.metrics[static_cast<std::size_t>(j)].backward_error <= cfg.tol);
  });
  cert.count_found = static_cast<index_t>(in.size()) - static_cast<index_t>(loose);
  if (!placed) doubt(c_, kNotPlaced);
  if (!(loss <= kOrthonormalLimit)) doubt(c_, not_orthonormal(loss));
  agreed = agreed && placed && loose == 0 && band_doubt.empty() && certain;
  event(c_, "certificate",
        {{"lower", cert.lower},
         {"upper", cert.upper},
         {"count_inertia", static_cast<std::int64_t>(cert.count_inertia)},
         {"count_found", static_cast<std::int64_t>(cert.count_found)},
         {"passed", agreed}});
  const bool completed = agreed || not_completed.empty();
  if (!completed)
    warn(c_, "certificate not completed: no inertia count possible for the slice(s) " + not_completed + "; the " +
                 std::to_string(cert.count_found) + " pair(s) of the completed slices are returned");
  else if (!agreed && placed && cert.count_found != cert.count_inertia)
    doubt(c_, "certificate failed: inertia " + std::to_string(cert.count_inertia) + " vs found " +
                  std::to_string(cert.count_found) + " over " + std::to_string(slices_.size()) +
                  " slice(s)" +
                  (loose > 0 ? "; not counted: " + std::to_string(loose) +
                                   " pair(s) above the residual tolerance"
                             : std::string()));
  if (slices_.size() > 1) {
    const std::string sl = std::to_string(slices_.size()) + " slices";
    cert.note = cert.note.empty() ? sl : sl + "; " + cert.note;
  }
  if (!completed) {
    // As the nearest target's uncompleted certificate (FORMATS §3): the note leads with "not
    // completed"; the method and statement are set here (solve_definite's finish() keeps them).
    c_.search.gave_up = true;
    cert.method = certificate_method_name(CertificateMethod::Exact);
    cert.note = "not completed: no inertia count possible for the slice(s) " + not_completed +
                (cert.note.empty() ? std::string() : "; " + cert.note);
    cert.statement = "double-precision Sylvester counts at every window end and slice cut: " +
                     std::to_string(cert.count_inertia) + " eigenvalue(s) required, " +
                     std::to_string(cert.count_found) +
                     " distinct found pair(s); NOT completed: the slice(s) " + not_completed +
                     " could not be solved - a count they needed was not possible (" + count_failure +
                     ") - and their eigenvalues are not returned; the pairs returned are those of the completed "
                     "slices, each checked against the counts at its ends (report.slices)";
  }

  // ---- 5. Output: target order and selection, applied to the pool in place.
  std::stable_sort(in.begin(), in.end(), [&](index_t p, index_t q) { return pool_.lambda[p] < pool_.lambda[q]; });
  if (mode == TargetMode::Largest) std::reverse(in.begin(), in.end());
  if (mode == TargetMode::Nearest)
    std::stable_sort(in.begin(), in.end(), [&](index_t p, index_t q) {
      return std::abs(pool_.lambda[p] - t.sigma) < std::abs(pool_.lambda[q] - t.sigma);
    });
  std::vector<double> lambda;
  for (const index_t j : in) lambda.push_back(pool_.lambda[static_cast<std::size_t>(j)]);
  note_search(agreed, windows, lambda);
  // Behind the pairs that are returned those found beyond k. Which ones belong to an interval,
  // whose window can reach beyond it, is seen by their final values (Settlement).
  const std::size_t keep =
      mode == TargetMode::Interval ? in.size() : std::min(in.size(), static_cast<std::size_t>(k));
  {
    DenseMatrix<T>& vectors = unreturned_vectors<T>(c_);
    vectors.resize(n_, static_cast<index_t>(in.size() - keep));
    c_.unreturned_lambda.assign(lambda.begin() + static_cast<std::ptrdiff_t>(keep), lambda.end());
    for (std::size_t i = keep; i < in.size(); ++i)
      std::copy(pool_.x.col(in[i]), pool_.x.col(in[i]) + n_, vectors.col(static_cast<index_t>(i - keep)));
  }
  in.resize(keep);
  std::vector<index_t> perm = in;
  {
    std::vector<char> taken(static_cast<std::size_t>(pool_.used), 0);
    for (index_t j : in) taken[j] = 1;
    for (index_t j = 0; j < pool_.used; ++j)
      if (!taken[j]) perm.push_back(j);
  }
  pool_.x.resize_cols(pool_.used);
  permute_columns(pool_.x, perm);
  pool_.x.resize_cols(static_cast<index_t>(in.size()));
  sol.eigenvectors = std::move(pool_.x);
  sol.eigenvalues.assign(lambda.begin(), lambda.begin() + static_cast<std::ptrdiff_t>(keep));
  if (mode == TargetMode::Interval && static_cast<index_t>(sol.eigenvalues.size()) != total)
    doubt(c_, "only " + std::to_string(sol.eigenvalues.size()) + " of " + std::to_string(total) +
                  " pairs found");
  rep.restarts = restarts_;
  rep.op_applies = applies_;
  if (!rep.slices.empty()) rep.sigma_used = rep.slices.front().sigma;
  return sol;
}

}  // namespace

// The target once more by `attempt`, another way of searching, which fills an empty report. settled
// and the report become those of the attempt if the verdict accepts them; otherwise they stay as
// they are, with its work added, and settled is judged once more with the counts that the attempt
// has made. warned: the number of warnings that belong to neither.
template <class T, class Attempt>
void second_attempt(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac,
                    std::size_t warned, std::unique_ptr<Settlement<T>>& settled, Attempt attempt) {
  SolveReport& rep = c.rep;
  const index_t restarts = rep.restarts, applies = rep.op_applies;
  const InertiaCertificate certificate = rep.certificate;
  const std::vector<SliceReport> slices = rep.slices;
  const std::vector<std::string> warnings = rep.warnings;
  const index_t filtered = rep.zero_modes_filtered, block_size = rep.block_size;
  const double sigma_used = rep.sigma_used;
  const SearchNote search = c.search;
  const auto band = c.evidence.band;
  const auto cleared = c.evidence.cleared;
  c.search = SearchNote{};
  c.search.steps = search.steps;
  c.search.steps.push_back("search");
  c.evidence.band.reset();
  c.evidence.cleared.reset();
  if (c.claim) c.claim->restart();
  rep.certificate = InertiaCertificate{};
  rep.certificate.solves = certificate.solves;
  rep.slices.clear();
  rep.warnings.resize(warned);
  rep.zero_modes_filtered = 0;
  try {
    Solution<T> again = attempt();
    rep.restarts += restarts;
    rep.op_applies += applies;
    auto next = std::make_unique<Settlement<T>>(c, pencil, fac);
    if (next->settle(again, SettleLimits{})) {
      settled = std::move(next);
      return;
    }
  } catch (const Error& e) {
    if (e.code() == Error::Code::Internal) throw;
    rep.restarts = std::max(rep.restarts, restarts);
    rep.op_applies = std::max(rep.op_applies, applies);
  } catch (const std::bad_alloc&) {
    rep.restarts = std::max(rep.restarts, restarts);
    rep.op_applies = std::max(rep.op_applies, applies);
  }
  const std::vector<std::string> steps = c.search.steps;
  c.search = search;
  c.search.steps = steps;
  rep.certificate = certificate;
  rep.slices = slices;
  rep.warnings = warnings;
  rep.zero_modes_filtered = filtered;
  rep.block_size = block_size;
  rep.sigma_used = sigma_used;
  c.evidence.band = band;
  c.evidence.cleared = cleared;
  c.unreturned_lambda.clear();
  unreturned_vectors<T>(c) = DenseMatrix<T>{};
  if (c.claim) c.claim->restart();
  settled->judge_again();
}

// An interval whose ends lie among eigenvalues much closer together than the scale of the spectrum
// can fail with ends and shifts that move by a part of its width only (width_of): once more with
// steps relative to the scale. The ends then lie farther outside, in a gap, and the certified
// window holds more eigenvalues than were asked for.
template <class T>
void solve_interval_by_scale(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac,
                             double n2a, double n2b, double scale, const SpectrumEstimate& spectrum,
                             std::size_t warned, std::unique_ptr<Settlement<T>>& settled) {
  second_attempt(c, pencil, fac, warned, settled, [&] {
    WindowSolver<T> ws(c, pencil, fac, n2a, n2b, scale, spectrum);
    ws.set_by_scale();
    return ws.solve();
  });
  const InertiaCertificate& cert = c.rep.certificate;
  event(c, "interval_by_scale",
        {{"lower", cert.lower}, {"upper", cert.upper}, {"solved", settled->success()}});
  if (settled->success())
    warn(c,
         "the interval's ends lie among eigenvalues too close together, seen from the scale of the "
         "spectrum, to solve it as it is: [" +
             fmt(cert.lower) + ", " + fmt(cert.upper) + "] is solved and certified instead");
}

// A nearest target whose pairs the verdict refuses once more as a window target: its slices have
// shifts between eigenvalues, with counts around them, where the plain run has one at sigma, which
// may be an eigenvalue, and pairs next to an end are corrected with the factorization there. First
// in the window of the plain run, whose ends lie in wide gaps, then in one found by counts.
template <class T>
void solve_nearest_by_windows(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac,
                              double n2a, double n2b, double scale,
                              const SpectrumEstimate& spectrum, std::size_t warned,
                              BandHandOver plain, std::unique_ptr<Settlement<T>>& settled) {
  for (bool own = plain.has_window(); !settled->success(); own = false) {
    if (!own) plain.lower = -kInf;
    second_attempt(c, pencil, fac, warned, settled, [&] {
      WindowSolver<T> ws(c, pencil, fac, n2a, n2b, scale, spectrum);
      ws.set_nearest(plain);
      return ws.solve();
    });
    const InertiaCertificate& cert = c.rep.certificate;
    event(c, "nearest_by_windows",
          {{"lower", cert.lower},
           {"upper", cert.upper},
           {"window_of_plain_run", own},
           {"solved", settled->success()}});
    if (!own) break;
  }
}

template <class T>
Solution<T> solve_definite(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac, double n2a,
                           double n2b, double scale, double sigma0, const SpectrumEstimate& spectrum) {
  c.rep.sigma_requested = sigma0;
  // Work not inside a Factor / Iterate scope (refinement, residuals, rescue, certificate
  // bookkeeping) is verification.
  PhaseScope phase(c.clock, Phase::Verify);
  c.search = SearchNote{};
  auto settled = std::make_unique<Settlement<T>>(c, pencil, fac);
  // Another attempt with double factors follows a refusal of inexact ones: little is done for it.
  SettleLimits limits;
  if (inexact_factor(fac.options())) limits.count = 1;
  // Report: the checks' wall time (all rounds; the Certificate phase of this path), the exact
  // counts of window targets, which set no method of their own, and the verdict.
  const auto finish = [&] {
    InertiaCertificate& cert = c.rep.certificate;
    cert.seconds = c.clock.seconds(Phase::Certificate);
    if (cert.performed && cert.method == "none") {
      cert.method = certificate_method_name(CertificateMethod::Exact);
      cert.statement = "double-precision Sylvester counts at every window end and slice cut: " +
                       std::to_string(cert.count_inertia) + " eigenvalue(s) required, " +
                       std::to_string(cert.count_found) + " distinct found pair(s)";
    }
    Solution<T> sol;
    settled->publish(sol);
    return sol;
  };
  if (c.cfg.target.mode == TargetMode::Nearest) {
    // With sigma in the zero band every plain run would be handed over: none is made.
    BandHandOver over;
    over.taken =
        c.cfg.zero_filter_tol >= 0 && std::abs(c.cfg.target.sigma) <= c.cfg.zero_filter_tol * scale;
    Solution<T> sol;
    const std::size_t warned = c.rep.warnings.size();
    if (!over.taken) sol = solve_nearest(c, pencil, fac, n2a, n2b, scale, over);
    if (!over.taken) {
      settled->settle(sol, limits);
      if (settled->worth_another())
        solve_nearest_by_windows(c, pencil, fac, n2a, n2b, scale, spectrum, warned, over, settled);
      return finish();
    }
    c.search = SearchNote{};
    c.evidence.cleared.reset();
    c.unreturned_lambda.clear();
    unreturned_vectors<T>(c) = DenseMatrix<T>{};
    // The zero band interferes: k nearest outside it from windows [sigma - r, sigma + r] minus the
    // band (slices with shifts kept away from the band), r from inertia counts.
    warn(c, "zero band |lambda| <= " + fmt(c.cfg.zero_filter_tol * scale) +
                " reaches the nearest window: windowed solve with radius from inertia counts");
    if (c.cfg.certificate == CertificateMode::Randomized)
      warn(c, "certificate=randomized not used: the windowed solve counts exactly (its count points are shifts)");
    const index_t restarts = c.rep.restarts, applies = c.rep.op_applies;
    const index_t solves = c.rep.certificate.solves;
    c.rep.certificate = InertiaCertificate{};
    c.rep.certificate.solves = solves;
    c.rep.zero_modes_filtered = 0;
    WindowSolver<T> ws(c, pencil, fac, n2a, n2b, scale, spectrum);
    ws.set_nearest(over);
    sol = ws.solve();
    c.rep.restarts += restarts;
    c.rep.op_applies += applies;
    settled->settle(sol, limits);
    return finish();
  }
  if (c.cfg.inertia_check == Toggle::Off)
    warn(c, "inertia_check=off ignored: interval / smallest / largest targets are built on inertia counts");
  else if (c.cfg.certificate == CertificateMode::Off)
    warn(c, "certificate=off ignored: interval / smallest / largest targets are built on inertia counts");
  else if (c.cfg.certificate == CertificateMode::Randomized)
    warn(c, "certificate=randomized applies to nearest targets: interval / smallest / largest targets count "
            "exactly (their count points are slice cuts and shifts)");
  const std::size_t warned = c.rep.warnings.size();
  Solution<T> sol = WindowSolver<T>(c, pencil, fac, n2a, n2b, scale, spectrum).solve();
  settled->settle(sol, limits);
  const Target& t = c.cfg.target;
  if (t.mode == TargetMode::Interval && settled->worth_another() &&
      is_narrow(t.upper - t.lower, scale))
    solve_interval_by_scale(c, pencil, fac, n2a, n2b, scale, spectrum, warned, settled);
  return finish();
}

// A helper process's slice (DESIGN §3.9): the leader's planned slice solved by the same run_slice,
// on the helper's main object (analysed on the leader's pivot order) and its own counts (gap points
// of one-sided anchors, partial-cluster checks). Phases as on the leader; its time is the helper's.
template <class T>
SliceReply<T> slice_on_helper(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac,
                              const ProblemInfo& info, const SliceTask& t) {
  Timer timer;
  if (fault(c.cfg, kFaultHelperTasks)) throw_injected_fault(c.cfg, kFaultHelperTasks, "slice on a helper process");
  if (t.cap_mb > 0) fac.set_max_memory_mb(t.cap_mb);
  const SpectrumEstimate est{info.lo1, info.lo2, info.hi1, info.hi2, info.spectrum_valid};
  PhaseScope phase(c.clock, Phase::Verify);
  WindowSolver<T> ws(c, pencil, fac, info.n2a, info.n2b, info.scale, est);
  SliceReply<T> r = ws.run_remote(t);
  r.seconds = timer.seconds();
  r.rss_bytes = static_cast<double>(current_rss_bytes());
  return r;
}

#define HS_INSTANTIATE_SOLVE_DEFINITE(T)                                                                  \
  template Solution<T> solve_definite<T>(Ctx&, const ShiftedPencil<T>&, SparseFactorization<T>&, double, \
                                         double, double, double, const SpectrumEstimate&);               \
  template SliceReply<T> slice_on_helper<T>(Ctx&, const ShiftedPencil<T>&, SparseFactorization<T>&,      \
                                            const ProblemInfo&, const SliceTask&);
HS_FOR_EACH_SCALAR(HS_INSTANTIATE_SOLVE_DEFINITE)
#undef HS_INSTANTIATE_SOLVE_DEFINITE

}  // namespace hs::driver
