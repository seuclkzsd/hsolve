// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Which eigenvalues double precision tells apart, and the cut between those that it does
// (driver-internal; DESIGN §3.6-8b). Used by the smallest / largest targets of definite.cpp when
// the k-th eigenvalue lies in a group that the usual inertia search did not split.
//
// The scale ||A|| / ||B|| does not say which eigenvalues are equal: a few huge ones (penalty terms,
// a coefficient of 1e9) raise it for all, and 300 eigenvalues between 0.3 and 3.3 are then "equal
// to 1e-8 of the scale". What decides is the backward error of the factorization on the vectors in
// question. factor_resolution() measures it; split_search() looks for a cut down to that width.
#pragma once

#include <functional>
#include <vector>

#include "hsolve/dense.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/sparse.hpp"
#include "hsolve/types.hpp"

namespace hs::driver {

/// Eigenvalues whose distance is below this multiple of factor_resolution() count as equal. A count
/// nu(s) was exact as soon as s was 3 to 5 resolutions away from a multiple eigenvalue (80 to 3600
/// copies; prescribed spectra and 2-D curl-curl null spaces, coefficient contrast 1 to 1e9), and
/// the copies of a null space lay within a tenth of one. Three times the largest of these
/// distances; a larger multiple joins eigenvalues that the counts do tell apart (64 did in random
/// spectra).
constexpr double kEqualResolutions = 16.0;
/// The same for a group with at least one eigenvalue per resolution, up to this multiple.
constexpr double kDenseResolutions = 128.0;

/// The change of an eigenvalue of A x = lambda B x that the rounding errors of a factorization
/// K(s) = A - s B can make, seen by the vectors x(:, cols) (approximate eigenvectors for
/// eigenvalues near s; up to four of them are used). The factors solve (K + E) y = B x exactly, so
/// the residual B x - K y is E y; y is again such an eigenvector, and |y^H E y| / y^H B y bounds
/// the change. The rounding errors of the product K y itself, u (|A| + |s| |B|) |y|, are added: the
/// residual cannot be known better, and the entries of A and B carry errors of that size. Both
/// measured in the norms scaled by diag(B), the largest of 2-norm and max-norm and over the vectors
/// (errors concentrated in few rows: the max-norm). fac: holds K(s), exact double-precision
/// factors; nullptr: the rounding errors of the product alone.
template <class T>
double factor_resolution(const ShiftedPencil<T>& pencil, SparseFactorization<T>* fac, double s,
                         const DenseMatrix<T>& x, const std::vector<index_t>& cols);

/// A point with its Sylvester count (the number of eigenvalues below s).
struct SplitPoint {
  double s = 0.0;
  index_t nu = 0;
};

/// Counts of one search at most. 20000 random spectra (groups of a relative width of 1e-14 to 1 in
/// brackets of up to 1e13) took 12 in the median and at most 57 (tests/cpp/test_driver_split.cpp).
constexpr int kMaxSplitCounts = 64;

struct SplitProblem {
  /// Counted, finite; lo.nu < g_lo and hi.nu > g_hi - or one of them has a count in g_lo .. g_hi,
  /// but is no good place for the cut.
  SplitPoint lo, hi;
  index_t g_lo = 0, g_hi = 0;  ///< counts that the cut may have
  double centre = 0.0;  ///< a point near eigenvalues of the group (the mean of computed ones)
  double width = 0.0;   ///< a bracket this narrow is not split further (> 0)
  int max_counts = kMaxSplitCounts;
};

struct SplitResult {
  bool split = false;  ///< cut is a counted point with g_lo <= nu <= g_hi
  SplitPoint cut;
  /// Without a cut: the last bracket, lo.nu < g_lo and hi.nu > g_hi. Its hi.nu - lo.nu eigenvalues
  /// cannot be told apart if it is no wider than SplitProblem::width; it is wider only after
  /// SplitProblem::max_counts counts, or where a count was moved out of the bracket.
  SplitPoint lo, hi;
  int counts = 0;
};

/// Searches a cut with g_lo .. g_hi eigenvalues below it. The eigenvalues of a graded spectrum sit
/// at a distance from zero or from the group's centre that no bracket hints at (0.3 in a bracket of
/// 1e8), so a bracket that reaches much farther from one of the two points than its near end does
/// is halved in the logarithm of the distance; otherwise counts are interpolated, or the bracket
/// halved after a count that repeated one of its ends. count(s, room): the count at s, or, where
/// none is possible, at a point moved from s by about `room` at most.
SplitResult split_search(const SplitProblem& p,
                         const std::function<SplitPoint(double s, double room)>& count);

}  // namespace hs::driver
