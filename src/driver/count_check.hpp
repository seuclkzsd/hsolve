// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Inertia counts that rounding errors can have changed (driver-internal; DESIGN §3.6-8b).
//
// The factorization of K(s) = A - s B is exact for K + E, and its inertia is that of K + E. Null-
// pivot detection flags a K that is close to singular, on a threshold far above E. Where a few huge
// eigenvalues raise ||K|| it flags every s, and the counts are made without it. The eigenvalue of
// an eigenvector that B hardly sees can then lie on the wrong side of s from far away (0.2 in a
// window 47 wide, with a scale of 1.2e10 and cond(B) = 1.2e6), and one such error in the count of a
// window hides one missing eigenvalue: as many pairs are found as counted.
#pragma once

#include <vector>

#include "driver/internal.hpp"
#include "hsolve/dense.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/sparse.hpp"
#include "hsolve/types.hpp"

namespace hs::driver {

struct CheckedCount {
  bool certain = false;  ///< nu is the number of eigenvalues of (A, B), as given, below s
  index_t nu = 0;
  double error = 0.0;  ///< the size e of the rounding errors E; 0: far too small to matter
};

/// Whether the count at an end s of a window `width` wide needs check_count(): it was made without
/// null-pivot detection, or the rounding errors of a factorization can move an eigenvalue by more
/// than a negligible part of the window. Detection alone is not enough then: with B nearly singular
/// an eigenvalue of K(s) as small as E need not show in a pivot. In other problems, whatever their
/// size, both conditions fail, at the cost of a look at the entries of K(s).
template <class T>
bool count_needs_check(const Ctx& c, const ShiftedPencil<T>& pencil, double s, bool detection_off,
                       double width);

/// Checks the count nu of a factorization at s, and corrects it.
///
/// With K scaled symmetrically (D K D) until the largest entry of every row is 1, E has about the
/// same size e in all rows, whatever the scales in the problem. Inverse iteration with the factors
/// measures e (from the residuals) and the vectors on which D K D is not well above e; without such
/// vectors E cannot change the inertia. Otherwise K is bordered with them (as D^-1 W):
///   G = [K V; V^H 0],  the lower right block of G^-1 is T = -(V^H K^-1 V)^-1,
///   the inertia of K is that of G less that of T.
/// G is far from singular, so that its factorization has the right inertia, and T follows from
/// solves refined with residuals in double-double arithmetic, to some 1e-26. Costs a factorization
/// if fac does not hold one at s, and for such vectors an analysis on the known pivot order and one
/// more. fac: an object analysed on the problem; Ctx::held says what it holds afterwards. Not certain: an
/// eigenvalue lies within that accuracy at s, or the memory budget leaves no room.
template <class T>
CheckedCount check_count(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac,
                         double s, index_t nu);

/// How many of the eigenvectors x (B-normalized, with the eigenvalues lambda) are not proven to
/// belong to eigenvalues on the side `inside` (+1 above, -1 below) of s, where check_count found
/// the error e: a computed eigenvalue can be wrong by e ||D^-1 x||^2. For the pairs that this can
/// move across s, the signs of the eigenvalues of (B x)^H K^-1 (B x) decide, from the same
/// bordered system. All of them if that is not possible.
template <class T>
index_t pairs_outside(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac, double s,
                      double inside, double error, const std::vector<double>& lambda,
                      const DenseMatrix<T>& x);

}  // namespace hs::driver
