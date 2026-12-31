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

#include <optional>
#include <vector>

#include "driver/internal.hpp"
#include "driver/verdict.hpp"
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

/// Factors d with max_j |d_i K_ij d_j| close to 1 in every row of K = A - s B.
template <class T>
std::vector<double> equilibration(const ShiftedPencil<T>& pencil, double s);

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
/// more. fac: an object analysed on the problem; Ctx::held says what it holds afterwards. Not
/// certain: an eigenvalue lies within that accuracy at s, or the memory budget leaves no room.
template <class T>
CheckedCount check_count(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac,
                         double s, index_t nu);

/// N(s) without error under the same assumption about factorizations as bracketed_count()
/// (evidence.hpp), also next to eigenvalues, where that finds two different counts: K bordered with
/// the vectors on which it is small,
///   G = [K V; V^H 0],  N(s) = the negative eigenvalues of G less those of (V^H K^-1 V)^-1 (-1).
/// Those of G are counted twice, for G - 2 T and G + 2 T, T from count_moves(). Two counts that
/// agree also bound G^-1, by T^-1 in the sense of quadratic forms, and with it the error of the
/// small matrix, which follows from solves refined in double-double arithmetic: its signs are
/// certain, or there is no count.
/// One factorization at s, and an analysis and two factorizations for G; where 8 vectors are not
/// enough, G once more with 32 and with 128. fac as for check_count().
template <class T>
std::optional<CountRecord> bordered_count(Ctx& c, const ShiftedPencil<T>& pencil,
                                          SparseFactorization<T>& fac, double s);

}  // namespace hs::driver
