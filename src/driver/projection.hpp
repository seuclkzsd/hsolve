// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Subspace projection, refinement and residual metrics used by the driver (driver-internal).
#pragma once

#include <vector>

#include "hsolve/dense.hpp"
#include "hsolve/sparse.hpp"
#include "hsolve/types.hpp"

namespace hs::driver {

/// Y = M * X for a block (M == nullptr means the identity: Y = X).
template <class T>
void apply_block(const CsrMatrix<T>* m, const DenseMatrix<T>& x, DenseMatrix<T>& y);

/// Per-pair residual metrics (docs/DESIGN.md §4.5).
struct PairMetrics {
  double abs_residual = 0.0;    ///< ||A x - lambda B x||_2
  double rel_residual = 0.0;    ///< abs / (|lambda| ||B x||_2), or abs / ||B x||_2 when lambda == 0
  double backward_error = 0.0;  ///< abs / ((||A||_2 + |lambda| ||B||_2) ||x||_2)
};

/// Metrics of column j of (AX, BX, X) with eigenvalue lambda (real or complex T/lambda mixes).
template <class T, class L>
PairMetrics pair_metrics(const T* ax, const T* bx, const T* x, index_t n, L lambda, double norm2_a,
                         double norm2_b);

/// An eigenvalue lies within this many residuals (in the norm scaled by diag(B)) of each computed
/// one: 1 for a diagonal B; a mass matrix is within a factor of 16 of its diagonal.
inline constexpr double kResidualReach = 4.0;

/// How far from l an eigenvalue can be, by the residual of the pair (l, x).
template <class T>
double residual_reach(index_t n, const T* x, const T* ax, const T* bx, double l,
                      const std::vector<double>& b_diag);

/// Columns of x reordered in place so that new column j = old column perm[j] (perm a permutation
/// of 0..m-1), using one n-vector of workspace (cycle following).
template <class T>
void permute_columns(DenseMatrix<T>& x, const std::vector<index_t>& perm);

/// Euclidean orthonormalization of the columns of W in place (CGS2); columns whose norm drops
/// below drop_tol * (original norm) are removed. Returns the number of kept columns (W resized).
template <class T>
index_t orthonormalize_columns(DenseMatrix<T>& w, double drop_tol = 1e-10);

/// Rayleigh-Ritz for a Hermitian-definite pencil restricted to span(X), rank-revealing: blocks
/// may hold dependent columns (the same eigenvector computed twice, columns collapsed by residual
/// correction). The B-Gram matrix X^H B X = V diag(mu) V^H is eigendecomposed, directions with
/// mu <= drop_tol * max(mu) are dropped, and (X^H A X) y = theta (X^H B X) y is solved on the
/// B-orthonormal basis X V_r diag(mu_r)^{-1/2}. X, AX, BX are replaced by the r <= m B-orthonormal
/// Ritz vectors (and their products), lambda by the r Ritz values ascending; returns r. With a
/// well-conditioned X^H B X this is the plain Rayleigh-Ritz (r = m). Cost O(n m^2 + m^3).
template <class T>
index_t rayleigh_ritz_definite(DenseMatrix<T>& x, DenseMatrix<T>& ax, DenseMatrix<T>& bx,
                                  std::vector<double>& lambda, double drop_tol);

/// The eigenvectors of a result are orthonormalized where max |X^H B X - I| exceeds the first
/// value; a result that exceeds the second is no success (docs/FORMATS.md §3). Windows of several
/// slices reach some 1e-10 in ordinary problems: pairs from two slices are orthogonal only as far
/// as their residuals make them.
inline constexpr double kOrthonormal = 1e-9;
inline constexpr double kOrthonormalLimit = 1e-8;
/// Pairs found by different runs, or corrected one by one, may be the same eigenvector twice: a
/// vector counts only if more than this fraction of its squared norm is left outside the span of
/// the more accurate ones.
inline constexpr double kDependentPart = 1e-4;

/// What orthonormalize_b() found and did.
struct Orthonormality {
  double loss = 0.0;             ///< max |x_i^H B x_j - delta_ij| over the columns as they were
  double left = 0.0;             ///< the same over the columns kept, as they are now
  std::vector<index_t> dropped;  ///< columns that lie in the span of those before them; unchanged
  bool changed = false;          ///< the columns kept were replaced
};

/// Makes the columns `order` of x B-orthonormal (b == nullptr: B = I) if max |X^H B X - I| over
/// them exceeds `allowed` - otherwise x stays bit for bit as it is - by Gram-Schmidt in the given
/// order, the most accurate vector first. Approximate eigenvectors of different eigenvalues are
/// orthogonal up to their errors, |x_i^H B x_j| <= (rho_i + rho_j) / |lambda_i - lambda_j| with the
/// residuals rho in the B^-1-norm, so an overlap is mostly the error of the less accurate one, and
/// projecting that one against the other removes it; a symmetric orthonormalization would give
/// half of it to each. Columns of which less than drop_tol of the squared norm is left are dropped:
/// the others number as many as the span has dimensions. x is changed in place, a block of rows at
/// a time; B X is formed a few columns at a time. Cost O(n m^2), and O(m^3) if x has to be changed.
template <class T>
Orthonormality orthonormalize_b(const CsrMatrix<T>* b, DenseMatrix<T>& x,
                                const std::vector<index_t>& order, double allowed, double drop_tol);

/// Replaces the B-orthonormal columns `cols` of x by the Ritz vectors of a in their span, in place
/// (a block of rows at a time), ascending from the first of them to the last. Errors of these
/// columns that are combinations of the others vanish. Cost O(n m^2 + m^3).
template <class T>
void ritz_vectors_b(const CsrMatrix<T>& a, DenseMatrix<T>& x, const std::vector<index_t>& cols);

}  // namespace hs::driver
