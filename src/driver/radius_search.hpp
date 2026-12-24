// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Radius of the disk that a nearest target solves beside a zero band (driver-internal; DESIGN
// §3.6-9). definite.cpp counts the eigenvalues outside the band within a radius r of sigma by
// inertia; this file decides which radii are counted. Pure functions: the counts come from a
// callback, so the rule is tested on made-up spectra without a factorization.
//
// The disk must hold the k nearest eigenvalues, and every further one in it is computed too. The
// distance of the k-th can lie anywhere between the band's edge and the end of the spectrum - eight
// decades and more, with nothing in between that a count would show - so the search works on log r:
//   * the first radius comes from Ritz values (RadiusProblem::hints): the j-th nearest Ritz value
//     of a Krylov space is at least as far as the j-th nearest eigenvalue, so a disk around k of
//     them holds k eigenvalues, however rough they are; fewer of them are extrapolated by a power
//     law, and without any the search starts at the smallest radius allowed;
//   * a disk that is too small grows by factors 2, 4, 16, 256, ...;
//   * a disk that holds many more than k eigenvalues shrinks between the largest radius known to be
//     too small and the smallest one known to suffice: to the gap behind the k-th hint, then by
//     interpolation and bisection in turn, as long as the counts spent on it cost less than
//     computing the eigenvalues in excess.
// Every radius the search returns was counted (or lies between two counted ones that agree), so a
// wrong hint costs counts and never an eigenvalue.
#pragma once

#include <functional>
#include <vector>

#include "hsolve/types.hpp"

namespace hs::driver {

/// What is known before the first radius is counted.
struct RadiusProblem {
  index_t k = 1;       ///< eigenvalues wanted
  index_t total = 0;   ///< eigenvalues outside the band; the disk needs min(k, total) of them
  double least = 0.0;  ///< smallest radius allowed (> 0): the disk reaches past the band
  double reach = 0.0;  ///< estimate of a radius that holds the whole spectrum; may be wrong
  /// Eigenvalues whose computation costs as much as counting one radius (> 0).
  double slack = 1.0;
  /// Distances from sigma of Ritz values outside the band, any order; may be few, or wrong.
  std::vector<double> hints;
};

struct RadiusChoice {
  double r = 0.0;
  index_t inside = 0;  ///< eigenvalues within r; < min(k, total) only after kMaxRadii radii
  int radii = 0;       ///< radii counted
};

/// Radii counted at most. Growing from r0 to the distance d of the k-th eigenvalue takes 2, 3, 4,
/// 5, 6, 7 of them for log2(d / r0) = 1, 3, 7, 15, 31, 47, and one more each where a power law
/// through few eigenvalues or a wrong `reach` stops a step short (doubling: 1 + log2(d / r0)).
/// Shrinking ends when it no longer pays: 23 in all was the most in 2e5 random spectra. The limit
/// only ends a search on counts that contradict each other.
constexpr int kMaxRadii = 64;

/// The first radius: 10% beyond the min(k, total)-th hint or mid-way to the next distinct one,
/// whichever is nearer (the window end may become a shift: not on an eigenvalue, and not far beyond
/// it either); with fewer hints a power law through them, with none `least`. Never below `least`.
double first_radius(const RadiusProblem& p);

/// Searches a radius whose disk holds min(k, total) eigenvalues and few more. inside(r): the number
/// of eigenvalues outside the band within r of sigma (not decreasing in r); it is called for
/// distinct radii >= least only.
RadiusChoice search_radius(const RadiusProblem& p, const std::function<index_t(double)>& inside);

}  // namespace hs::driver
