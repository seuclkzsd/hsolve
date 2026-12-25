// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Which block boundaries of a block Lanczos run are tested for convergence ("Early stop" in
// block_lanczos.cpp). Module-internal (src/eigen); pure arithmetic, no timing enters.
//
// A test is a Rayleigh-Ritz step of the m x m projected matrix, O(m^3) in m but independent of the
// order n of the operator; a block step costs O(n). On small operators with many wanted pairs a
// test therefore costs as much as a step or more, and most tests come long before convergence. The
// schedule leaves out a test where both hold:
//   * the modelled test costs at least kMinTestCost of the least a block step can cost, and
//   * the largest estimate of the last test needs more blocks to fall below its threshold than
//     lie between: an estimate is assumed to fall by a factor kAssumedReduction per block, or by
//     kReductionMargin times the largest reduction per block this run has shown, if that is more.
// The next test is never more than kMaxTestDistance blocks after the last one. The solver always
// tests the end of a cycle (before a restart), whatever the schedule says.
//
// What this can and cannot do. A skipped test is only a stop that comes later: the test that ends a
// run is the same one, on a larger basis. If the wanted pairs converged faster than assumed, the
// run stops at the next tested boundary, at most kMaxTestDistance - 1 block steps later and never
// beyond the end of the cycle. (New copies of a multiple eigenvalue can enter by rounding in those
// steps; the run then goes on until they have converged, as it does whenever they show up.)
//
// Calibration (results/slices_small_windows.md). Reduction per block of the largest unconverged
// wanted estimate, 120 recorded runs of p = 4 and 8 (nev 3..200, n 2e3..1.1e5): from the first
// test to the end 9 at most, in a single step 174 at most and above 30 in 16 runs. Replayed on
// those histories, the schedule leaves out 37 % of the tests and adds no step to any run. Costs:
// tests of order 64..500 take 65 to 100 ns m^2 (complex: 150 to 270 ns m^2) by divide and conquer;
// the step is the least of the block-size rule's step model over all fills (block_rule.cpp), so on
// factors with more fill tests are left out although a step costs more than assumed here -
// harmless, as long as no step is added.
#pragma once

#include <algorithm>
#include <cmath>

#include "hsolve/types.hpp"

namespace hs::eigen_detail {

class ProbeSchedule {
 public:
  static constexpr double kMinTestCost = 0.25;
  static constexpr double kAssumedReduction = 30.0;
  static constexpr double kReductionMargin = 2.0;
  static constexpr index_t kMaxTestDistance = 4;

  ProbeSchedule() = default;
  /// Schedule of a run of width p on an operator of order n; `skip` = false: every boundary is due.
  ProbeSchedule(index_t n, index_t p, bool complex_scalars, bool skip)
      : n_(static_cast<double>(n) * (complex_scalars ? 2.0 : 1.0)),
        p_(static_cast<double>(p)),
        test_unit_(complex_scalars ? 200e-9 : 75e-9),
        skip_(skip) {}

  /// Whether the boundary after block step `step` (counted over all cycles) is to be tested.
  bool due(index_t step) const { return step >= next_; }

  /// Records the test after block step `step` (increasing from call to call) on a basis of m
  /// columns. excess: the largest ratio of an unconverged wanted estimate to its threshold. At or
  /// below 1, or not finite: the next boundary is due.
  void tested(index_t step, index_t m, double excess) {
    next_ = step + 1;
    if (!(excess > 1.0) || !std::isfinite(excess)) {
      last_excess_ = 0.0;
      return;
    }
    if (last_excess_ > 0.0 && step > last_step_) {
      const double blocks = static_cast<double>(step - last_step_);
      reduction_ =
          std::max(reduction_, kReductionMargin * std::pow(last_excess_ / excess, 1.0 / blocks));
    }
    last_excess_ = excess;
    last_step_ = step;
    if (!skip_ || test_seconds(m) < kMinTestCost * least_step_seconds(m)) return;
    const double blocks =
        std::min(std::log(excess) / std::log(reduction_), static_cast<double>(kMaxTestDistance));
    next_ = step + std::max<index_t>(1, static_cast<index_t>(blocks));
  }

  /// Modelled seconds of a test on m columns.
  double test_seconds(index_t m) const {
    return test_unit_ * static_cast<double>(m) * static_cast<double>(m);
  }
  /// Modelled least seconds of a block step on m columns: apply(p) of the block-size rule at the
  /// fill that minimizes it, 2 sqrt(kApplyPerEntry kApplyPerSmallFront) n + kApplyPerRhsRow n p,
  /// plus the orthogonalization against the basis.
  double least_step_seconds(index_t m) const {
    return n_ * (58.5e-9 + 8.69e-9 * p_ + 0.137e-9 * static_cast<double>(m) * p_);
  }

 private:
  double n_ = 0.0;
  double p_ = 1.0;
  double test_unit_ = 0.0;
  bool skip_ = false;
  index_t next_ = 0;       ///< first block step whose boundary is due
  index_t last_step_ = 0;  ///< block step of the last test, valid for last_excess_ > 0
  double last_excess_ = 0.0;
  double reduction_ = kAssumedReduction;  ///< assumed largest reduction per block
};

}  // namespace hs::eigen_detail
