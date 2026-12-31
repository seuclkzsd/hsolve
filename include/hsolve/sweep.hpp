// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Parameter sweeps (module src/sweep; DESIGN §3.11, docs/SWEEP.md): a sequence of problems whose
// matrices have the same pattern and other values - a band diagram, a scan over a length or a
// permittivity. Two things are kept from one point to the next: the symbolic analysis, and the
// eigenvectors, which go into the start block of the next iteration (nearest targets with a
// completeness check) together with a random part. Nothing else is: every point factorizes, counts and checks its own matrices, and its
// report means what a report of hs::solve means.
// Scalar set: T in {double, cplx}.
#pragma once

#include <memory>
#include <string>

#include "hsolve/log.hpp"
#include "hsolve/solver.hpp"
#include "hsolve/sparse.hpp"
#include "hsolve/types.hpp"

namespace hs {

/// Not thread-safe; one object per sequence. MUMPS runs one factorization at a time in a process
/// (DESIGN §3.4): points side by side need processes (Python: hsolve.sweep).
template <class T>
class Sweep {
 public:
  Sweep();
  ~Sweep();
  Sweep(Sweep&&) noexcept;
  Sweep& operator=(Sweep&&) noexcept;

  /// hs::solve(a, b, cfg, log) for the next point; the target and every other option may differ
  /// from the point before. The analysis is made anew where the one at hand does not fit: another
  /// order, pattern, type of problem, thread count or option of the factorization. A point that
  /// reused something and failed - an error, or a report without success - is solved once more, in
  /// full and without anything of the earlier points; that result (or error) is the point's.
  /// report.sweep tells what was reused and why not. a and b are only read; copies of them, the
  /// analysis and the vectors stay in memory until the next point, reset() or the destructor.
  Solution<T> solve(const CsrMatrix<T>& a, const non_deduced_t<CsrMatrix<T>>* b,
                    const SolverConfig& cfg, Logger* log = nullptr);

  /// Forgets the earlier points and frees their memory. why: report.sweep.new_analysis of the next.
  void reset(const std::string& why = "first point");

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace hs
