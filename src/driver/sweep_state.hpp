// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// What a parameter sweep keeps from one point to the next (hs::Sweep, include/hsolve/sweep.hpp;
// DESIGN §3.11): the matrices and the pencil at fixed addresses, the symbolic analysis made for
// them, and the last eigenvectors. Nothing here says anything about a result: every point factorizes
// its own matrices, counts and checks as hs::solve does.
// Scalar set: T in {double, cplx}.
#pragma once

#include <memory>
#include <optional>
#include <string>

#include "driver/internal.hpp"
#include "hsolve/dense.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/solver.hpp"
#include "hsolve/sparse.hpp"

namespace hs::driver {

template <class T>
class SweepState {
 public:
  /// A point starts: until take(), nothing of the state is touched.
  void begin() { taken_ = reused_ = false; }
  bool taken() const { return taken_; }
  /// Takes over the matrices of a point (exactly Hermitian). If the analysis at hand was made for
  /// the same pattern, type, options and thread count, only their values are copied and `fac` stays;
  /// otherwise `fac` is empty afterwards, and vectors of another problem are gone. rep: which of the
  /// two, and why.
  const ShiftedPencil<T>& take(const CsrMatrix<T>& a, const CsrMatrix<T>* b, ProblemType type,
                               const SolverConfig& cfg, SweepReport& rep);
  const ShiftedPencil<T>& pencil() const { return *pencil_; }
  /// What the last point left for a point of order n; empty if it left nothing that fits. nullptr if
  /// the point has no completeness check: a start from old vectors can miss an eigenvalue that a
  /// random one finds, and nothing would notice it.
  Neighbour<T>* neighbour(index_t n, const SolverConfig& cfg);
  /// The report of the point is complete: the analysis stays for the next point if it can serve it
  /// (exact factors in core, a successful point). If the path of the target left nothing in
  /// neighbour(), the returned vectors start the next point.
  void finish(SolveReport& rep, const DenseMatrix<T>& returned);
  /// Forgets the analysis and the vectors; why: for the report of the next point.
  void forget(const std::string& why);

  /// Something of an earlier point went into the current one.
  bool reused() const { return reused_; }

  /// The main factorization object; analysed on the pencil of take() if it is not empty.
  std::unique_ptr<SparseFactorization<T>> fac;

 private:
  std::string mismatch(const CsrMatrix<T>& a, const CsrMatrix<T>* b, ProblemType type,
                       const SolverConfig& cfg) const;

  CsrMatrix<T> a_, b_;
  std::optional<ShiftedPencil<T>> pencil_;  ///< refers to a_, b_; so does fac
  ProblemType type_ = ProblemType::Auto;    ///< as known before the analysis
  SolverConfig cfg_;                        ///< of the analysis
  Neighbour<T> neighbour_;
  std::string why_none_ = "first point";
  bool taken_ = false, reused_ = false;
};

}  // namespace hs::driver
