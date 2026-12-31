// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// From the pairs of a search to a result: the verdict, what is done where it refuses, and the
// report (driver-internal; DESIGN §3.6-8e).
#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "driver/evidence.hpp"
#include "driver/internal.hpp"
#include "driver/verdict.hpp"
#include "hsolve/dense.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/solver.hpp"
#include "hsolve/sparse.hpp"
#include "hsolve/types.hpp"

namespace hs::driver {

/// How often each kind of work is done for one search after a refusal; all searches of a solve
/// together: kRetryWork factorizations.
struct SettleLimits {
  int orthonormalize = 1;
  int polish = 2;  ///< a factorization near the pairs whose values are not good enough
  int find = 2;    ///< a factorization and a deflated run where the counts show missing ones
  int count = 4;   ///< rounds of counts at the points that the verdict asks for (Verdict::ask)
  index_t missing = 64;  ///< no run for more missing eigenvalues than this or 4 k
};

/// The pairs of one search (those it returns, and Ctx::unreturned_* behind them), and the verdict
/// on them. judge() decides alone: this class only measures what it needs, takes the pairs that
/// belong to the target by their final values, and works on the reasons of a refusal. The pairs
/// that it changes are kept only if their bounds become better.
template <class T>
class Settlement {
 public:
  Settlement(Ctx& c, const ShiftedPencil<T>& pencil, SparseFactorization<T>& fac)
      : c_(c), pencil_(pencil), fac_(fac) {}

  /// Takes over the pairs of a search, judges them, and works on them within the limits. True: a
  /// success.
  bool settle(Solution<T>& sol, const SettleLimits& limits);
  /// Judges once more, with the counts made since.
  bool judge_again();
  bool success() const { return verdict_.success; }
  /// Another way of searching can help.
  bool worth_another() const;
  /// Hands the pairs back and writes the report: the only place that sets success, the
  /// certificate's passed, rigorous, failure_probability and statement, and every pair's report.
  void publish(Solution<T>& sol);

 private:
  using Columns = std::vector<index_t>;
  /// The pairs before others were added.
  struct Pairs {
    DenseMatrix<T> x;
    std::vector<double> value;
    Columns returned, others;
  };

  const CsrMatrix<T>& a() const { return pencil_.a(); }
  const CsrMatrix<T>* b() const { return pencil_.b(); }
  index_t size() const { return x_.cols() + others_x_.cols(); }
  const T* column(index_t j) const {
    return j < x_.cols() ? x_.col(j) : others_x_.col(j - x_.cols());
  }
  double value(index_t j) const { return bounds_.value[static_cast<std::size_t>(j)]; }

  void measure();
  bool choose();
  void judge_pairs();
  void judge_chosen();
  void keep_told();
  bool step(SettleLimits& left);
  bool loose() const;
  double wanted_error(std::size_t i) const;

  void join();
  bool orthonormalize();
  bool polish();
  bool polish_columns(const Columns& cols);
  bool find_missing(index_t missing);
  bool count_asked();
  bool count_at(double s);
  bool factors_at(double shift);
  double shift_beside(const Columns& cols) const;

  void place();
  void write_certificate();
  /// Handed over, returned or not.
  index_t pairs_between(double lower, double upper) const;
  void claim_known();

  Ctx& c_;
  const ShiftedPencil<T>& pencil_;
  SparseFactorization<T>& fac_;
  DenseMatrix<T> x_, others_x_;
  PairBounds bounds_;          ///< of all columns, those of x_ first
  Columns returned_, others_;  ///< the pairs that are judged
  std::unique_ptr<Pairs> before_find_;
  std::vector<std::pair<double, double>> claimed_;  ///< the windows that claim_known() exports
  VerdictInput input_;
  Verdict verdict_;
  bool judged_ = false;
  bool changed_ = false;  ///< the columns are not those that bounds_ is about
  std::string failure_;   ///< why there is no verdict
  double seconds_ = 0.0;
};

}  // namespace hs::driver
