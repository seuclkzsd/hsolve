// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// See settle.hpp.
#include "driver/settle.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <numeric>
#include <utility>

#include "driver/claim_export.hpp"
#include "driver/count_check.hpp"
#include "driver/projection.hpp"
#include "hsolve/eigen.hpp"
#include "linalg/blas_lapack.hpp"
#include "linalg/dense_ops.hpp"

namespace hs::driver {

namespace {

std::size_t at(index_t i) {
  return static_cast<std::size_t>(i);
}

/// Pairs beside the returned ones are facts only if they are as good as these.
constexpr double kOtherTol = 10.0;
/// Pairs that get an inverse step together, and how many such steps one polish() makes.
constexpr index_t kPolishColumns = 64;
constexpr int kPolishSteps = 4;
/// An eigenvalue this many times nearer to the shift than one of the pairs has further vectors that
/// would drown the pair.
constexpr double kPolishReach = 1e6;
/// Columns that an inverse step made dependent (the Gram matrix, relative).
constexpr double kDependent = 1e-12;
constexpr index_t kFindRestarts = 300;
constexpr std::uint64_t kFindSeed = 7000003;

bool has_any(const Verdict& v, std::initializer_list<Reason> reasons) {
  return std::any_of(reasons.begin(), reasons.end(), [&](Reason r) { return v.has(r); });
}

/// A pair this near to a counted end may lie on either side of it (assign_to_windows).
double near_end(double scale, double s, double width) {
  return std::isinf(s) ? 0.0 : 2.0 * end_resolution(scale, s, width);
}

double target_key(const Target& t, double l) {
  switch (t.mode) {
    case TargetMode::Nearest:
      return std::abs(l - t.sigma);
    case TargetMode::Largest:
      return -l;
    default:
      return l;
  }
}

/// w <- w - X (X^H B w), twice, for the columns `rest` of x.
template <class T, class Column>
void project_out(const CsrMatrix<T>* b, index_t n, const std::vector<index_t>& rest,
                 const Column& column, DenseMatrix<T>& w) {
  DenseMatrix<T> bw;
  for (int pass = 0; pass < 2; ++pass) {
    apply_block(b, w, bw);
#pragma omp parallel for schedule(dynamic)
    for (index_t j = 0; j < w.cols(); ++j)
      for (const index_t i : rest) {
        const T f = linalg::dot(n, column(i), bw.col(j));
        const T* x = column(i);
        T* y = w.col(j);
        for (index_t r = 0; r < n; ++r) y[r] -= f * x[r];
      }
  }
}

}  // namespace

// ------------------------------------------------------------------------------ the verdict

template <class T>
void Settlement<T>::measure() {
  const PhaseScope phase(c_.clock, Phase::Verify);
  std::vector<double> lambda = bounds_.value;
  const Proofs& p = proofs(c_, a(), b());
  bounds_ = bound_pairs(a(), b(), p.usable, lambda, {&x_, &others_x_}, c_.rep.norm2_a,
                        c_.rep.norm2_b, /*at_quotients=*/true);
  changed_ = false;
}

// Which pairs are returned, and in which order: by the values as they are now. True: the choice has
// changed.
template <class T>
bool Settlement<T>::choose() {
  const Target& t = c_.cfg.target;
  const Columns before = returned_, before_others = others_;
  const double half = input_.zero_half_width;
  const auto& band = c_.evidence.band;
  const auto is_zero = [&](double l) {
    return half >= 0.0 && (std::abs(l) <= half || (band && l > band->lower && l < band->upper));
  };
  Columns all = returned_;
  all.insert(all.end(), others_.begin(), others_.end());
  std::stable_sort(all.begin(), all.end(), [&](index_t p, index_t q) {
    return target_key(t, value(p)) < target_key(t, value(q));
  });
  Columns chosen, rest;
  if (t.mode != TargetMode::Interval) {
    for (const index_t j : all)
      (static_cast<index_t>(chosen.size()) < t.k && !is_zero(value(j)) ? chosen : rest)
          .push_back(j);
  } else {
    // Out only what lies outside for certain, or may do so and does not lie inside by more than is
    // allowed.
    std::vector<double> error(at(size()), kInf);
    if (verdict_.error.size() == before.size() + before_others.size()) {
      for (std::size_t i = 0; i < before.size(); ++i) error[at(before[i])] = verdict_.error[i];
      for (std::size_t i = 0; i < before_others.size(); ++i)
        error[at(before_others[i])] = verdict_.error[before.size() + i];
    }
    const double width = t.upper - t.lower;
    for (const index_t j : all) {
      const double l = value(j), e = error[at(j)];
      const auto beyond = [&](double end, double dir) {  // dir: out of the interval
        const double tie = std::max(kVerdictTie * std::abs(end), input_.zero_unit);
        const double outer = dir * (l - end);
        return outer > e || (outer + e > tie && e - outer <= std::min(tie, kVerdictOpen * width));
      };
      const bool out = is_zero(l) || (l < t.lower && beyond(t.lower, -1.0)) ||
                       (l > t.upper && beyond(t.upper, 1.0));
      (out ? rest : chosen).push_back(j);
    }
  }
  returned_ = std::move(chosen);
  others_ = std::move(rest);
  return returned_ != before || others_ != before_others;
}

// What the verdict has told from zero stays so, whatever a later step does to the pairs. Only the
// values are kept that one of an error of a zero unit could be taken for, and not those that are
// zeros for the entries of A.
template <class T>
void Settlement<T>::keep_told() {
  if (verdict_.success || !input_.weight_proven) return;
  std::vector<ToldValue>& told = c_.evidence.told;
  for (std::size_t i = 0; i < verdict_.error.size() && i < input_.lambda.size(); ++i) {
    const double l = input_.lambda[i], e = verdict_.error[i];
    if (!(std::abs(l) > e && std::abs(l) - e <= 2.0 * input_.zero_unit)) continue;
    if (zero_by_entries(input_, i, e)) continue;
    if (std::none_of(told.begin(), told.end(),
                     [&](const ToldValue& t) { return t.value == l && t.error <= e; }))
      told.push_back({l, e});
  }
}

template <class T>
void Settlement<T>::judge_chosen() {
  const Proofs& p = proofs(c_, a(), b());
  const SolveReport& rep = c_.rep;
  Columns all = returned_;
  all.insert(all.end(), others_.begin(), others_.end());
  PairBounds of = bounds_.of(all);
  input_.returned = static_cast<index_t>(returned_.size());
  input_.lambda = std::move(of.value);
  input_.backward_error = std::move(of.backward_error);
  input_.residual = std::move(of.residual);
  input_.defect = std::move(of.defect);
  input_.entries = std::move(of.entries);
  input_.gram = of.gram;
  input_.overlap = of.overlap;
  input_.zero_unit = p.zero_unit;
  input_.weight_proven = p.weight.proven;
  input_.counting = rep.certificate.performed || !c_.evidence.counts.empty();
  if (c_.cfg.certificate == CertificateMode::Off || c_.cfg.inertia_check == Toggle::Off)
    input_.counting = rep.certificate.performed;
  input_.counts = c_.evidence.counts;
  for (CountRecord& r : input_.counts)
    if (r.error < 0.0 && r.maker != CountMaker::Single && r.nu >= 0) r.error = p.errors(r.s);
  input_.band = c_.evidence.band;
  input_.told = c_.evidence.told;
  // Counts say more than a cleared radius, where there are enough of them.
  input_.cleared.reset();
  if (c_.evidence.cleared && !input_.counts.empty()) {
    verdict_ = judge(input_);
    if (verdict_.success) return;
  }
  input_.cleared = c_.evidence.cleared;
  verdict_ = judge(input_);
  keep_told();
}

// The errors of the values say which of them belong to an interval, and the choice changes nothing
// about the errors but where a pair is left out for good: two rounds settle it.
template <class T>
void Settlement<T>::judge_pairs() {
  const PhaseScope phase(c_.clock, Phase::Verify);
  verdict_ = Verdict{};
  choose();
  judge_chosen();
  for (int round = 0; round < 2 && choose(); ++round) judge_chosen();
}

template <class T>
bool Settlement<T>::judge_again() {
  if (!judged_) return false;
  const Timer timer;
  judge_pairs();
  seconds_ += timer.seconds();
  return verdict_.success;
}

template <class T>
bool Settlement<T>::worth_another() const {
  return judged_ && !verdict_.success && input_.counting && input_.weight_proven &&
         !c_.search.gave_up && !inexact_factor(fac_.options()) &&
         !has_any(verdict_, {Reason::NoCount});
}

template <class T>
bool Settlement<T>::settle(Solution<T>& sol, const SettleLimits& limits) {
  const Timer timer;
  const SolverConfig& cfg = c_.cfg;
  x_ = std::move(sol.eigenvectors);
  others_x_ = std::move(unreturned_vectors<T>(c_));
  bounds_ = PairBounds{};
  bounds_.value = std::move(sol.eigenvalues);
  bounds_.value.insert(bounds_.value.end(), c_.unreturned_lambda.begin(),
                       c_.unreturned_lambda.end());
  if (others_x_.cols() == 0) others_x_.resize(pencil_.order(), 0);
  c_.unreturned_lambda.clear();
  input_ = VerdictInput{};
  input_.target = cfg.target;
  input_.order = pencil_.order();
  input_.tol = cfg.tol;
  input_.value_tol = cfg.value_tol;
  input_.zero_half_width = cfg.zero_filter_tol >= 0.0 ? cfg.zero_filter_tol * c_.rep.scale : -1.0;
  returned_.resize(at(x_.cols()));
  std::iota(returned_.begin(), returned_.end(), index_t{0});
  others_.clear();
  try {
    // Only the pairs are needed now; what the counts have left of the factors would add to them.
    if (!c_.claim && fac_.inertia().valid && fac_.release_factors()) c_.held = FactorHeld{};
    measure();
    for (index_t j = x_.cols(); j < size(); ++j)
      if (std::isfinite(value(j)) && bounds_.backward_error[at(j)] <= kOtherTol * cfg.tol &&
          bounds_.overlap_with(j, returned_) <= kVerdictOverlap &&
          bounds_.overlap_with(j, others_) <= kVerdictOverlap)
        others_.push_back(j);
    judged_ = true;
    judge_pairs();
    SettleLimits left = limits;
    constexpr int kSteps = 10;
    if (input_.counting && input_.weight_proven && !c_.search.gave_up)
      for (int i = 0; i < kSteps && !verdict_.success; ++i)
        if (!step(left)) break;
    // What was found in vain may be worse than what the search has returned.
    if (!verdict_.success && before_find_) {
      changed_ = true;
      x_ = std::move(before_find_->x);
      others_x_.resize(pencil_.order(), 0);
      bounds_.value = std::move(before_find_->value);
      returned_ = std::move(before_find_->returned);
      others_ = std::move(before_find_->others);
      measure();
      judge_pairs();
    }
    before_find_.reset();
  } catch (const Error& e) {
    if (!count_failure(e)) throw;
    judged_ = false;
    failure_ = e.what();
  } catch (const std::bad_alloc&) {
    judged_ = false;
    failure_ = "allocation failure (std::bad_alloc)";
  }
  if (!judged_) verdict_ = Verdict{};
  seconds_ += timer.seconds();
  return verdict_.success;
}

// ------------------------------------------------------------------------------ after a refusal

/// The error that a value should not exceed for the sentence about the target to depend on it.
/// i: of the pairs in the order of the verdict, the returned ones first.
template <class T>
double Settlement<T>::wanted_error(std::size_t i) const {
  const bool ours = i < returned_.size();
  const index_t j = ours ? returned_[i] : others_[i - returned_.size()];
  const double error = i < verdict_.error.size() ? verdict_.error[i] : kInf;
  const double around =
      c_.cfg.target.mode == TargetMode::Nearest ? std::abs(c_.cfg.target.sigma) : 0.0;
  const double size = std::max({std::abs(value(j)), around, std::numeric_limits<double>::min()});
  double limit = 0.3 * c_.cfg.value_tol * size;
  if (ours) {  // one that cannot be told from zero is good enough within a zero unit
    if (i < verdict_.zero.size() && verdict_.zero[i] &&
        (error <= input_.zero_unit || zero_by_entries(input_, i, error)))
      limit = std::max(error, input_.zero_unit);
  } else if (std::abs(value(j)) <= input_.zero_unit) {
    limit = std::max(limit, 0.3 * input_.zero_unit);
  }
  if (has_any(verdict_, {Reason::Tie, Reason::Extra, Reason::LeftOut, Reason::Place, Reason::Short,
                         Reason::Count}))
    limit = std::min(limit, 0.1 * std::max(verdict_.allowed, input_.zero_unit));
  return limit;
}

template <class T>
bool Settlement<T>::loose() const {
  for (std::size_t i = 0; i < returned_.size() + others_.size() && i < verdict_.error.size(); ++i)
    if (!(verdict_.error[i] <= wanted_error(i))) return true;
  return false;
}

// One piece of work for the reasons of the refusal. False: there is none left.
template <class T>
bool Settlement<T>::step(SettleLimits& left) {
  const Verdict& v = verdict_;
  const auto attempt = [&](const char* name, int& budget, const auto& work) {
    --budget;
    bool changed = false;
    std::string why;
    std::string reasons;
    for (const Reason r : v.reasons)
      reasons += (reasons.empty() ? "" : "+") + std::string(reason_code(r));
    try {
      changed = work();
    } catch (const Error& e) {
      if (e.code() == Error::Code::Internal || changed_) throw;
      why = e.what();
      c_.held = FactorHeld{};
    } catch (const std::bad_alloc&) {
      if (changed_) throw;
      why = "allocation failure (std::bad_alloc)";
      c_.held = FactorHeld{};
    }
    if (!changed && (!why.empty() || &budget != &left.count)) budget = 0;
    c_.search.steps.push_back(name);
    event(c_, "settle",
          {{"step", std::string(name)},
           {"for", reasons},
           {"changed", changed},
           {"success", verdict_.success},
           {"failure", why},
           {"factorizations", static_cast<std::int64_t>(c_.retry_work)}});
  };
  const bool exact = !inexact_factor(fac_.options());
  if (has_any(v, {Reason::NotFinite, Reason::Weight}) || c_.retry_work >= kRetryWork) return false;
  if (has_any(v, {Reason::Dependent, Reason::Orthonormality}) && left.orthonormalize > 0) {
    attempt("orthonormalize", left.orthonormalize, [&] { return orthonormalize(); });
    return true;
  }
  if (exact && left.polish > 0 &&
      (v.has(Reason::Residual) || (has_any(v, {Reason::Accuracy, Reason::Tie, Reason::Extra,
                                               Reason::LeftOut, Reason::Place}) &&
                                   loose()))) {
    attempt("polish", left.polish, [&] { return polish(); });
    return true;
  }
  const index_t missing =
      std::max(v.missing, v.has(Reason::Number) ? input_.target.k - input_.returned : index_t{0});
  const bool can_find = exact && left.find > 0 && missing > 0 &&
                        missing <= std::max(left.missing, 4 * input_.target.k);
  if (can_find && has_any(v, {Reason::Cluster, Reason::Number})) {
    attempt("find", left.find, [&] { return find_missing(missing); });
    return true;
  }
  if (left.count > 0 && !v.ask.empty()) {
    attempt("count", left.count, [&] { return count_asked(); });
    return true;
  }
  if (can_find) {
    attempt("find", left.find, [&] { return find_missing(missing); });
    return true;
  }
  if (exact && left.polish > 0 && loose()) {
    attempt("polish", left.polish, [&] { return polish(); });
    return true;
  }
  return false;
}

/// All pairs in one block, those returned first.
template <class T>
void Settlement<T>::join() {
  if (others_x_.cols() == 0) return;
  append_columns(x_, others_x_);
  others_x_.resize(pencil_.order(), 0);
}

template <class T>
bool Settlement<T>::orthonormalize() {
  join();
  Columns order = returned_;
  order.insert(order.end(), others_.begin(), others_.end());
  std::stable_sort(order.begin(), order.end(), [&](index_t p, index_t q) {
    return bounds_.abs_residual[at(p)] < bounds_.abs_residual[at(q)];
  });
  changed_ = true;
  const Orthonormality found =
      orthonormalize_b(b(), x_, order, /*allowed=*/kOrthonormal, kDependentPart);
  if (!found.changed) {
    changed_ = false;
    return false;
  }
  const auto dropped = [&](index_t j) {
    return std::find(found.dropped.begin(), found.dropped.end(), j) != found.dropped.end();
  };
  for (Columns* list : {&returned_, &others_, &order})
    list->erase(std::remove_if(list->begin(), list->end(), dropped), list->end());
  ritz_vectors_b(a(), x_, order);
  orthonormalize_b(b(), x_, order, kInf, kDependentPart);
  // The Ritz vectors lie in the columns in ascending order: any value will do, the quotients of the
  // vectors replace it.
  measure();
  judge_pairs();
  return true;
}

// A shift for the inverse step of these pairs (ascending): the factors that are held, or the
// search's own shift, if it lies among them and not next to one; else the widest gap beside or
// between them.
template <class T>
double Settlement<T>::shift_beside(const Columns& cols) const {
  const double lo = value(cols.front()), hi = value(cols.back());
  const double size = std::max(std::abs(lo), std::abs(hi));
  const double reach = std::max(hi - lo, 1e-2 * size);
  const auto near = [&](double s) {
    if (!(s >= lo - reach && s <= hi + reach)) return false;
    double least = kInf;
    for (const Columns* list : {&returned_, &others_})
      for (const index_t j : *list) least = std::min(least, std::abs(value(j) - s));
    least = std::max(least, 4.0 * std::numeric_limits<double>::epsilon() * std::abs(s));
    return std::max(std::abs(hi - s), std::abs(lo - s)) <= kPolishReach * least;
  };
  if (std::isfinite(c_.held.shift) && near(c_.held.shift) && fac_.inertia().valid)
    return c_.held.shift;
  if (c_.cfg.target.mode == TargetMode::Nearest && near(c_.rep.sigma_used))
    return c_.rep.sigma_used;
  double best = 0.0, shift = hi + 1e-3 * std::max(size, input_.zero_unit);
  for (std::size_t i = 1; i < cols.size(); ++i) {
    const double p = value(cols[i - 1]), q = value(cols[i]);
    if (q - p > best && q - p > 1e-3 * size) {
      best = q - p;
      shift = p + 0.5 * (q - p);
    }
  }
  return shift;
}

template <class T>
bool Settlement<T>::factors_at(double shift) {
  if (fault(c_.cfg, kFaultRefactorization))
    throw_injected_fault(c_.cfg, kFaultRefactorization, "factorization after a refusal");
  if (c_.held.shift == shift && fac_.inertia().valid) return true;
  ++c_.retry_work;
  return try_refactorize_at(c_, fac_, shift, /*detection_off=*/true);
}

// One inverse step for these columns, made orthogonal to all others, and Rayleigh-Ritz. Kept if the
// bounds of their errors become smaller.
template <class T>
bool Settlement<T>::polish_columns(const Columns& cols) {
  const index_t n = pencil_.order(), m = static_cast<index_t>(cols.size());
  const double shift = shift_beside(cols);
  if (!factors_at(shift)) {
    event(c_, "settle_polish", {{"sigma", shift}, {"singular", true}});
    return false;
  }
  const auto worst = [&] {
    double most = 0.0;
    for (std::size_t i = 0; i < returned_.size() + others_.size(); ++i) {
      const index_t j = i < returned_.size() ? returned_[i] : others_[i - returned_.size()];
      if (std::find(cols.begin(), cols.end(), j) == cols.end()) continue;
      const double e = i < verdict_.error.size() ? verdict_.error[i] : kInf;
      most = std::max(most, std::isfinite(e) ? e / wanted_error(i) : kInf);
      if (!(bounds_.backward_error[at(j)] <= c_.cfg.tol)) most = kInf;
    }
    return most;
  };
  const double before = worst();
  Block<T> was, now;
  was.x.resize(n, m);
  for (index_t j = 0; j < m; ++j) std::copy_n(x_.col(cols[at(j)]), n, was.x.col(j));
  now.x.resize(n, m);
  {
    const PhaseScope phase(c_.clock, Phase::Iterate);
    DriverShiftInvert<T> op(c_.cfg, fac_, pencil_, shift);
    op.apply(was.x.data(), was.x.ld(), now.x.data(), now.x.ld(), m);
  }
  c_.rep.op_applies += m;
  for (index_t j = 0; j < m; ++j) {
    const double f = 1.0 / linalg::norm2(n, now.x.col(j));
    if (!std::isfinite(f)) return false;
    linalg::scal(n, T(f), now.x.col(j));
  }
  Columns rest;
  for (const Columns* list : {&returned_, &others_})
    for (const index_t j : *list)
      if (std::find(cols.begin(), cols.end(), j) == cols.end()) rest.push_back(j);
  project_out(b(), n, rest, [&](index_t j) { return x_.col(j); }, now.x);
  now.lambda.assign(at(m), 0.0);
  recompute_products(a(), b(), now);
  for (const DenseMatrix<T>* block : {&now.x, &now.ax, &now.bx})
    for (index_t j = 0; j < m; ++j)
      if (!std::isfinite(linalg::norm2(n, block->col(j)))) return false;
  if (rayleigh_ritz_definite(now.x, now.ax, now.bx, now.lambda, kDependent) != m) {
    event(c_, "settle_polish",
          {{"sigma", shift}, {"pairs", static_cast<std::int64_t>(m)}, {"dependent", true}});
    return false;
  }
  const PairBounds bounds = bounds_;
  const Verdict verdict = verdict_;
  const VerdictInput input = input_;
  const Columns returned = returned_, others = others_;
  changed_ = true;
  for (index_t j = 0; j < m; ++j) {
    std::copy_n(now.x.col(j), n, x_.col(cols[at(j)]));
    bounds_.value[at(cols[at(j)])] = now.lambda[at(j)];
  }
  measure();
  judge_pairs();
  const double after = worst();
  // The same eigenvalues: beside every group of the old values as many new ones.
  std::vector<double> old_value, old_residual;
  for (const index_t j : cols) {  // ascending
    old_value.push_back(bounds.value[at(j)]);
    old_residual.push_back(bounds.residual[at(j)]);
  }
  const std::vector<ValueGroup> old_groups = value_groups(old_value, old_residual, 0.0);
  const bool same = std::all_of(old_groups.begin(), old_groups.end(), [&](const ValueGroup& g) {
    return std::count_if(cols.begin(), cols.end(), [&](index_t j) {
             return value(j) + bounds_.residual[at(j)] >= g.lower &&
                    value(j) - bounds_.residual[at(j)] <= g.upper;
           }) >= g.size();
  });
  const bool kept = verdict_.success || (same && after < before);
  event(c_, "settle_polish",
        {{"sigma", shift},
         {"pairs", static_cast<std::int64_t>(m)},
         {"before", before},
         {"after", after},
         {"same", same},
         {"kept", kept}});
  if (kept) return true;
  for (index_t j = 0; j < m; ++j) std::copy_n(was.x.col(j), n, x_.col(cols[at(j)]));
  bounds_ = bounds;
  verdict_ = verdict;
  input_ = input;
  returned_ = returned;
  others_ = others;
  return false;
}

template <class T>
bool Settlement<T>::polish() {
  join();
  bool changed = false;
  std::vector<double> tried;
  for (int step = 0; step < kPolishSteps && !verdict_.success; ++step) {
    Columns all = returned_;
    all.insert(all.end(), others_.begin(), others_.end());
    std::vector<std::pair<double, index_t>> bad;  // value, column
    for (std::size_t i = 0; i < all.size(); ++i) {
      const index_t j = all[i];
      const double e = i < verdict_.error.size() ? verdict_.error[i] : kInf;
      if ((!(e <= wanted_error(i)) || !(bounds_.backward_error[at(j)] <= c_.cfg.tol)) &&
          std::none_of(tried.begin(), tried.end(), [&](double l) { return l == value(j); }))
        bad.emplace_back(value(j), j);
    }
    if (bad.empty()) break;
    // The first of them and the pairs beside it, up to the last one that fits.
    std::sort(bad.begin(), bad.end());
    std::sort(all.begin(), all.end(), [&](index_t p, index_t q) {
      return value(p) != value(q) ? value(p) < value(q) : p < q;
    });
    const auto first = std::find(all.begin(), all.end(), bad.front().second);
    auto last = first;
    for (const auto& [l, j] : bad) {
      const auto here = std::find(all.begin(), all.end(), j);
      if (here - first < kPolishColumns) last = here;
    }
    const Columns cols(first, last + 1);
    changed = polish_columns(cols) || changed;
    for (const index_t j : cols) tried.push_back(value(j));
  }
  return changed;
}

// A run for eigenvalues that the counts show and nobody has found, deflated by all pairs, with a
// shift where they are missing.
template <class T>
bool Settlement<T>::find_missing(index_t missing) {
  const index_t n = pencil_.order();
  const Target& t = c_.cfg.target;
  double lo = verdict_.missing_lower, hi = verdict_.missing_upper;
  if (!(verdict_.missing > 0)) lo = hi = t.mode == TargetMode::Nearest ? t.sigma : verdict_.far;
  const double used = c_.rep.sigma_used;
  double shift = t.mode == TargetMode::Nearest && used >= lo && used <= hi ? used
                 : std::isfinite(lo) && std::isfinite(hi)                  ? 0.5 * (lo + hi)
                 : std::isfinite(lo)                                       ? lo
                                                                           : hi;
  if (!std::isfinite(shift)) return false;
  // Beside the pairs that are known.
  double step = std::max(1e-6 * std::abs(shift), input_.zero_unit);
  if (std::isfinite(hi - lo)) step = std::max(step, 1e-4 * (hi - lo));
  for (int i = 0; i < 8; ++i) {
    bool free = true;
    for (index_t j = 0; j < size(); ++j) free = free && std::abs(value(j) - shift) > 0.5 * step;
    if (free) break;
    shift += step;
  }
  if (bounds_
          .of([&] {
            Columns all = returned_;
            all.insert(all.end(), others_.begin(), others_.end());
            return all;
          }())
          .overlap > kOrthonormal)
    orthonormalize();
  join();
  Columns all = returned_;
  all.insert(all.end(), others_.begin(), others_.end());
  std::sort(all.begin(), all.end());
  const auto d = static_cast<index_t>(all.size());
  const index_t nev = std::min<index_t>(n - d, missing + 2);
  if (nev <= 0) return false;
  // The basis, the deflated pairs, and the pairs once more for the case that this was in vain.
  const double need = static_cast<double>(n) * sizeof(T) *
                      (2.0 * static_cast<double>(d) + 8.0 * static_cast<double>(nev) + 48.0);
  if (need > 0.9 * budget_left(c_)) return false;
  if (!factors_at(shift)) return false;
  DenseMatrix<T> found;
  std::vector<double> values;
  {
    const PhaseScope phase(c_.clock, Phase::Iterate);
    DenseMatrix<T> deflation(n, d);
    for (index_t j = 0; j < d; ++j) std::copy_n(x_.col(all[at(j)]), n, deflation.col(j));
    DriverShiftInvert<T> op(c_.cfg, fac_, pencil_, shift);
    std::unique_ptr<CsrOperator<T>> b_op;
    if (b()) b_op = std::make_unique<CsrOperator<T>>(*b());
    KrylovSchurOptions<T> ko;
    ko.nev = nev;
    ko.ncv = 0;
    ko.max_restarts = std::min(kFindRestarts, c_.cfg.max_restarts);
    ko.tol = c_.cfg.tol * c_.cfg.inner_tol_factor;
    ko.seed = c_.cfg.seed + kFindSeed + c_.search.steps.size();
    ko.deflation = d > 0 ? &deflation : nullptr;
    ko.lead_nev = missing < nev ? missing : 0;
    HermitianEigResult<T> res =
        lanczos_krylov_schur<T>(op, b_op.get(), Which::LargestMagnitude, ko);
    c_.rep.restarts += res.restarts;
    c_.rep.op_applies += res.op_applies;
    found = std::move(res.vectors);
    for (const double th : res.theta) values.push_back(th != 0.0 ? shift + 1.0 / th : kInf);
  }
  const index_t old = x_.cols();
  if (!before_find_)
    before_find_ = std::make_unique<Pairs>(Pairs{x_, bounds_.value, returned_, others_});
  changed_ = true;
  append_columns(x_, found);
  bounds_.value.insert(bounds_.value.end(), values.begin(), values.end());
  measure();
  index_t added = 0;
  for (index_t j = old; j < size(); ++j)
    if (std::isfinite(value(j)) && bounds_.backward_error[at(j)] <= kOtherTol * c_.cfg.tol &&
        bounds_.overlap_with(j, returned_) <= kVerdictOverlap &&
        bounds_.overlap_with(j, others_) <= kVerdictOverlap) {
      others_.push_back(j);
      ++added;
    }
  event(c_, "find_missing",
        {{"shift", shift},
         {"missing", static_cast<std::int64_t>(missing)},
         {"found", static_cast<std::int64_t>(added)}});
  if (added == 0) return false;
  judge_pairs();
  return true;
}

// One factorization where the bound of its error is small against all that is near s; else, or
// where such a count was made in vain, two that enclose the error.
template <class T>
bool Settlement<T>::count_at(double s) {
  const PhaseScope phase(c_.clock, Phase::Certificate);
  const Proofs& p = proofs(c_, a(), b());
  const double error = p.errors(s);
  double room = kInf;
  for (const Columns* list : {&returned_, &others_})
    for (const index_t j : *list)
      room = std::min(room, std::abs(value(j) - s) - bounds_.residual[at(j)]);
  if (input_.band)
    room = std::min(room,
                    1e-3 * std::max(input_.zero_half_width, kVerdictBandUnits * input_.zero_unit));
  const auto& counts = c_.evidence.counts;
  const bool again =
      std::any_of(counts.begin(), counts.end(), [&](const CountRecord& r) { return r.s == s; });
  if (fac_.inertia().valid && fac_.release_factors()) c_.held = FactorHeld{};
  if (!again && error <= 0.25 * room && !inexact_factor(fac_.options())) {
    c_.held = FactorHeld{};
    ++c_.retry_work;
    fac_.set_null_pivot_detection(false);
    Inertia in;
    try {
      in = fac_.count(1.0, -s);
    } catch (...) {
      fac_.set_null_pivot_detection(true);
      throw;
    }
    fac_.set_null_pivot_detection(true);
    if (in.valid && in.zero == 0) {
      note_count(c_, s, in.neg, CountMaker::Main, false);
      return true;
    }
  }
  FactorOptions options = counter_options(c_, fac_, false);
  options.max_memory_mb = count_allowance_mb(c_, 0.0);
  // Next to an eigenvalue the two counts would differ.
  const std::vector<double> move = count_moves(pencil_, s);
  bool beside = false;
  for (const Columns* list : {&returned_, &others_})
    for (const index_t j : *list) {
      double moved = 0.0;
      for (index_t i = 0; i < pencil_.order(); ++i) moved += abs2(column(j)[i]) * move[at(i)];
      beside = beside || std::abs(value(j) - s) <= moved;
    }
  std::optional<CountRecord> found;
  if (!beside) {
    c_.retry_work += 2;
    found = bracketed_count(a(), b(), s, fac_.pivot_order(), options);
  }
  if (!found) found = bordered_count(c_, pencil_, fac_, s);
  // A count in vain is noted as well, without a number: the verdict asks for another point.
  c_.evidence.counts.push_back(found.value_or(CountRecord{s, -1, CountMaker::Counter, true, -1.0}));
  return found.has_value();
}

template <class T>
bool Settlement<T>::count_asked() {
  bool made = false;
  for (const double s : verdict_.ask)
    if (c_.retry_work < kRetryWork) made = count_at(s) || made;
  judge_pairs();
  return made;
}

// ------------------------------------------------------------------------------ the report

/// The columns in the order of the lists, the returned ones in x_, others_ in others_x_.
template <class T>
void Settlement<T>::place() {
  const index_t n = pencil_.order(), first = x_.cols();
  Columns all = returned_;
  all.insert(all.end(), others_.begin(), others_.end());
  if (judged_) {
    bounds_ = bounds_.of(all);
  } else {
    std::vector<double> values;
    for (const index_t j : all) values.push_back(value(j));
    bounds_ = PairBounds{};
    bounds_.value = std::move(values);
  }
  Columns in, out;  // columns of others_x_ that are returned; of x_ that are not
  for (const index_t j : returned_)
    if (j >= first) in.push_back(j);
  std::vector<char> stays(at(first), 0);
  for (const index_t j : returned_)
    if (j < first) stays[at(j)] = 1;
  for (index_t j = 0; j < first; ++j)
    if (!stays[at(j)]) out.push_back(j);
  const auto renumber = [&](index_t from, index_t to) {
    for (Columns* list : {&returned_, &others_})
      for (index_t& j : *list) j = j == from ? to : j == to ? from : j;
  };
  const std::size_t swaps = std::min(in.size(), out.size());
  for (std::size_t i = 0; i < swaps; ++i) {
    std::swap_ranges(x_.col(out[i]), x_.col(out[i]) + n, others_x_.col(in[i] - first));
    renumber(out[i], in[i]);
  }
  Columns kept_others;
  for (const index_t j : others_) kept_others.push_back(j);
  DenseMatrix<T> rest(n, static_cast<index_t>(kept_others.size()));
  for (std::size_t i = 0; i < kept_others.size(); ++i)
    std::copy_n(column(kept_others[i]), n, rest.col(static_cast<index_t>(i)));
  if (in.size() > swaps) {  // more than the search returned
    DenseMatrix<T> x(n, static_cast<index_t>(returned_.size()));
    for (std::size_t i = 0; i < returned_.size(); ++i)
      std::copy_n(column(returned_[i]), n, x.col(static_cast<index_t>(i)));
    x_ = std::move(x);
  } else {
    Columns order = returned_;
    std::vector<char> taken(at(first), 0);
    for (const index_t j : returned_) taken[at(j)] = 1;
    for (index_t j = 0; j < first; ++j)
      if (!taken[at(j)]) order.push_back(j);
    permute_columns(x_, order);
    x_.resize_cols(static_cast<index_t>(returned_.size()));
  }
  others_x_ = std::move(rest);
  std::iota(returned_.begin(), returned_.end(), index_t{0});
  std::iota(others_.begin(), others_.end(), static_cast<index_t>(returned_.size()));
}

template <class T>
index_t Settlement<T>::pairs_between(double lower, double upper) const {
  return static_cast<index_t>(
      std::count_if(input_.lambda.begin(), input_.lambda.end(),
                    [&](double l) { return l > lower && l < upper; }));
}

// The known part as a claim, between the counts that it was found from. A zero band inside of it is
// left out, and nothing of it is claimed: two windows, or one where nothing was counted in it.
template <class T>
void Settlement<T>::claim_known() {
  const Verdict& v = verdict_;
  const auto near = [&](double s) { return near_end(c_.rep.scale, s, v.upper - v.lower); };
  // dir: outward. Of several counts at one end that which leaves the least between them.
  const auto end = [&](double x, double dir) -> std::optional<ClaimEnd> {
    if (std::isinf(x)) return ClaimEnd{x, dir < 0.0 ? 0 : pencil_.order()};
    const CountRecord* found = nullptr;
    for (const CountRecord& r : input_.counts)
      if (r.error >= 0.0 && std::nextafter(r.s - dir * r.error, -dir * kInf) == x &&
          (!found || (dir < 0.0 ? r.nu > found->nu : r.nu < found->nu)))
        found = &r;
    if (!found) return std::nullopt;
    const bool crowded =
        std::any_of(input_.lambda.begin(), input_.lambda.end(),
                    [&](double l) { return std::abs(l - found->s) <= near(found->s); });
    return ClaimEnd{found->s, found->nu, crowded};
  };
  std::vector<std::pair<double, double>> parts;
  if (v.band && v.band->upper > v.lower && v.band->lower < v.upper) {
    const bool below = v.lower < v.band->lower, above = v.band->upper < v.upper;
    if (below && above && v.in_band == 0) {
      parts.emplace_back(v.lower, v.upper);
    } else {
      if (below) parts.emplace_back(v.lower, v.band->lower);
      if (above) parts.emplace_back(v.band->upper, v.upper);
    }
  } else {
    parts.emplace_back(v.lower, v.upper);
  }
  std::vector<ClaimWindow> windows;
  index_t pairs = 0;
  for (const auto& [lower, upper] : parts) {
    const auto lo = end(lower, -1.0), hi = end(upper, 1.0);
    if (!lo || !hi) {
      c_.claim->set_obstacle("an end of the certified range [" + fmt(lower) + ", " + fmt(upper) +
                             "] is not a point that was counted");
      return;
    }
    // Known with the errors of the counts, which widen the zero band; a claim has the counts alone.
    const index_t counted = hi->nu - lo->nu;
    const index_t there = pairs_between(lo->s - near(lo->s), hi->s + near(hi->s));
    if (there < counted) {
      c_.claim->set_obstacle(std::to_string(counted) + " eigenvalues are counted in [" +
                             fmt(lo->s) + ", " + fmt(hi->s) + "] and " + std::to_string(there) +
                             " pairs lie there: another eigenvalue lies within the rounding error "
                             "of a count at its ends");
      return;
    }
    windows.push_back({*lo, *hi});
    claimed_.emplace_back(lo->s - near(lo->s), hi->s + near(hi->s));
    pairs += counted;
  }
  const auto outside = std::count_if(
      input_.lambda.begin(), input_.lambda.begin() + input_.returned, [&](double l) {
        return std::none_of(windows.begin(), windows.end(), [&](const ClaimWindow& w) {
          return l > w.lower.s && l < w.upper.s;
        });
      });
  std::string note;
  if (outside > 0)
    note = std::to_string(outside) + " of the returned pairs lie outside of what is certified";
  c_.claim->set_windows(windows, pairs, note);
}

// The certificate states the search's window and numbers where the known part covers them, else the
// known part itself.
template <class T>
void Settlement<T>::write_certificate() {
  InertiaCertificate& cert = c_.rep.certificate;
  const Verdict& v = verdict_;
  // The search may have given up before its own check: the verdict rests on the counts.
  cert.performed = cert.performed || v.passed;
  cert.passed = v.passed;
  cert.rigorous = cert.passed && v.rigorous;
  cert.failure_probability = cert.passed ? v.failure_probability : 1.0;
  c_.certified.clear();
  claimed_.clear();
  const int open = cert.method == "exact" ? c_.search.not_counted : 0;
  bool nothing_beyond = false;
  if (!judged_) {
    cert.statement += (cert.statement.empty() ? "" : "; ") + std::string("NOT judged: ") + failure_;
    return;
  }
  if (!cert.passed) {
    // Found: what meets the tolerance.
    index_t found = 0;
    for (const Columns* list : {&returned_, &others_})
      for (const index_t j : *list)
        found += value(j) >= cert.lower && value(j) <= cert.upper &&
                         bounds_.backward_error[at(j)] <= residual_limit(c_.cfg.tol)
                     ? 1
                     : 0;
    cert.count_found = std::min(cert.count_found, found);
  } else {
    const auto error_at = [&](double s) {
      if (!std::isfinite(s)) return 0.0;
      double e = 0.0;
      for (const CountRecord& r : input_.counts)
        if (r.s == s && r.error > 0.0) e = std::max(e, r.error);
      return 1.01 * e + 1e-15 * std::abs(s);
    };
    const auto covered = [&](const SearchNote::Window& w) {
      const double lo = open < 0 ? -kInf : w.window.lower + error_at(w.window.lower),
                   hi = open > 0 ? kInf : w.window.upper - error_at(w.window.upper);
      if (w.partial) return true;
      // The errors of the counts can widen the zero band into the window: then a pair is missing.
      const double a = w.window.lower, b = w.window.upper;
      return pairs_between(a - near_end(c_.rep.scale, a, b - a),
                           b + near_end(c_.rep.scale, b, b - a)) >= w.window.count &&
             std::any_of(v.known.begin(), v.known.end(),
                         [&](const KnownPart& k) { return k.lower <= lo && k.upper >= hi; });
    };
    const auto& windows = c_.search.windows;
    // A window that a randomized check has cleared is not stated as the result of counts.
    const bool own = c_.search.complete && !windows.empty() &&
                     (cert.method != "randomized" || v.by_radius) &&
                     std::all_of(windows.begin(), windows.end(), covered);
    if (own) {
      // Of an end that was not counted, the pairs tell whether all of them lie on this side of it.
      double least = kInf, most = -kInf;
      for (std::size_t i = 0; open != 0 && i < v.error.size(); ++i) {
        least = std::min(least, value(static_cast<index_t>(i)) - v.error[i]);
        most = std::max(most, value(static_cast<index_t>(i)) + v.error[i]);
      }
      nothing_beyond = open < 0 ? least > cert.lower : open > 0 && most < cert.upper;
      if (open < 0 && !nothing_beyond) cert.lower = -kInf;
      if (open > 0 && !nothing_beyond) cert.upper = kInf;
      for (const SearchNote::Window& w : windows)
        c_.certified.push_back(open != 0 ? CertifiedWindow{cert.lower, cert.upper, w.window.count}
                                         : w.window);
      if (c_.search.claim) c_.search.claim();
    } else {
      for (const KnownPart& k : v.known)
        if (!v.band || k.upper <= v.band->lower || k.lower >= v.band->upper)
          c_.certified.push_back({k.lower, k.upper, k.pairs});
      if (c_.search.complete && windows.empty()) {  // the zero band covers what was asked for
        if (c_.search.claim) c_.search.claim();
      } else {
        cert.lower = v.lower;
        cert.upper = v.upper;
        cert.count_found = v.pairs;
        cert.count_inertia = v.rigorous && !v.by_radius ? v.pairs : -1;
        if (!v.by_radius) cert.method = "exact";
        if (c_.claim && !v.by_radius) claim_known();
      }
    }
  }
  if (v.status == VerdictStatus::NotCounted) cert.statement.clear();
  if (nothing_beyond)
    cert.statement += open < 0 ? "; nu(a) = 0 because nu(b) pairs are found, all above a"
                               : "; nu(b) = n because n - nu(a) pairs are found, all below b";
  cert.statement += (cert.statement.empty() ? "" : "; ") + v.statement;
}

template <class T>
void Settlement<T>::publish(Solution<T>& sol) {
  const Timer timer;
  SolveReport& rep = c_.rep;
  if (!judged_) others_.clear();
  place();
  rep.success = verdict_.success;
  rep.pairs.clear();
  const double limit = residual_limit(c_.cfg.tol);
  for (index_t j = 0; j < x_.cols(); ++j) {
    PairReport p;
    p.lambda_re = value(j);
    if (judged_) {
      p.abs_residual = bounds_.abs_residual[at(j)];
      p.rel_residual = bounds_.rel_residual[at(j)];
      p.backward_error = bounds_.backward_error[at(j)];
      p.accepted = p.backward_error <= limit;
    } else {
      p.abs_residual = p.rel_residual = p.backward_error = std::numeric_limits<double>::quiet_NaN();
    }
    if (at(j) < verdict_.value_error.size()) p.value_error = verdict_.value_error[at(j)];
    rep.pairs.push_back(p);
  }
  sol.eigenvalues.assign(bounds_.value.begin(), bounds_.value.begin() + x_.cols());
  write_certificate();
  const Target& t = c_.cfg.target;
  const auto returned = static_cast<index_t>(sol.eigenvalues.size());
  if (t.mode != TargetMode::Interval && returned < t.k)
    warn(c_, "only " + std::to_string(returned) + " of " + std::to_string(t.k) + " pairs found");
  if (t.mode == TargetMode::Interval) {
    const auto outside = std::count_if(others_.begin(), others_.end(), [&](index_t j) {
      return value(j) < t.lower || value(j) > t.upper;
    });
    if (outside > 0)
      warn(c_, std::to_string(outside) +
                   " eigenvalue(s) found between the ends of the interval and those of the "
                   "window [" +
                   fmt(rep.certificate.lower) + ", " + fmt(rep.certificate.upper) +
                   "] around it are not returned");
  }
  if (!verdict_.success) {
    for (const std::string& s : c_.search.doubts) warn(c_, s);
    std::string why = failure_.empty() ? std::string() : "not judged: " + failure_;
    for (const Reason r : verdict_.reasons)
      why += (why.empty() ? "" : "; ") + std::string(reason_code(r)) + ": " + reason_sentence(r);
    warn(c_, "no success: " + why);
  }
  // Behind the returned pairs: those of the certified windows (attach_subspace_bound) and of the
  // exported ones.
  Columns inside;
  for (index_t i = 0; i < others_x_.cols(); ++i) {
    const double l = value(x_.cols() + i);
    if (std::any_of(c_.certified.begin(), c_.certified.end(),
                    [&](const CertifiedWindow& w) { return l >= w.lower && l <= w.upper; }) ||
        std::any_of(claimed_.begin(), claimed_.end(),
                    [&](const auto& w) { return l >= w.first && l <= w.second; }))
      inside.push_back(i);
  }
  c_.unreturned_lambda.clear();
  DenseMatrix<T>& vectors = unreturned_vectors<T>(c_);
  vectors.resize(pencil_.order(), static_cast<index_t>(inside.size()));
  for (std::size_t i = 0; i < inside.size(); ++i) {
    c_.unreturned_lambda.push_back(value(x_.cols() + inside[i]));
    std::copy_n(others_x_.col(inside[i]), pencil_.order(), vectors.col(static_cast<index_t>(i)));
  }
  others_x_ = DenseMatrix<T>{};
  sol.eigenvectors = std::move(x_);
  seconds_ += timer.seconds();
  if (judged_) {
    record_verdict(c_, a(), b(), input_, verdict_, sol, seconds_);
  } else {
    rep.verdict = VerdictReport{};
    rep.verdict.statement = "not judged: " + failure_;
  }
}

template class Settlement<double>;
template class Settlement<cplx>;

}  // namespace hs::driver
