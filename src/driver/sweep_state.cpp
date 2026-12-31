// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// SweepState (sweep_state.hpp): when an analysis fits the matrices of the next point.
#include "driver/sweep_state.hpp"

#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <complex>
#include <string>
#include <vector>

#include "driver/internal.hpp"
#include "hsolve/types.hpp"
#include "hsolve/util.hpp"

namespace hs::driver {

namespace {

template <class V>
void copy_values(const std::vector<V>& from, std::vector<V>& to) {
  const auto n = static_cast<index_t>(from.size());
#pragma omp parallel for schedule(static)
  for (index_t i = 0; i < n; ++i) to[static_cast<std::size_t>(i)] = from[static_cast<std::size_t>(i)];
}

template <class T>
bool same_pattern(const CsrMatrix<T>& x, const CsrMatrix<T>& y) {
  return x.nrows == y.nrows && x.ncols == y.ncols && x.rowptr == y.rowptr && x.colind == y.colind;
}

// The real embedding of a complex matrix leaves out the real and imaginary parts that are zero at
// the analysis (src/factor/mumps_input.hpp): an analysis holds only for matrices with the same ones.
template <class T>
bool same_zero_parts(const CsrMatrix<T>& x, const CsrMatrix<T>& y) {
  bool same = true;
  const auto n = static_cast<index_t>(x.values.size());
#pragma omp parallel for reduction(&& : same) schedule(static)
  for (index_t i = 0; i < n; ++i) {
    const auto p = static_cast<std::size_t>(i);
    same = same && (std::real(x.values[p]) != 0.0) == (std::real(y.values[p]) != 0.0) &&
           (std::imag(x.values[p]) != 0.0) == (std::imag(y.values[p]) != 0.0);
  }
  return same;
}

}  // namespace

template <class T>
std::string SweepState<T>::mismatch(const CsrMatrix<T>& a, const CsrMatrix<T>* b, ProblemType type,
                                    const SolverConfig& cfg) const {
  if (a.nrows != a_.nrows) return "the order changed";
  if ((b != nullptr) != (pencil_->b() != nullptr)) return b ? "B is new" : "B is gone";
  if (type != type_) return "the type of the problem changed";
  if (factor_options_from(cfg, 0.0).threads != fac->options().threads)
    return "the thread count changed";
  if (cfg.ordering != cfg_.ordering || cfg.deterministic != cfg_.deterministic ||
      cfg.factor_precision != cfg_.factor_precision || cfg.blr != cfg_.blr ||
      cfg.out_of_core != cfg_.out_of_core)
    return "the options of the factorization changed";
  if (!same_pattern(a, a_)) return "the pattern of A changed";
  if (b && !same_pattern(*b, b_)) return "the pattern of B changed";
  if (fac->stats().complex_form == ComplexForm::RealEmbedding &&
      !(same_zero_parts(a, a_) && (!b || same_zero_parts(*b, b_))))
    return "a real or imaginary part became zero, or is no longer zero (real embedding)";
  return {};
}

template <class T>
const ShiftedPencil<T>& SweepState<T>::take(const CsrMatrix<T>& a, const CsrMatrix<T>* b,
                                            ProblemType type, const SolverConfig& cfg,
                                            SweepReport& rep) {
  taken_ = true;
  rep.active = true;
  rep.new_analysis = fac ? mismatch(a, b, type, cfg) : why_none_;
  reused_ = rep.analysis_reused = fac != nullptr && rep.new_analysis.empty();
  if (rep.analysis_reused) {
    copy_values(a.values, a_.values);
    if (b) copy_values(b->values, b_.values);
    return *pencil_;
  }
  if (fac) neighbour_ = {};
  fac.reset();
  pencil_.reset();
  a_ = a;
  b_ = b ? *b : CsrMatrix<T>{};
  pencil_.emplace(a_, b ? &b_ : nullptr);
  type_ = type;
  cfg_ = cfg;
  return *pencil_;
}

template <class T>
Neighbour<T>* SweepState<T>::neighbour(index_t n, const SolverConfig& cfg) {
  const bool checked = cfg.inertia_check != Toggle::Off && cfg.certificate != CertificateMode::Off;
  if (!checked || neighbour_.vectors.rows() != n) neighbour_ = {};
  if (!checked) return nullptr;
  reused_ = reused_ || neighbour_.vectors.cols() > 0;
  return &neighbour_;
}

template <class T>
void SweepState<T>::finish(SolveReport& rep, const DenseMatrix<T>& returned) {
  const bool inexact = rep.precision.fallback || (fac && inexact_factor(fac->options()));
  if (inexact && rep.sweep.analysis_reused) {
    rep.sweep.analysis_reused = false;
    rep.sweep.new_analysis = "factor_precision auto chose single precision";
  }
  if (!rep.success) return forget("the point before was not solved successfully");
  if (neighbour_.vectors.cols() == 0) neighbour_.vectors = returned;
  if (!fac) {
    why_none_ = "the point before kept no analysis";
  } else if (inexact) {
    fac.reset();
    why_none_ = "single-precision and BLR factors are analysed at every point";
  } else if (fac->options().out_of_core) {
    fac.reset();
    why_none_ = "factors out of core are analysed at every point";
  }
}

template <class T>
void SweepState<T>::forget(const std::string& why) {
  fac.reset();
  neighbour_ = {};
  why_none_ = why;
#if defined(__GLIBC__)
  malloc_trim(0);  // the next plan charges the memory in use
#endif
}

#define HS_INSTANTIATE_SWEEP_STATE(T) template class SweepState<T>;
HS_FOR_EACH_SCALAR(HS_INSTANTIATE_SWEEP_STATE)
#undef HS_INSTANTIATE_SWEEP_STATE

}  // namespace hs::driver
