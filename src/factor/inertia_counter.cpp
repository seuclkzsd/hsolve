// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// InertiaCounter (include/hsolve/factor.hpp): inertia-only MUMPS instances (ICNTL(31)=1) that
// reuse the pivot order of an analysed SparseFactorization (PERM_IN, ICNTL(7)=1). The design
// choices and their measurements are in the class comment; the measurement program is
// bench/certpar_inertia.cpp.
#include <algorithm>
#include <cmath>
#include <memory>
#include <utility>
#include <vector>

#include "factor/complex_form.hpp"
#include "factor/mumps_factorization.hpp"
#include "hsolve/error.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/util.hpp"

namespace hs {

template <class T>
struct InertiaCounter<T>::Impl {
  const ShiftedPencil<T>* pencil = nullptr;
  FactorOptions options;          ///< resolved: fixed thread count, in-core, no BLR
  std::vector<int> pivot_order;   ///< the source's SYM_PERM (empty: options.ordering)
  std::unique_ptr<SparseFactorization<T>> dbl;  ///< deferred: at its first use
  std::unique_ptr<SparseFactorization<T>> sgl;  ///< created at the first single count
  InertiaCounterStats stats;

  void initialize(const FactorOptions& opts, bool defer_double_analysis) {
    options = opts;
    options.precision = FactorPrecision::Double;
    options.blr = false;
    options.blr_estimates = false;
    options.out_of_core = false;
    // L0-OpenMP factorizations must retain the thread count of their analysis.
    if (options.threads == 0) options.threads = max_threads();
    stats.reused_pivot_order = !pivot_order.empty();
    if (!defer_double_analysis) double_instance();
  }

  // An inertia-only instance analysed with the source's pivot order at (alpha, beta).
  template <class U>
  std::unique_ptr<SparseFactorization<T>> make_instance(double alpha, double beta) {
    auto f = std::make_unique<mumps::MumpsFactorization<T, U>>(options);
    f->set_discard_factors(true);
    f->set_pivot_order(pivot_order);
    f->analyze(*pencil, alpha, beta);
    ++stats.analyses;
    stats.analyze_s += f->stats().analyze_s;
    return f;
  }

  Inertia count_with(SparseFactorization<T>& f, double alpha, double beta, bool detection) {
    const double before = f.stats().factorize_s;
    f.set_null_pivot_detection(detection);
    // A singular K is reported through inertia().valid == false, never thrown.
    static_cast<void>(f.factorize(alpha, beta));
    ++stats.counts;
    stats.count_s += f.stats().factorize_s - before;
    stats.max_mb_used = std::max(stats.max_mb_used, f.stats().factor_mb_used);
    stats.workspace_retries = (dbl ? dbl->stats().workspace_retries : 0) +
                              (sgl ? sgl->stats().workspace_retries : 0);
    return f.inertia();
  }

  // The double-precision instance, analysed at the first call. Representative values: with a
  // given pivot order MUMPS needs them for nothing that changes the counts (no compressed 2x2
  // ordering; scaling ICNTL(8)=7 is recomputed per factorization).
  // Complex T: the Hermitian LDL^H whenever it can count in this process, also for a source in the
  // real embedding (BLR factors, for example): the pivot order serves both.
  SparseFactorization<T>& double_instance() {
    if (!dbl) {
      if constexpr (is_complex_v<T>) {
        if (mumps::resolve_complex_form(options).form == ComplexForm::Hermitian)
          dbl = make_instance<cplx>(1.0, 0.0);
      }
      if (!dbl) dbl = make_instance<double>(1.0, 0.0);
    }
    return *dbl;
  }

  // Takes the pencil and pivot order of a source that factorizes in the arithmetic U.
  template <class U>
  bool take_source(const SparseFactorization<T>& source) {
    const auto* f = dynamic_cast<const mumps::MumpsFactorization<T, U>*>(&source);
    if (f == nullptr) return false;
    pencil = f->pencil();
    pivot_order = f->pivot_order();
    return true;
  }
};

template <class T>
InertiaCounter<T>::InertiaCounter(const SparseFactorization<T>& analysed_source,
                                  const FactorOptions& options, bool defer_double_analysis)
    : impl_(std::make_unique<Impl>()) {
  Impl& m = *impl_;
  bool found = m.template take_source<double>(analysed_source) ||
               m.template take_source<float>(analysed_source);
  if constexpr (is_complex_v<T>) found = found || m.template take_source<cplx>(analysed_source);
  if (!found)
    HS_THROW(InvalidInput, "InertiaCounter: the source must come from make_mumps_factorization");
  if (m.pencil == nullptr)
    HS_THROW(InvalidInput, "InertiaCounter: the source factorization has not been analysed");
  m.initialize(options, defer_double_analysis);
}

template <class T>
InertiaCounter<T>::InertiaCounter(const ShiftedPencil<T>& pencil, std::vector<int> pivot_order,
                                const FactorOptions& options, bool defer_double_analysis)
    : impl_(std::make_unique<Impl>()) {
  impl_->pencil = &pencil;
  impl_->pivot_order = std::move(pivot_order);
  impl_->initialize(options, defer_double_analysis);
}

template <class T>
InertiaCounter<T>::~InertiaCounter() = default;

template <class T>
Inertia InertiaCounter<T>::count(double alpha, double beta, bool null_pivot_detection,
                                 FactorPrecision precision) {
  if (!std::isfinite(alpha) || !std::isfinite(beta))
    HS_THROW(InvalidInput, "InertiaCounter::count: non-finite alpha=" << alpha << ", beta=" << beta);
  Impl& m = *impl_;
  if (precision == FactorPrecision::Single) {
    if (!m.sgl) m.sgl = m.template make_instance<float>(alpha, beta);
    const Inertia in = m.count_with(*m.sgl, alpha, beta, null_pivot_detection);
    ++m.stats.single_counts;
    return in;
  }
  return m.count_with(m.double_instance(), alpha, beta, null_pivot_detection);
}

template <class T>
std::pair<Inertia, Inertia> InertiaCounter<T>::count_pair(double alpha1, double beta1, double alpha2,
                                                          double beta2, bool null_pivot_detection,
                                                          FactorPrecision precision) {
  Inertia first = count(alpha1, beta1, null_pivot_detection, precision);
  Inertia second = count(alpha2, beta2, null_pivot_detection, precision);
  return {first, second};
}

template <class T>
void InertiaCounter<T>::set_max_memory_mb(double mb) {
  if (!std::isfinite(mb) || mb < 0.0)
    HS_THROW(InvalidInput, "InertiaCounter::set_max_memory_mb: must be finite and >= 0, got " << mb);
  Impl& m = *impl_;
  if (m.dbl) m.dbl->set_max_memory_mb(mb);
  if (m.sgl) m.sgl->set_max_memory_mb(mb);
  m.options.max_memory_mb = mb;
}

template <class T>
FactorEstimate InertiaCounter<T>::estimate() const {
  return impl_->double_instance().estimate();
}

template <class T>
FactorEstimate InertiaCounter<T>::estimate(FactorPrecision precision) const {
  Impl& m = *impl_;
  if (precision != FactorPrecision::Single) return m.double_instance().estimate();
  if (!m.sgl) m.sgl = m.template make_instance<float>(1.0, 0.0);
  return m.sgl->estimate();
}

template <class T>
bool InertiaCounter<T>::double_analysed() const {
  return impl_->dbl != nullptr;
}

template <class T>
const InertiaCounterStats& InertiaCounter<T>::stats() const {
  return impl_->stats;
}

template <class T>
index_t InertiaCounter<T>::order() const {
  return impl_->pencil->order();
}

#define HS_INSTANTIATE_INERTIA_COUNTER(T) template class InertiaCounter<T>;
HS_FOR_EACH_SCALAR(HS_INSTANTIATE_INERTIA_COUNTER)
#undef HS_INSTANTIATE_INERTIA_COUNTER

}  // namespace hs
