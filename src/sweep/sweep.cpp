// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// hs::Sweep (include/hsolve/sweep.hpp; DESIGN §3.11): hs::solve with what the points before left
// behind (driver::SweepState), and a complete solve where that fails.
#include "hsolve/sweep.hpp"

#include <exception>
#include <string>
#include <utility>

#include "driver/helpers.hpp"
#include "driver/sweep_state.hpp"
#include "hsolve/error.hpp"
#include "hsolve/util.hpp"

namespace hs {

template <class T>
struct Sweep<T>::Impl {
  driver::SweepState<T> state;
  index_t points = 0;
};

template <class T>
Sweep<T>::Sweep() : impl_(std::make_unique<Impl>()) {}
template <class T>
Sweep<T>::~Sweep() = default;
template <class T>
Sweep<T>::Sweep(Sweep&&) noexcept = default;
template <class T>
Sweep<T>& Sweep<T>::operator=(Sweep&&) noexcept = default;

template <class T>
void Sweep<T>::reset(const std::string& why) {
  impl_->state.forget(why);
}

template <class T>
Solution<T> Sweep<T>::solve(const CsrMatrix<T>& a, const non_deduced_t<CsrMatrix<T>>* b,
                            const SolverConfig& cfg, Logger* log) {
  driver::SweepState<T>& state = impl_->state;
  const index_t point = impl_->points++;
  const Timer timer;
  std::string failure;
  state.begin();
  // An error before the state is touched says nothing about it: the next point can still use it.
  try {
    Solution<T> sol = driver::solve_with_helpers<T>(a, b, cfg, log, nullptr, &state);
    sol.report.sweep.point = point;
    if (!sol.report.sweep.reused()) return sol;
    if (sol.report.success && !cfg.sweep_fault_reject) return sol;
    failure = sol.report.success ? "fault injection" : "no success";
    if (!sol.report.warnings.empty()) failure += ": " + sol.report.warnings.back();
  } catch (const Error& e) {
    if (state.taken()) state.forget("the point before ended with an error");
    if (!state.reused()) throw;
    failure = std::string(to_string(e.code())) + ": " + e.what();
  } catch (const std::exception& e) {
    if (state.taken()) state.forget("the point before ended with an error");
    if (!state.reused()) throw;
    failure = e.what();
  }
  const double attempt_s = timer.seconds();
  state.forget("solved again in full after a failure");
  state.begin();
  if (log)
    log->event("sweep_fallback", {{"point", static_cast<std::int64_t>(point)},
                                  {"reason", failure},
                                  {"attempt_s", attempt_s}});
  try {
    Solution<T> sol = driver::solve_with_helpers<T>(a, b, cfg, log, nullptr, &state);
    SweepReport& r = sol.report.sweep;
    r.point = point;
    r.fallback = true;
    r.fallback_reason = failure;
    r.attempt_s = attempt_s;
    return sol;
  } catch (...) {
    if (state.taken()) state.forget("the point before ended with an error");
    throw;
  }
}

#define HS_INSTANTIATE_SWEEP(T) template class Sweep<T>;
HS_FOR_EACH_SCALAR(HS_INSTANTIATE_SWEEP)
#undef HS_INSTANTIATE_SWEEP

}  // namespace hs
