// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// MUMPS-backed SparseFactorization (module-internal to src/factor). Declared here so that
// InertiaCounter (inertia_counter.cpp) can build inertia-only instances and reuse the pivot order
// of an analysed object; everything outside src/factor uses include/hsolve/factor.hpp.
// T in {double, cplx}: pencil scalar; U in {double, float, cplx}: MUMPS arithmetic (dmumps /
// smumps, and the Hermitian zmumps for complex T: complex_form.hpp says when).
#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "factor/mumps_api.hpp"
#include "factor/mumps_input.hpp"
#include "hsolve/factor.hpp"

namespace hs::mumps {

template <class T, class U>
class MumpsFactorization final : public SparseFactorization<T> {
 public:
  explicit MumpsFactorization(const FactorOptions& options);
  MumpsFactorization(const MumpsFactorization&) = delete;
  MumpsFactorization& operator=(const MumpsFactorization&) = delete;

  void analyze(const ShiftedPencil<T>& pencil, double alpha, double beta) override;
  FactorEstimate estimate() const override;
  bool factorize(double alpha, double beta) override;
  Inertia count(double alpha, double beta) override;
  bool has_inertia_only_count() const override;
  void solve(T* b, index_t nrhs, index_t ldb) override;
  Inertia inertia() const override { return inertia_; }
  void set_out_of_core(bool on) override { options_.out_of_core = on; }
  void set_max_memory_mb(double mb) override;
  bool release_factors() override;
  void set_null_pivot_detection(bool on) override { null_pivot_detection_ = on; }
  std::string write_factors_obstacle() const override;
  FactorFile write_factors(const std::string& path) const override;
  const FactorStats& stats() const override { return stats_; }
  void restart_statistics() override;
  const FactorOptions& options() const override { return options_; }
  index_t order() const override { return pencil_ ? pencil_->order() : 0; }

  // ---- module-internal extensions (InertiaCounter, compute_inertia) ----

  /// Inertia-only mode: MUMPS ICNTL(31)=1 ("discard factors"), which MUMPS reads at ANALYSIS
  /// (set before a factorization it has no effect: measured, factors and memory unchanged).
  /// Factorizations then keep only the active working memory (INFOG(21) -41..-61% on the 1e5
  /// cases) and run up to 23% faster (factor.hpp); solve() throws Internal (MUMPS would return
  /// INFO -44).
  /// Takes effect at the next analyze().
  void set_discard_factors(bool on) { discard_next_ = on; }
  bool factors_discarded() const { return discard_at_analysis_; }

  /// Why this object uses its form (FactorStats::complex_form_reason).
  void set_complex_form_reason(std::string reason) {
    stats_.complex_form_reason = std::move(reason);
  }

  /// Pivot order for the next analyze() (SparseFactorization::set_pivot_order).
  void set_pivot_order(std::vector<int> order) override { pivot_order_in_ = std::move(order); }

  /// SYM_PERM of the last successful analysis (empty before one). Copied out of MUMPS right
  /// after JOB=1 (O(n)); reusing it skips the fill-reducing ordering (SCOTCH/METIS: 0.9-1.3 s
  /// on the 1e5 cases vs 0.03-0.05 s for an analysis given the order) at the price of a little
  /// more fill (factor.hpp: +0.4..3.4% entries on the 1e5 cases).
  const std::vector<int>& pivot_order() const override { return pivot_order_out_; }

  /// The analysed pencil (nullptr before a successful analyze()).
  const ShiftedPencil<T>* pencil() const { return pencil_; }

  // ---- measurement hooks (bench/factspeed_*.cpp; not used by the library) ----

  /// Controls written after hsolve's own before every later analyze() and factorize().
  void set_control_overrides(MumpsControlOverrides o) { overrides_ = std::move(o); }
  /// The MUMPS instance, for its INFOG / RINFOG / KEEP statistics after a job.
  const Instance<U>& instance() const { return mumps_; }

 private:
  // MUMPS factorizes the real embedding of a complex K, of order 2n (else K itself).
  static constexpr bool kEmbedded = Input<T, U>::kEmbedded;
  static constexpr int kEmbeddingFactor = kEmbedded ? 2 : 1;
  // The Hermitian LDL^H of a complex K. Entries and flops are then counted in real numbers and real
  // operations, as for every other object (FactorEstimate): a complex entry is two real numbers, a
  // complex multiply-add 8 real operations where MUMPS counts 2.
  static constexpr bool kHermitian = is_complex_v<U>;
  static constexpr int kRealPerEntry = kHermitian ? 2 : 1;
  static constexpr double kRealFlopsPerFlop = kHermitian ? 4.0 : 1.0;

  void configure_static_controls();
  /// `order` in the representation of this object's MUMPS matrix
  /// (SparseFactorization::pivot_order).
  static std::vector<int> converted_order(std::vector<int> order, index_t n);
  /// ICNTL(7) for options().ordering (hsolve's own orderings reach MUMPS as PERM_IN: ICNTL(7)=1).
  int mumps_ordering() const {
    return options_.ordering == kOrderingNestedDissection ? 1 : options_.ordering;
  }
  bool read_factorization_info(bool mumps_singular);
  void apply_overrides();

  FactorOptions options_;
  Instance<U> mumps_;
  const ShiftedPencil<T>* pencil_ = nullptr;
  std::unique_ptr<Input<T, U>> input_;
  FactorStats stats_;
  Inertia inertia_;
  bool blr_at_analysis_ = false;
  bool factorized_ = false;
  bool holds_factors_ = false;  ///< a JOB=2 since the last analysis / release left factors behind
  double alpha_ = 0.0, beta_ = 0.0;  ///< K of the last factorize()
  int relax_pct_;  ///< current ICNTL(14): grows with workspace retries and is kept afterwards
  bool null_pivot_detection_ = true;  ///< ICNTL(24) for the next factorization
  bool discard_next_ = false;         ///< ICNTL(31) for the next analysis
  bool discard_at_analysis_ = false;  ///< ICNTL(31) of the current analysis
  std::vector<int> pivot_order_in_;   ///< PERM_IN for the next analysis (empty: ICNTL(7) ordering)
  std::vector<int> pivot_order_out_;  ///< SYM_PERM of the current analysis
  std::vector<int> blkptr_, blkvar_;  ///< ICNTL(15) blocks of the current analysis (embedding)
  MumpsControlOverrides overrides_;   ///< measurement hook (empty in the library)
};

}  // namespace hs::mumps
