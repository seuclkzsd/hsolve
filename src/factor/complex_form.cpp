// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
#include "factor/complex_form.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <exception>
#include <mutex>
#include <string>
#include <vector>

#include "factor/mumps_api.hpp"
#include "factor/mumps_factorization.hpp"
#include "hsolve/error.hpp"
#include "hsolve/gpu.hpp"
#include "hsolve/sparse.hpp"

namespace hs::mumps {

namespace {

// Full storage of the Hermitian matrix with the given upper-triangle entries.
CsrMatrix<cplx> hermitian(index_t n, const std::vector<index_t>& i, const std::vector<index_t>& j,
                          const std::vector<cplx>& v) {
  std::vector<index_t> rows, cols;
  std::vector<cplx> vals;
  for (std::size_t k = 0; k < v.size(); ++k) {
    rows.push_back(i[k]), cols.push_back(j[k]), vals.push_back(v[k]);
    if (i[k] != j[k]) rows.push_back(j[k]), cols.push_back(i[k]), vals.push_back(std::conj(v[k]));
  }
  return csr_from_coo(n, n, rows, cols, vals);
}

// The grid system of probe_hermitian(): kSide^2 vertices, small Gaussian-integer couplings, every
// third diagonal entry zero and the others of both signs. A dense eigensolver (LAPACK) finds
// kGridNegatives negative eigenvalues, the smallest magnitude 0.015 and the largest 11.7.
constexpr index_t kSide = 9;
constexpr index_t kGridNegatives = 40;
CsrMatrix<cplx> grid_system() {
  std::uint32_t state = 2026;
  auto draw = [&] {                          // -3, -2, -1, 1, 2, 3
    state = state * 1664525u + 1013904223u;  // Numerical Recipes' linear congruential generator
    const int k = static_cast<int>((state >> 16) % 6u);
    return static_cast<double>(k < 3 ? k - 3 : k - 2);
  };
  std::vector<index_t> i, j;
  std::vector<cplx> v;
  auto add = [&](index_t a, index_t b, cplx x) { i.push_back(a), j.push_back(b), v.push_back(x); };
  for (index_t y = 0; y < kSide; ++y)
    for (index_t x = 0; x < kSide; ++x) {
      const index_t k = x + kSide * y;
      const double d = draw();
      if (k % 3 != 0) add(k, k, d);
      if (x + 1 < kSide) {
        const double re = draw(), im = draw();
        add(k, k + 1, {re, im});
      }
      if (y + 1 < kSide) {
        const double re = draw(), im = draw();
        add(k, k + kSide, {re, im});
      }
    }
  return hermitian(kSide * kSide, i, j, v);
}

FactorOptions probe_options() {
  FactorOptions o;
  o.ordering = 0;  // AMD
  o.threads = 1;
  return o;
}

// "" when zmumps finds the `negatives` negative eigenvalues of k and solves with it, else what went
// wrong.
std::string check_system(const char* name, const CsrMatrix<cplx>& k, index_t negatives,
                         int keep457) {
  const std::string where = std::string("probe system ") + name + ": ";
  const ShiftedPencil<cplx> pencil(k, nullptr);
  MumpsFactorization<cplx, cplx> f(probe_options());
  if (keep457 != 1) f.set_control_overrides({{}, {{kKeepHermitian, keep457}}, {}});
  f.analyze(pencil, 1.0, 0.0);
  if (!f.factorize(1.0, 0.0)) return where + "reported singular";
  if (f.inertia().neg != negatives)
    return where + std::to_string(f.inertia().neg) + " negative pivots instead of " +
           std::to_string(negatives);
  const index_t n = k.nrows;
  std::vector<cplx> b(static_cast<std::size_t>(n)), x;
  for (index_t i = 0; i < n; ++i)
    b[i] = cplx(1.0 + static_cast<double>(i % 5), static_cast<double>(i % 3) - 1.0);
  x = b;
  f.solve(x.data(), 1, n);
  double worst = 0.0, scale = 0.0;
  for (index_t i = 0; i < n; ++i) {
    cplx r = -b[i];
    for (index_t p = k.rowptr[i]; p < k.rowptr[i + 1]; ++p) r += k.values[p] * x[k.colind[p]];
    worst = std::max(worst, std::abs(r));
    scale = std::max(scale, std::abs(x[i]));
  }
  // Entries of k are at most 5; backward stability leaves ~1e-15 of this scale.
  if (!(worst <= 1e-11 * (1.0 + 10.0 * scale)))
    return where + "the solution does not satisfy K x = b";
  return {};
}

// Whether every factorization of the process is to be offloaded to a GPU (include/hsolve/gpu.hpp).
// The offload takes dgemm calls only, so that needs the real embedding. Mode "auto" does not: it
// means the GPU where it pays, and what it gains (at most 7% of a run, results/p10_gpu.md) is far
// less than the factor of two between the two forms.
bool gpu_offload_forced() {
  const std::string report = gpu_offload_report_json();
  return report.find("\"mode\": \"on\"") != std::string::npos &&
         report.find("\"available\": false") == std::string::npos;
}

}  // namespace

HermitianProbe probe_hermitian(int keep457) {
  HermitianProbe out;
  try {
    const cplx two_i(0.0, 2.0), pair(1.0, 2.0);
    const auto passes = [&](const char* name, const CsrMatrix<cplx>& k, index_t negatives) {
      out.reason = check_system(name, k, negatives, keep457);
      out.systems += out.reason.empty() ? 1 : 0;
      return out.reason.empty();
    };
    out.ok = passes("1", hermitian(2, {0, 0, 1}, {0, 1, 1}, {1.0, two_i, 1.0}), 1) &&
             passes("2", hermitian(2, {0}, {1}, {pair}), 1) &&
             passes("3", grid_system(), kGridNegatives);
  } catch (const std::exception& e) {
    out.reason = std::string("the probe failed: ") + e.what();
  }
  return out;
}

const HermitianProbe& hermitian_probe() {
  // Not a function-local static: its guard is as unreliable as std::mutex without libpthread in the
  // executable (CallMutex, mumps_api.hpp).
  static CallMutex mutex;
  static const HermitianProbe* result = nullptr;
  const std::lock_guard<CallMutex> lock(mutex);
  if (result == nullptr) result = new HermitianProbe(probe_hermitian());  // for the process' life
  return *result;
}

ResolvedForm resolve_complex_form(const FactorOptions& options) {
  const bool forced = options.complex_form == ComplexForm::Hermitian;
  if (options.complex_form == ComplexForm::RealEmbedding)
    return {ComplexForm::RealEmbedding, "requested"};
  std::string why;
  if (options.precision == FactorPrecision::Single)
    why = "single precision";
  else if (options.blr || options.blr_estimates)
    why = "BLR";
  else if (!forced && gpu_offload_forced())
    why = "GPU offload (real matrix products only)";
  else if (const HermitianProbe& probe = hermitian_probe(); !probe.ok)
    why = "the linked MUMPS has no Hermitian LDL^H (" + probe.reason + ")";
  if (why.empty()) return {ComplexForm::Hermitian, {}};
  if (forced)
    HS_THROW(Unsupported, "FactorOptions.complex_form = Hermitian: not available with " << why);
  return {ComplexForm::RealEmbedding, why};
}

}  // namespace hs::mumps
