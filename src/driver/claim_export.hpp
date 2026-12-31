// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// The claim directory of --export-certificate (docs/FORMATS.md section 6): the window that the
// exact certificate passed, a factorization of A - s B at each of its ends and all eigenpairs in
// it, for a program that checks the result without hsolve.
//
// The factorizations are those of the certificate's counts where they can serve: keep() writes the
// one that the main object holds before the next count replaces it. finish() makes the missing ones
// - an end whose count was inferred, made without null-pivot detection or by single-precision, BLR
// or out-of-core factors, or replaced since. Whichever way a file came about, its shift is the
// end's and its negative pivots are the end's count, or nothing is written.
//
// The solve never depends on the export: from the first factorization on a failure (disk full, an
// unknown layout of the factors, no memory) ends only the export, with a warning and the reason in
// report.certificate_export. claim.json is written last, and an export that ends without it removes
// its files; a run that was killed leaves claim.json.partial.
#pragma once

#include <cstdint>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include "driver/internal.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/solver.hpp"

namespace hs::driver {

/// An end s of a certified window: nu eigenvalues lie below it. s = -+infinity: open.
struct ClaimEnd {
  double s = 0.0;
  index_t nu = 0;
  /// An eigenvalue lies next to s: K(s) showed null pivots, or a pair was computed so near that
  /// its rounding decides on which side.
  bool crowded = false;
  /// A cluster that the claim leaves out begins just beyond s: an end that has to move moves away
  /// from it, into the window; every other end moves outward, so that the claim covers the
  /// target's.
  bool inward = false;
};

struct ClaimWindow {
  ClaimEnd lower, upper;
};

class ClaimExport {
 public:
  /// Checks that the configuration and the MUMPS of this build allow the export, and creates the
  /// directory cfg.export_certificate, which must not exist or be empty, before any work is done.
  /// Throws InvalidInput, Unsupported or Io.
  ClaimExport(const SolverConfig& cfg, bool helpers);
  ~ClaimExport();
  ClaimExport(const ClaimExport&) = delete;
  ClaimExport& operator=(const ClaimExport&) = delete;

  /// The claim is about definite problems (Unsupported otherwise).
  static void require_definite(ProblemType type, Method method);
  /// After the analysis: takes the buffers of write_factors() from the factorization cap, and
  /// refuses (OutOfMemoryBudget) when double factors in core do not fit it.
  template <class T>
  void plan_memory(Ctx& c, SparseFactorization<T>& fac) const;

  /// Writes the factorization of K(s) that `fac` holds if it can serve as the end s of a window.
  template <class T>
  void keep(Ctx& c, const SparseFactorization<T>& fac, double s);
  /// Drops what was kept: the windows start anew (a further round, other factors).
  void restart();
  /// The windows of the passed certificate; `pairs`: how many eigenpairs at least are there, the
  /// solution's and Ctx::unreturned_*, all those in the windows among them. `note`: what they leave
  /// out ("": nothing). No window: everything that the certificate covers lies in the zero band.
  void set_windows(std::vector<ClaimWindow> windows, index_t pairs, std::string note = {});
  const std::vector<ClaimWindow>& windows() const { return windows_; }
  /// The certificate passed, but nothing can be claimed, and why.
  void set_obstacle(std::string why) { obstacle_ = std::move(why); }
  /// Completes the directory and report.certificate_export. `fac` may be replaced.
  template <class T>
  void finish(Ctx& c, const ShiftedPencil<T>& pencil, std::unique_ptr<SparseFactorization<T>>& fac,
              const Solution<T>& sol);

 private:
  struct Kept {
    double s;
    index_t nu;
    FactorFile file;
    std::filesystem::path path;
  };

  template <class T>
  void write_factors(Ctx& c, const SparseFactorization<T>& fac, double s);
  template <class T>
  const Kept& end_file(Ctx& c, const ShiftedPencil<T>& pencil,
                       std::unique_ptr<SparseFactorization<T>>& fac, const ClaimEnd& end,
                       double direction);
  template <class T>
  void write_claims(Ctx& c, const ShiftedPencil<T>& pencil,
                    std::unique_ptr<SparseFactorization<T>>& fac, const Solution<T>& sol);
  void rename(const std::filesystem::path& from, const std::filesystem::path& to);
  void remove(const std::filesystem::path& path);

  std::filesystem::path dir_;
  std::vector<std::filesystem::path>
      created_;  ///< by this export; removed in reverse unless complete_
  bool complete_ = false;
  bool in_memory_ = false;  ///< dir_ is on a tmpfs
  std::vector<Kept> kept_;
  std::vector<ClaimWindow> windows_;
  bool passed_ = false;  ///< set_windows() was called: the certificate passed
  index_t pairs_ = 0;
  std::string note_, failure_, obstacle_;
  int files_ = 0;
  double seconds_ = 0.0;
};

}  // namespace hs::driver
