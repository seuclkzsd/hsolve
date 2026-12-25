// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// The factors P S K S P^H = L D L^H that a MUMPS instance holds after JOB=2, read in place from its
// internal arrays (module-internal to src/factor; written to a file by ldl_file.hpp).
//
// MUMPS has no interface for them. patches/mumps-5.8.2-factor-view.patch adds one function per
// double arithmetic that returns the addresses of the arrays, taken by Fortran code compiled
// against the same structure. What the arrays mean is private to MUMPS 5.8.2 and is known here from
// its solve phase (dsol_fwd_aux.F DMUMPS_SOLVE_NODE_FWD, sol_common.F
// MUMPS_SOL_GET_NPIV_LIELL_IPOS, dsol_omp_m.F, tools_common.F MUMPS_LDLTPANEL_*). view_factors()
// therefore refuses every other version and every configuration it does not know (out of core,
// block low rank, a front on several processes, a ScaLAPACK or Schur root), and checks each index
// against the length of its array.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace hs::mumps {

/// One front: npiv pivots, eliminated together, and the rows of their columns.
template <class S>
struct FrontView {
  int npiv = 0;
  int nrow = 0;               ///< rows in total; the first npiv are the pivots
  const int* rows = nullptr;  ///< their variables, 1-based; below the pivots in no useful order
  const int* kind = nullptr;  ///< per pivot: < 0 on the first column of a 2x2 pivot
  const S* values = nullptr;  ///< panels() of the pivot rows, then the rows below, row by row
};

/// The factors of one instance, valid until its next job. S: the scalar MUMPS computes in.
template <class S>
struct FactorView {
  int order = 0;                     ///< of the matrix MUMPS factorized
  int negative_pivots = 0;           ///< INFOG(12)
  const double* scaling = nullptr;   ///< by variable; nullptr: none
  int max_panels = 1;                ///< KEEP(459)
  int min_panel = 1;                 ///< KEEP(460)
  std::vector<FrontView<S>> fronts;  ///< with at least one pivot, every child before its parent

  /// Calls f(first, width, values) for the column panels of the pivot rows: `values` holds the rows
  /// first .. npiv - 1 of columns first .. first + width - 1, row by row. In a row i, the columns
  /// left of the diagonal are L (conj(L) for a Hermitian matrix, whose fronts keep L^H by
  /// columns), the diagonal is D, and in the first row of a 2x2 pivot the entry right of the
  /// diagonal is D[i + 1, i]. Returns where the rows below the pivots start.
  template <class F>
  const S* panels(const FrontView<S>& front, F&& f) const {
    const S* a = front.values;
    const int target = panel_width(front.npiv);
    int first = 0;
    for (std::int64_t planned = target; first < front.npiv; planned += target) {
      int end = static_cast<int>(std::min<std::int64_t>(planned, front.npiv));
      if (front.kind[end - 1] < 0) ++end;  // a panel never ends inside a 2x2 pivot
      f(first, end - first, a);
      a += static_cast<std::ptrdiff_t>(end - first) * (front.npiv - first);
      first = end;
    }
    return a;
  }

 private:
  // MUMPS_LDLTPANEL_NBTARGET.
  int panel_width(int npiv) const {
    const int count = std::min((npiv + min_panel - 1) / min_panel, max_panels);
    return (npiv + count - 1) / count;
  }
};

/// The factors that MUMPS instance number `instance` (the C structure's instance_number) of version
/// `version` (its version_number) holds. S = double reads dmumps, S = cplx zmumps. Throws
/// Unsupported with the reason when this code does not know their layout, Internal when they
/// contradict it.
template <class S>
FactorView<S> view_factors(int instance, const std::string& version);

/// Why no factors can be read from the MUMPS that hsolve is linked to ("" = they can): it is not
/// 5.8.2, or it was built without the patch.
template <class S>
std::string factor_view_obstacle(const std::string& version);

}  // namespace hs::mumps
