// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Which matrix MUMPS factorizes for a complex Hermitian K (module-internal to src/factor): K itself
// with the Hermitian L D L^H of the patched zmumps, or the real embedding of order 2n with dmumps /
// smumps (ComplexForm, factor.hpp).
#pragma once

#include <string>

#include "hsolve/factor.hpp"

namespace hs::mumps {

/// Verdict on the linked zmumps. ok: with KEEP(457) = `keep457` it factorizes Hermitian matrices.
struct HermitianProbe {
  bool ok = false;
  std::string reason;  ///< why not (empty if ok)
  int systems = 0;     ///< how many of the systems passed
};

/// Factorizes and solves small Hermitian systems with zmumps and compares inertia and solution with
/// what they must be. An unpatched MUMPS does not know KEEP(457): it takes the same input as a
/// complex SYMMETRIC matrix and returns without an error, so nothing but the numbers tells. The
/// systems: two of order 2 whose Hermitian inertia is known and whose symmetric reading has another
/// determinant (one with a zero diagonal, so a 2x2 pivot with a complex off-diagonal entry is the
/// only choice), and a pseudo-random grid matrix (several fronts, 1x1 and 2x2 pivots, delayed
/// pivots, entries on both sides of the pivot order) whose inertia a dense eigensolver gave. Each
/// is also checked by the residual of a solve, because conj(K), which a wrong conjugation would
/// factorize, has the same inertia as K. keep457 = 0 gives the behaviour of
/// an unpatched library (tests).
HermitianProbe probe_hermitian(int keep457 = 1);

/// probe_hermitian() of this process' library: run at the first call, then remembered.
const HermitianProbe& hermitian_probe();

struct ResolvedForm {
  ComplexForm form = ComplexForm::RealEmbedding;  ///< never Auto
  std::string reason;  ///< why the real embedding is used (empty for the Hermitian form)
};

/// The form for `options` (their precision, BLR fields and complex_form), the GPU mode of the
/// process and the linked library. ComplexForm::Hermitian where it cannot be used: Unsupported.
ResolvedForm resolve_complex_form(const FactorOptions& options);

}  // namespace hs::mumps
