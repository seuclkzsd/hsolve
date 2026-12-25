// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// The .ldl file: one factorization P S K S P^H = L D L^H of --export-certificate, in the format of
// docs/FORMATS.md section 6 (module-internal to src/factor). A program that shares no code
// with hsolve reads it, so nothing here may depend on MUMPS beyond the FactorView.
#pragma once

#include <cstdint>
#include <string>

#include "factor/factor_view.hpp"

namespace hs::mumps {

/// What the numbers of a factorization mean, for the header of its file.
struct LdlMeaning {
  double shift = 0.0;        ///< s of the factorized K = A - s B
  bool real_form = false;    ///< the order-2n real embedding of a complex K (Input<T, U>)
  bool conjugate_l = false;  ///< the values of L are stored conjugated (S = cplx only)
};

/// Bytes the file will have, and the memory write_ldl_file() needs besides the factors.
template <class S>
std::uint64_t ldl_file_bytes(const FactorView<S>& factors);
template <class S>
std::uint64_t ldl_work_bytes(const FactorView<S>& factors);

/// Writes `factors` to the new file `path` with the calling thread's OpenMP team and returns its
/// size. Checks on the way that the pivots are a permutation, that every row below a block is
/// eliminated later, and that the signs of D give the negative pivots that MUMPS counted. Throws Io
/// (the file is removed: disk full, no permission, the file exists) or Internal (those checks).
template <class S>
std::uint64_t write_ldl_file(const FactorView<S>& factors, const LdlMeaning& meaning,
                             const std::string& path);

/// Negative eigenvalues (0, 1 or 2) of the Hermitian [[a, conj(e)], [e, b]], from the exact sign of
/// a b - |e|^2 (barring overflow and underflow); -1 if it is singular.
int negatives_2x2(double a, double b, double e_re, double e_im);

}  // namespace hs::mumps
