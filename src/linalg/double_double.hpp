// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Double-double numbers: unevaluated sums hi + lo of two doubles, about 31 digits
// (module-internal). For residuals of nearly singular systems, where double precision has none
// left. The error-free sums and products (Dekker, Knuth) need every operation rounded on its own:
// compile the files that use this header with -ffp-contract=off.
#pragma once

#include <cmath>

#include "hsolve/types.hpp"

namespace hs::linalg {

struct DoubleDouble {
  double hi = 0.0, lo = 0.0;
  DoubleDouble() = default;
  DoubleDouble(double value) : hi(value) {}
  DoubleDouble(double high, double low) : hi(high), lo(low) {}

  /// a + b, for |a| >= |b|.
  static DoubleDouble ordered_sum(double a, double b) {
    const double s = a + b;
    return {s, b - (s - a)};
  }
  static DoubleDouble sum(double a, double b) {
    const double s = a + b, v = s - a;
    return {s, (a - (s - v)) + (b - v)};
  }
  static DoubleDouble product(double a, double b) {
    const double p = a * b;
    return {p, std::fma(a, b, -p)};
  }
};

inline DoubleDouble operator+(const DoubleDouble& a, const DoubleDouble& b) {
  DoubleDouble s = DoubleDouble::sum(a.hi, b.hi);
  const DoubleDouble t = DoubleDouble::sum(a.lo, b.lo);
  s = DoubleDouble::ordered_sum(s.hi, s.lo + t.hi);
  return DoubleDouble::ordered_sum(s.hi, s.lo + t.lo);
}
inline DoubleDouble operator-(const DoubleDouble& a) {
  return {-a.hi, -a.lo};
}
inline DoubleDouble operator-(const DoubleDouble& a, const DoubleDouble& b) {
  return a + (-b);
}
inline DoubleDouble operator*(const DoubleDouble& a, const DoubleDouble& b) {
  const DoubleDouble p = DoubleDouble::product(a.hi, b.hi);
  return DoubleDouble::ordered_sum(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
}
inline DoubleDouble conjugate(const DoubleDouble& a) {
  return a;
}
inline double to_scalar(const DoubleDouble& a) {
  return a.hi;
}

struct DoubleDoubleComplex {
  DoubleDouble re, im;
  DoubleDoubleComplex() = default;
  DoubleDoubleComplex(double value) : re(value) {}
  DoubleDoubleComplex(const cplx& value) : re(value.real()), im(value.imag()) {}
  DoubleDoubleComplex(const DoubleDouble& real, const DoubleDouble& imag) : re(real), im(imag) {}
};

inline DoubleDoubleComplex operator+(const DoubleDoubleComplex& a, const DoubleDoubleComplex& b) {
  return {a.re + b.re, a.im + b.im};
}
inline DoubleDoubleComplex operator-(const DoubleDoubleComplex& a, const DoubleDoubleComplex& b) {
  return {a.re - b.re, a.im - b.im};
}
inline DoubleDoubleComplex operator*(const DoubleDoubleComplex& a, const DoubleDoubleComplex& b) {
  return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
inline DoubleDoubleComplex conjugate(const DoubleDoubleComplex& a) {
  return {a.re, -a.im};
}
inline cplx to_scalar(const DoubleDoubleComplex& a) {
  return {a.re.hi, a.im.hi};
}

/// The double-double counterpart of a scalar type.
template <class T>
struct WideOf {
  using type = DoubleDouble;
};
template <>
struct WideOf<cplx> {
  using type = DoubleDoubleComplex;
};
template <class T>
using Wide = typename WideOf<T>::type;

}  // namespace hs::linalg
