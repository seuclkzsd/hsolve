// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// The verdict on a finished solve with a definite B: are the pairs right, and is none missing?
// (driver-internal; DESIGN §3.6-8e)
//
// judge() is a pure function of numbers. It factorizes nothing, iterates nothing and changes no
// pair. The search hands over facts only (driver/evidence.hpp measures them): the pairs as they are
// returned, bounds of their residuals, and every inertia count exactly as its factorization gave
// it, with a bound of its error. No conclusion of the search is an input - no corrected count, no
// window, no estimate.
//
// With lambda_1 <= ... <= lambda_n all eigenvalues of (A, B) as stored, N(x) the number below x, Z
// the zero band that is left out and tau a tolerance relative to the numbers concerned:
//   passed   every pair found has an eigenvalue of its own within its error bound, and every
//            eigenvalue in [lower, upper] outside of Z belongs to one of these pairs;
//   success  passed; the pairs meet tol and are B-orthonormal; every value is as accurate as
//            value_tol asks, or zero as far as anybody can tell; and no eigenvalue outside of Z
//            that is not returned lies nearer to sigma (is smaller, larger) than one that is
//            returned, by more than tau. An interval:
//            all in [L + tau, U - tau] are returned, and none outside [L - tau, U + tau].
//
// Rules, in this order (reason codes in capitals):
//   V0 all numbers are finite (NAN); the bound of B that the residuals rest on is proven (WEIGHT).
//   V1 backward errors <= tol (RESIDUAL); k pairs (NUMBER).
//   V2 ||X^H B X - I|| < 1/2 (DEPENDENT), entries <= 1e-8 (ORTH).
//   V3 value_groups(): intervals that hold at least as many eigenvalues as values.
//   V4 a count nu at s: N(s - e) <= nu <= N(s + e).
//   V5 between two counted points: as many values surely inside as counted: that stretch is known,
//      every eigenvalue in it is one of ours. More: a contradiction (EXCESS). Fewer: COUNT (the
//      errors of the counts cover the stretch), PLACE (a group lies on an end), CLUSTER (pairs are
//      missing). The longest stretches count: what is known between two points stays known whatever
//      a count between them says. A cleared radius, less the error of its factorization, is known
//      as well if as many pairs lie surely in it as the check found there (else COUNT, PLACE,
//      CLUSTER, EXCESS) and no count shows that one is missing.
//   V6 in a known stretch the error of a value is quadratic in its residual (Temple, Kato), and two
//      counts beside it enclose its eigenvalue.
//   V7 the zero band, as wide as it was asked for, is no gap in what is known (BAND: the rest), and
//      nothing in it is returned (BAND).
//   V8 the sentence about the target (TIE, SHORT, LEFTOUT, EXTRA, or the reason of the gap).
//   V9 value errors <= value_tol, or <= zero_unit for a value that cannot be told from zero, now
//      and in the earlier verdicts of the solve, or that a few units in the last place of the
//      entries of A can make zero (ACC).
#pragma once

#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "hsolve/solver.hpp"
#include "hsolve/types.hpp"

namespace hs::driver {

// ------------------------------------------------------------------------------ evidence

/// The factorization a count comes from.
enum class CountMaker {
  Shift,    ///< the main object at a working shift
  Main,     ///< the main object, for the count
  Counter,  ///< an InertiaCounter
  Helper,   ///< a helper process
  Single,   ///< single precision: its error rests on the rule of verify.hpp
};
const char* count_maker_name(CountMaker maker);

/// nu eigenvalues below s by one factorization: N(s - error) <= nu <= N(s + error).
struct CountRecord {
  double s = 0.0;
  index_t nu = 0;
  CountMaker maker = CountMaker::Main;
  bool detection = true;  ///< null-pivot detection was on, and flagged nothing
  double error = -1.0;    ///< < 0: not known (such a count proves nothing)
};

/// The randomized check: with probability 1 - failure_probability no eigenvalue but those of the
/// `inside` pairs that it found there lies within `radius` of `centre`. It is about the matrix as
/// it was factorized at `centre`: the error of a count there makes the radius smaller.
struct ClearedRadius {
  double centre = 0.0, radius = 0.0;
  double failure_probability = 1.0;
  bool proven = false;  ///< its bound of kappa(B) is proven
  index_t inside = -1;  ///< < 0: not known (such a radius proves nothing), as for the error
  double error = -1.0;  ///< of the factorization, as a shift (CountRecord::error)
};

/// The eigenvalues between two counted points that are left out as zeros.
struct ZeroBand {
  double lower = 0.0, upper = 0.0;
};

/// What is known of the sign of B.
enum class BSign {
  Unknown,     ///< not looked at: the user gave the type, or a cheap test decided it
  Definite,    ///< proven
  Indefinite,  ///< proven
  Undecided,   ///< the factorization cannot tell the least eigenvalue of B from zero
};

const char* b_sign_name(BSign sign);

/// An eigenvalue lies within `error` of `value`, and the two tell it from zero: |value| > error.
struct ToldValue {
  double value = 0.0, error = 0.0;
};

/// What the search leaves behind beside the pairs (Ctx::evidence).
struct EvidenceLog {
  std::vector<CountRecord> counts;       ///< every count made, none corrected or inferred
  std::optional<ClearedRadius> cleared;  ///< of the last check
  std::optional<ZeroBand> band;          ///< of the present attempt
  BSign b_sign = BSign::Unknown;
  /// Proven by a count: the least eigenvalue of D^-1/2 B D^-1/2, D = diag(B), is above this.
  double b_weight = 0.0;
  std::vector<ToldValue> told;  ///< in verdicts that were refused; those next to the zeros
};

/// Disjoint groups of values: the values [first, last) (ascending) belong to as many different
/// eigenvalues in [lower, upper], each within `error` of its value.
struct ValueGroup {
  index_t first = 0, last = 0;
  double lower = 0.0, upper = 0.0;
  double error = 0.0;
  index_t size() const { return last - first; }
};

/// lambda ascending; residual_j >= ||A x_j - lambda_j B x_j|| in the norm of B^-1, gram >=
/// ||X^H B X - I||, < 1. With e = (gram (l_last - l_first) / 2 + sqrt(sum residual^2)) / (1 - gram)
/// as many eigenvalues as values lie within e of them, one for each (Kahan, for the orthonormal
/// basis X (X^H B X)^-1/2); groups that meet are joined.
std::vector<ValueGroup> value_groups(const std::vector<double>& lambda,
                                     const std::vector<double>& residual, double gram);

struct VerdictInput {
  Target target;
  index_t order = 0;             ///< n
  double tol = 0.0;              ///< SolverConfig::tol
  double value_tol = 1e-6;       ///< SolverConfig::value_tol
  double zero_half_width = -1.0;  ///< the zero band that was asked for; < 0: none
  std::optional<ZeroBand> band;  ///< the one left out; its ends are counted points
  /// Values no larger than this are zeros: 1e-12 of the size that most rows of A have in units of
  /// diag(B) (zero_unit(), driver/evidence.hpp), which a few huge entries do not change.
  double zero_unit = 0.0;
  bool counting = true;        ///< false: certificate = off, nothing was counted
  bool weight_proven = false;  ///< the bound of B in residual, defect and the counts' errors

  /// The pairs, those returned first.
  std::vector<double> lambda;
  index_t returned = 0;
  std::vector<double> backward_error;
  std::vector<double> residual;  ///< as in value_groups()
  /// In the group of pair j (value_groups of all pairs in ascending order): the norm of column j of
  /// X^H (A X - B X Lambda), bounded.
  std::vector<double> defect;
  /// 2^-52 |x_j|^H |A| |x_j|: by how much value j moves at most if every entry of A changes by one
  /// unit of its last place. Empty or 0: not known.
  std::vector<double> entries;
  double gram = 0.0;     ///< >= ||X^H B X - I||_2
  double overlap = 0.0;  ///< the largest entry of X^H B X - I

  std::vector<CountRecord> counts;
  std::optional<ClearedRadius> cleared;
  /// Known from earlier verdicts of the same solve: a value there is no zero because its error has
  /// grown since.
  std::vector<ToldValue> told;
};

// ------------------------------------------------------------------------------ verdict

enum class Reason {
  NotFinite,
  Weight,
  Residual,
  Number,
  Dependent,
  Orthonormality,
  NoCount,
  Excess,
  Count,
  Place,
  Cluster,
  Band,
  Short,
  Tie,
  LeftOut,
  Extra,
  Accuracy,
  BSign,  ///< of the search: B is neither proven definite nor indefinite, nothing was judged
};
const char* reason_code(Reason r);      ///< "NAN", "WEIGHT", ... (docs/FORMATS.md §3)
const char* reason_sentence(Reason r);  ///< the same in words

enum class VerdictStatus {
  Proven,      ///< success
  Narrower,    ///< a true statement, but not the one about the target
  Refused,     ///< nothing useful is shown
  NotCounted,  ///< certificate = off: the pairs are eigenpairs, others may be missing
};
const char* verdict_status_name(VerdictStatus s);

/// A part of the line where every eigenvalue is one of ours or lies in the zero band.
struct KnownPart {
  double lower = 0.0, upper = 0.0;
  index_t pairs = 0;  ///< in it, outside of the zero band
};

struct Verdict {
  VerdictStatus status = VerdictStatus::Refused;
  bool passed = false;
  bool success = false;
  bool rigorous = false;             ///< passed, by exact counts or a proven randomized check
  double failure_probability = 1.0;  ///< of the randomized check; 0: counts
  bool by_radius = false;            ///< the cleared radius is part of what is known
  std::vector<Reason> reasons;       ///< why it is no success; empty for one
  /// Of every returned pair: an eigenvalue lies this near to its value, for each another one.
  std::vector<double> value_error;
  std::vector<double> error;  ///< the same for all pairs (nothing proven: large, or empty)
  /// Of every returned pair: it cannot be told from zero, by its error or by the entries of A.
  std::vector<char> zero;
  /// The part known around the target: every eigenvalue in [lower, upper] outside of the band is
  /// one of ours. lower > upper: none.
  double lower = std::numeric_limits<double>::infinity();
  double upper = -std::numeric_limits<double>::infinity();
  index_t pairs = 0;  ///< in it
  std::vector<KnownPart> known;
  std::optional<ZeroBand> band;  ///< really left out, the errors of its counts included
  index_t in_band = 0;           ///< eigenvalues in it, by the counts
  double band_error = 0.0;       ///< of these counts, as a shift: contained in band
  /// nearest: the largest distance from sigma of a returned eigenvalue, the least one of an
  /// eigenvalue that is not returned; smallest / largest: these eigenvalues themselves.
  double far = std::numeric_limits<double>::quiet_NaN();
  double rest = std::numeric_limits<double>::quiet_NaN();
  /// By how much the sentence about the target may be wrong (the tau it needs), and what is
  /// allowed. An interval: how deep inside an eigenvalue may lie that is not returned.
  double doubt = std::numeric_limits<double>::quiet_NaN();
  double allowed = 0.0;
  /// The largest value error in units of the value's size, over the returned values that can be
  /// told from zero (NaN: the errors are not proven). zero_values: the number of the others.
  double accuracy = std::numeric_limits<double>::quiet_NaN();
  index_t zero_values = 0;
  double count_error = 0.0;  ///< the largest error of a count at an end of the known part
  std::string statement;     ///< what is proven, in words
  /// For the search, where more work would help: points whose counts, with no error, would decide
  /// (at the ends of what is asked for at most two at a time, two for a zero band, and `beside`
  /// values whose error is too large at most six), and how many pairs the counts show to be missing
  /// where. A count that was tried in vain is given as a record with the error -1: another point is
  /// asked for then.
  std::vector<double> ask, beside;
  index_t missing = 0;
  double missing_lower = 0.0, missing_upper = 0.0;

  bool has(Reason r) const;
};

/// A backward error is known to some rounding units only: the largest one that meets tol.
double residual_limit(double tol);

/// What is accepted (relative to the numbers concerned; DESIGN §3.6-8e).
inline constexpr double kVerdictTie = 1e-8;
inline constexpr double kVerdictOverlap = 1e-8;
/// Of an interval's width, at most: how far inside its ends an eigenvalue may lie unnoticed.
inline constexpr double kVerdictOpen = 0.01;
/// The zero band may be wider than asked for by this factor, or up to this many zero units.
inline constexpr double kVerdictBandSlack = 1.01;
inline constexpr double kVerdictBandUnits = 100.0;
/// A value is a zero for the entries of A if this many units of their last place can make it one.
/// The zero modes of assembled matrices need up to 1 of them, with entries rounded to 15 digits 9.
inline constexpr double kVerdictEntryUnits = 16.0;
/// And if it lies within this many zero units, its error included: 1e-10 of the size that most rows
/// have. The zero modes of a free body with a part 1e6 times as stiff need that much. A much stiffer
/// link would leave open more than all that is wanted.
inline constexpr double kVerdictZeroUnits = 100.0;

/// How large a zero may be for the entries of A: by how much their last places may move value j, but
/// not more than kVerdictZeroUnits; 0: not known.
double entries_limit(const VerdictInput& in, std::size_t j);
/// Value j lies within entries_limit() of zero, its error included, and is not accurate to value_tol.
bool zero_by_entries(const VerdictInput& in, std::size_t j, double error);

Verdict judge(const VerdictInput& in);

}  // namespace hs::driver
