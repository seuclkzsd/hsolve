// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// See verdict.hpp.
#include "driver/verdict.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>

namespace hs::driver {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kUnit = 0.5 * std::numeric_limits<double>::epsilon();
/// The roundings of the few operations in each formula below.
constexpr double kSlack = 1.0 + 32.0 * kUnit;

double up(double x) { return std::nextafter(x, kInf); }
double down(double x) { return std::nextafter(x, -kInf); }

/// A gap in what is known, and why it is one.
struct Gap {
  double lower, upper;
  Reason why;
  std::size_t count = 0;  ///< between two counts: the number of the upper one
};

struct Stretch {
  double lower, upper;
  index_t below = -1;  ///< between two counts: value i (ascending) belongs to eigenvalue below + i
};

/// One value with the interval that holds its eigenvalue.
struct Placed {
  double value, lower, upper;
  bool ours;     ///< returned
  index_t pair;  ///< its place in the input
};

/// How far the zero band may reach.
double band_limit(const VerdictInput& in) {
  return std::max(kVerdictBandSlack * in.zero_half_width, kVerdictBandUnits * in.zero_unit);
}

std::string number(double x) {
  std::ostringstream os;
  os.precision(6);
  os << x;
  return os.str();
}

class Judge {
 public:
  explicit Judge(const VerdictInput& in)
      : in_(in), questions_(false), m_(static_cast<index_t>(in.lambda.size())) {}
  /// Finds the points of Verdict::ask too. made: the counts with their errors.
  Judge(const VerdictInput& in, const std::vector<CountRecord>& made)
      : in_(in), questions_(true), made_(made), m_(static_cast<index_t>(in.lambda.size())) {}
  Verdict run();

 private:
  bool nearest() const { return in_.target.mode == TargetMode::Nearest; }
  bool interval() const { return in_.target.mode == TargetMode::Interval; }
  void add(Reason r) {
    if (!out_.has(r)) out_.reasons.push_back(r);
  }
  bool numbers_are_finite() const;
  void sort_pairs();
  bool find_known();
  void join_known(std::vector<Stretch> found);
  void use_radius();
  bool counts_contradict_radius() const;
  Reason why_open(const CountRecord& p, const CountRecord& q) const;
  void sharpen();
  bool enclose_by_counts();
  void place_values();
  double farthest(double lo, double hi) const;
  double first(double lo, double hi) const;
  void join_band();
  void make_gaps();
  bool is_zero(const Placed& p) const;
  void judge_zeros();
  void judge_nearest_or_end();
  void judge_interval();
  double size_of(const Placed& p) const;
  bool told_before(const Placed& p) const;
  void find_zeros();
  double accuracy_limit(const Placed& p) const;
  void judge_accuracy();
  void measure_accuracy();
  void describe_window();
  enum class Tried { No, Counted, Failed };
  Tried tried(double x) const;  ///< without an error
  double clear(double x, double dir, double step) const;
  void ask_again(double edge, double dir, double inside, double tie, double size);
  void count_missing();
  void ask_beside();
  void find_questions();
  void finish();
  std::string sentence() const;

  /// The pairs in groups with lower end <= x, with upper end < x.
  index_t begun(double x) const;
  index_t ended(double x) const;
  const CountRecord* band_end(double sign) const;

  const VerdictInput& in_;
  const bool questions_;
  const std::vector<CountRecord> made_;
  const index_t m_;
  Verdict out_;
  std::vector<index_t> order_;  ///< the pairs by value
  std::vector<double> lambda_, residual_, defect_;
  std::vector<ValueGroup> groups_;
  std::vector<double> error_;        ///< of every value (ascending)
  std::vector<double> low_, high_;   ///< where its eigenvalue lies by the counts beside it
  std::vector<CountRecord> points_;  ///< usable counts with the two infinities, ascending
  std::vector<Stretch> stretches_;   ///< known between two counts, as found
  std::vector<Stretch> known_;       ///< their union, then with the band
  std::optional<Stretch> cleared_;   ///< the cleared radius, less its error, if it is used
  std::optional<Gap> unused_;        ///< the cleared radius, if it is not, and why
  std::optional<Stretch> joined_;    ///< the part of the band that is no gap
  bool band_certain_ = false;        ///< Verdict::in_band is the number in Verdict::band
  std::vector<Gap> gaps_, open_;     ///< between the known parts; between counts, with the reason
  std::vector<Placed> placed_;
  Reason limit_ = Reason::Short;  ///< what limits the sentence about the target
};

bool Judge::numbers_are_finite() const {
  const auto finite = [](const std::vector<double>& v) {
    return std::all_of(v.begin(), v.end(), [](double x) { return std::isfinite(x); });
  };
  const auto m = static_cast<std::size_t>(m_);
  return in_.backward_error.size() == m && in_.residual.size() == m && in_.defect.size() == m &&
         finite(in_.lambda) && finite(in_.backward_error) && finite(in_.residual) &&
         finite(in_.defect) && std::isfinite(in_.gram) && std::isfinite(in_.overlap);
}

void Judge::sort_pairs() {
  order_.resize(static_cast<std::size_t>(m_));
  std::iota(order_.begin(), order_.end(), index_t{0});
  std::stable_sort(order_.begin(), order_.end(), [&](index_t p, index_t q) {
    return in_.lambda[static_cast<std::size_t>(p)] < in_.lambda[static_cast<std::size_t>(q)];
  });
  for (const index_t j : order_) {
    lambda_.push_back(in_.lambda[static_cast<std::size_t>(j)]);
    residual_.push_back(in_.residual[static_cast<std::size_t>(j)]);
    defect_.push_back(in_.defect[static_cast<std::size_t>(j)]);
  }
}

index_t Judge::begun(double x) const {
  const auto g = std::partition_point(groups_.begin(), groups_.end(),
                                      [&](const ValueGroup& q) { return q.lower <= x; });
  return g == groups_.begin() ? 0 : (g - 1)->last;
}

index_t Judge::ended(double x) const {
  const auto g = std::partition_point(groups_.begin(), groups_.end(),
                                      [&](const ValueGroup& q) { return q.upper < x; });
  return g == groups_.begin() ? 0 : (g - 1)->last;
}

// The count that ends the zero band most tightly on one side: not nearer to zero than the band that
// was asked for, or than the one the search has left out. A count within what may be left out is
// taken before a tighter one if all is known beyond it, and not beyond the tighter one.
const CountRecord* Judge::band_end(double sign) const {
  const double least = std::min(in_.zero_half_width,
                                sign > 0.0 ? in_.band->upper : -in_.band->lower);
  const double limit = band_limit(in_);
  const auto known_beyond = [&](const CountRecord& p) {
    const double end = sign > 0.0 ? up(p.s + p.error) : down(p.s - p.error);
    return std::abs(end) <= limit &&
           std::any_of(known_.begin(), known_.end(), [&](const Stretch& s) {
             return sign > 0.0 ? s.lower <= end && s.upper > end : s.upper >= end && s.lower < end;
           });
  };
  const CountRecord* best = nullptr;
  bool best_known = false;
  for (const CountRecord& p : points_) {
    if (!std::isfinite(p.s) || !(sign * p.s >= least)) continue;
    const bool known = known_beyond(p);
    const double end = sign * p.s + p.error, least_end = best ? sign * best->s + best->error : kInf;
    // Of two at the same place the one that leaves more in the band: the others contradict it.
    const bool more = best && sign * static_cast<double>(p.nu - best->nu) > 0.0;
    if (!best || (known && !best_known) ||
        (known == best_known && (end < least_end || (end == least_end && more)))) {
      best = &p;
      best_known = known;
    }
  }
  return best;
}

// Between two neighbouring counts p < q that do not agree with the pairs.
Reason Judge::why_open(const CountRecord& p, const CountRecord& q) const {
  if (std::isinf(p.s) || std::isinf(q.s)) return Reason::Short;
  const double a = up(p.s + p.error), b = down(q.s - q.error);
  if (!(a < b)) return Reason::Count;
  const index_t inside = std::max<index_t>(0, ended(b) - begun(a));
  // With those of the groups that lie on an end.
  const index_t touching =
      std::max<index_t>(0, begun(up(q.s + q.error)) - ended(down(p.s - p.error)));
  if (touching >= q.nu - p.nu) return Reason::Place;
  if (inside == 0 && touching == 0) return Reason::Short;  // nobody has looked there
  return Reason::Cluster;
}

void Judge::join_known(std::vector<Stretch> found) {
  known_.clear();
  std::sort(found.begin(), found.end(),
            [](const Stretch& p, const Stretch& q) { return p.lower < q.lower; });
  for (const Stretch& s : found) {
    if (!known_.empty() && s.lower <= known_.back().upper)
      known_.back().upper = std::max(known_.back().upper, s.upper);
    else
      known_.push_back({s.lower, s.upper});
  }
}

// V5 for the cleared radius: what the check has said of the matrix that was factorized holds for
// this one within the radius less the error of that factorization, and only of the pairs that it
// has found there: they have to be among those handed over.
void Judge::use_radius() {
  if (!in_.cleared || !(in_.cleared->radius > 0.0)) return;
  const ClearedRadius& q = *in_.cleared;
  const Gap whole{down(q.centre - q.radius), up(q.centre + q.radius), Reason::Count};
  const double r = q.error >= 0.0 && q.inside >= 0 ? down(q.radius - q.error) : 0.0;
  const Stretch s{up(q.centre - r), down(q.centre + r)};
  unused_ = whole;
  if (!(r > 0.0 && s.lower < s.upper)) return;
  const index_t surely = std::max<index_t>(0, ended(s.upper) - begun(s.lower)),
                perhaps = std::max<index_t>(0, begun(whole.upper) - ended(whole.lower));
  if (surely != q.inside) {
    unused_->why = surely > q.inside    ? Reason::Excess
                   : perhaps < q.inside ? Reason::Cluster
                                        : Reason::Place;
    return;
  }
  const std::vector<Stretch> counted = stretches_;
  stretches_.push_back(s);
  join_known(stretches_);
  cleared_ = s;
  if (counts_contradict_radius()) {
    unused_->why = Reason::Cluster;
    cleared_.reset();
    stretches_ = counted;
    join_known(stretches_);
    return;
  }
  unused_.reset();
}

// More eigenvalues between two counts than pairs can lie there, although all that lies between them
// were known with the radius.
bool Judge::counts_contradict_radius() const {
  for (const CountRecord& p : points_)
    for (const CountRecord& q : points_) {
      if (!(p.s < q.s) || q.nu <= p.nu) continue;
      const double a = std::isinf(p.s) ? p.s : down(p.s - p.error),
                   b = std::isinf(q.s) ? q.s : up(q.s + q.error);
      const bool known = std::any_of(known_.begin(), known_.end(), [&](const Stretch& s) {
        return s.lower <= a && s.upper >= b;
      });
      if (known && q.nu - p.nu > begun(b) - ended(a)) return true;
    }
  return false;
}

// V4 and V5. False: the counts contradict the pairs.
bool Judge::find_known() {
  points_.push_back({-kInf, 0, CountMaker::Main, true, 0.0});
  for (const CountRecord& r : in_.counts)
    if (std::isfinite(r.s) && r.error >= 0.0 && std::isfinite(r.error)) points_.push_back(r);
  points_.push_back({kInf, in_.order, CountMaker::Main, true, 0.0});
  std::stable_sort(points_.begin() + 1, points_.end() - 1,
                   [](const CountRecord& p, const CountRecord& q) { return p.s < q.s; });
  std::vector<double> from, to;
  std::vector<index_t> begun_at, ended_at;
  for (const CountRecord& p : points_) {
    from.push_back(std::isinf(p.s) ? p.s : up(p.s + p.error));
    to.push_back(std::isinf(p.s) ? p.s : down(p.s - p.error));
    begun_at.push_back(std::isinf(p.s) ? (p.s < 0 ? 0 : m_) : begun(from.back()));
    ended_at.push_back(std::isinf(p.s) ? (p.s < 0 ? 0 : m_) : ended(to.back()));
  }
  for (std::size_t p = 0; p < points_.size(); ++p)
    for (std::size_t q = 0; q < points_.size(); ++q) {
      if (!(from[p] < to[q])) continue;
      const index_t counted = points_[q].nu - points_[p].nu;
      const index_t inside = std::max<index_t>(0, ended_at[q] - begun_at[p]);
      if (inside > counted) return false;
      if (inside == counted) stretches_.push_back({from[p], to[q], points_[p].nu - begun_at[p]});
    }
  join_known(stretches_);
  use_radius();
  for (std::size_t q = 1; q < points_.size(); ++q) {
    const CountRecord &a = points_[q - 1], &b = points_[q];
    const bool complete = std::any_of(known_.begin(), known_.end(), [&](const Stretch& s) {
      return s.lower <= from[q - 1] && s.upper >= to[q];
    });
    if (!complete || !(from[q - 1] < to[q]))
      open_.push_back({std::isinf(a.s) ? a.s : down(a.s - a.error),
                       std::isinf(b.s) ? b.s : up(b.s + b.error), why_open(a, b), q});
  }
  return true;
}

// V6. A group that lies wholly in a known stretch holds exactly as many eigenvalues as values, and
// no other eigenvalue lies nearer than the neighbouring groups or the ends of what is known. With
// the residual rho of an orthonormal basis of its vectors, its Ritz values are within rho^2 / gap
// of these eigenvalues (Temple, Kato; Lehmann's bounds from both sides), and its values within s
// of the Ritz values: X^H A X - c X^H B X = (Lambda - c) + (F (Lambda - c) + (Lambda - c) F) / 2 +
// (E + E^H) / 2, with F = X^H B X - I and E = X^H (A X - B X Lambda).
void Judge::sharpen() {
  error_.assign(static_cast<std::size_t>(m_), 0.0);
  for (std::size_t g = 0; g < groups_.size(); ++g) {
    const ValueGroup& q = groups_[g];
    double error = q.error;
    const bool whole = std::any_of(stretches_.begin(), stretches_.end(), [&](const Stretch& s) {
      return s.lower <= q.lower && q.upper <= s.upper;
    });
    if (whole) {
      const auto part = std::find_if(known_.begin(), known_.end(), [&](const Stretch& s) {
        return s.lower <= q.lower && q.upper <= s.upper;
      });
      const double lo = std::max(part->lower, g > 0 ? groups_[g - 1].upper : -kInf);
      const double hi = std::min(part->upper, g + 1 < groups_.size() ? groups_[g + 1].lower : kInf);
      const double first = lambda_[static_cast<std::size_t>(q.first)],
                   last = lambda_[static_cast<std::size_t>(q.last - 1)];
      double rho2 = 0.0, defect2 = 0.0;
      for (index_t j = q.first; j < q.last; ++j) {
        rho2 += residual_[static_cast<std::size_t>(j)] * residual_[static_cast<std::size_t>(j)];
        defect2 += defect_[static_cast<std::size_t>(j)] * defect_[static_cast<std::size_t>(j)];
      }
      const double half = 0.5 * (last - first) * kSlack, g1 = in_.gram;
      const double change = g1 * half + std::sqrt(defect2);
      const double shift = (change + (half + change) * g1 / (1.0 - g1)) * kSlack +
                           4.0 * kUnit * std::max(std::abs(first), std::abs(last));
      const auto distance = [](double from, double to) {
        if (std::isinf(from) || std::isinf(to)) return kInf;
        return (to - from) - 4.0 * kUnit * std::max(std::abs(from), std::abs(to));
      };
      const double gap = std::min(distance(lo, first), distance(last, hi)) - shift;
      if (gap > 0.0) error = std::min(error, (shift + rho2 / (1.0 - g1) / gap) * kSlack);
    }
    for (index_t j = q.first; j < q.last; ++j) error_[static_cast<std::size_t>(j)] = error;
  }
}

// V6. What the counts beside a value say of its eigenvalue. Two counts of the same number: none
// lies between them. In a known stretch between two counts it is certain which eigenvalue in the
// order of all a value belongs to; a count nu at s says of the one with i others below it that it
// is not below s - e if nu <= i, and below s + e otherwise. False: the counts contradict the pairs.
bool Judge::enclose_by_counts() {
  low_.assign(static_cast<std::size_t>(m_), -kInf);
  high_.assign(static_cast<std::size_t>(m_), kInf);
  std::vector<CountRecord> counts;  // with the errors that they have
  for (const CountRecord& p : questions_ ? made_ : in_.counts)
    if (std::isfinite(p.s) && p.error >= 0.0 && std::isfinite(p.error)) counts.push_back(p);
  std::vector<Stretch> empty;
  for (const CountRecord& p : counts)
    for (const CountRecord& q : counts)
      if (p.nu == q.nu && up(p.s + p.error) < down(q.s - q.error))
        empty.push_back({up(p.s + p.error), down(q.s - q.error)});
  std::sort(empty.begin(), empty.end(),
            [](const Stretch& p, const Stretch& q) { return p.lower < q.lower; });
  for (const ValueGroup& q : groups_) {
    double lower = q.lower, upper = q.upper;
    for (const Stretch& s : empty)
      if (s.lower <= lower && lower < s.upper) lower = s.upper;
    std::vector<Stretch> above;
    for (const Stretch& s : empty)
      if (s.lower < upper && upper <= s.upper) above.push_back(s);
    for (const Stretch& s : above) upper = std::min(upper, s.lower);
    const auto s = std::find_if(stretches_.begin(), stretches_.end(), [&](const Stretch& t) {
      return t.below >= 0 && t.lower <= q.lower && q.upper <= t.upper;
    });
    for (index_t j = q.first; j < q.last; ++j) {
      double &low = low_[static_cast<std::size_t>(j)], &high = high_[static_cast<std::size_t>(j)];
      low = lower;
      high = upper;
      if (s != stretches_.end())
        for (const CountRecord& p : counts) {
          if (p.nu <= s->below + j)
            low = std::max(low, down(p.s - p.error));
          else
            high = std::min(high, up(p.s + p.error));
        }
      if (!(low <= high)) return false;
    }
  }
  return true;
}

void Judge::place_values() {
  placed_.clear();
  out_.value_error.assign(static_cast<std::size_t>(in_.returned), 0.0);
  out_.error.assign(static_cast<std::size_t>(m_), 0.0);
  for (index_t i = 0; i < m_; ++i) {
    const double l = lambda_[static_cast<std::size_t>(i)];
    double e = error_[static_cast<std::size_t>(i)], lower = down(l - e), upper = up(l + e);
    if (!low_.empty()) {
      lower = std::max(lower, low_[static_cast<std::size_t>(i)]);
      upper = std::min(upper, high_[static_cast<std::size_t>(i)]);
      e = std::min(e, up(std::max({l - lower, upper - l, 0.0})));
    }
    const index_t j = order_[static_cast<std::size_t>(i)];
    placed_.push_back({l, lower, upper, j < in_.returned, j});
    if (j < in_.returned) out_.value_error[static_cast<std::size_t>(j)] = e;
    out_.error[static_cast<std::size_t>(j)] = e;
  }
  find_zeros();
}

// V7. The zero band is left out on purpose, as far as it was asked for or cannot be told from zero.
// What lies beyond that is a gap: it only matters if it reaches the answer (V8).
void Judge::join_band() {
  if (!(in_.zero_half_width >= 0.0) || !in_.band || !(in_.band->lower < in_.band->upper)) return;
  const CountRecord *lower = band_end(-1.0), *upper = band_end(1.0);
  if (!lower || !upper) {
    gaps_.push_back({in_.band->lower, in_.band->upper, Reason::Band});
    return;
  }
  const double a = down(lower->s - lower->error), b = up(upper->s + upper->error);
  out_.band = ZeroBand{a, b};
  out_.in_band = upper->nu - lower->nu;
  // As many pairs lie beyond such a count as it says: then it is right at the end of the band.
  const auto certain = [&](const double Stretch::* side, double end) {
    return std::any_of(stretches_.begin(), stretches_.end(),
                       [&](const Stretch& s) { return s.below >= 0 && s.*side == end; });
  };
  band_certain_ = certain(&Stretch::upper, a) && certain(&Stretch::lower, b);
  out_.band_error = std::max(lower->error, upper->error);
  const double limit = band_limit(in_);
  if (a < -limit) gaps_.push_back({a, -limit, Reason::Band});
  if (b > limit) gaps_.push_back({limit, b, Reason::Band});
  const Stretch band{std::max(a, -limit), std::min(b, limit)};
  if (!(band.lower <= band.upper)) return;
  joined_ = band;
  known_.push_back(band);
  std::sort(known_.begin(), known_.end(),
            [](const Stretch& p, const Stretch& q) { return p.lower < q.lower; });
  std::vector<Stretch> merged;
  for (const Stretch& s : known_) {
    if (!merged.empty() && s.lower <= merged.back().upper)
      merged.back().upper = std::max(merged.back().upper, s.upper);
    else
      merged.push_back(s);
  }
  known_ = std::move(merged);
}

// The rest of the line, cut where its reasons change: between two counts, theirs; around a count on
// which nothing of ours lies, its error.
void Judge::make_gaps() {
  std::vector<Gap> gaps;
  const auto open = [&](double lo, double hi) {
    std::vector<Stretch> left{{lo, hi}};
    const auto take = [&](const Gap& g) {
      std::vector<Stretch> rest;
      for (const Stretch& s : left) {
        const double a = std::max(s.lower, g.lower), b = std::min(s.upper, g.upper);
        if (!(a <= b)) {
          rest.push_back(s);
          continue;
        }
        gaps.push_back({a, b, g.why});
        if (s.lower < a) rest.push_back({s.lower, a});
        if (b < s.upper) rest.push_back({b, s.upper});
      }
      left = std::move(rest);
    };
    for (const Gap& g : gaps_) take(g);  // of the band
    for (const Gap& g : open_)
      if (g.why != Reason::Short) take(g);
    if (unused_) take(*unused_);
    for (const Gap& g : open_)
      if (g.why == Reason::Short) take(g);
    for (const Stretch& s : left) gaps.push_back({s.lower, s.upper, Reason::Count});
  };
  double at = -kInf;
  for (const Stretch& s : known_) {
    if (s.lower > at) open(at, s.lower);
    at = std::max(at, s.upper);
  }
  if (at < kInf) open(at, kInf);
  gaps_ = std::move(gaps);
}

// In the zero band that was asked for, or in what counts as part of it: nobody wants it.
bool Judge::is_zero(const Placed& p) const {
  return (p.lower >= -in_.zero_half_width && p.upper <= in_.zero_half_width) ||
         (joined_ && p.lower >= joined_->lower && p.upper <= joined_->upper);
}

// V7. What is returned lies outside of that band (a margin for its width as in band_limit()).
void Judge::judge_zeros() {
  const double width = in_.zero_half_width / kVerdictBandSlack;
  for (const Placed& p : placed_)
    if (p.ours && p.lower > -width && p.upper < width) add(Reason::Band);
}

// How far away from the target an eigenvalue in [lo, hi] can lie at most, and at least (in the
// order in which they are asked for).
double Judge::farthest(double lo, double hi) const {
  const double sigma = in_.target.sigma;
  if (nearest()) return up(std::max(hi - sigma, sigma - lo));
  return in_.target.mode == TargetMode::Largest ? -lo : hi;
}

double Judge::first(double lo, double hi) const {
  const double sigma = in_.target.sigma;
  if (nearest()) return std::max(0.0, down(std::max(lo - sigma, sigma - hi)));
  return in_.target.mode == TargetMode::Largest ? -hi : lo;
}

// V8 for nearest, smallest and largest: `far`, how far away the last eigenvalue that is returned
// can be, against `rest`, how near the first one can be that is not.
void Judge::judge_nearest_or_end() {
  const double sigma = in_.target.sigma, sign = in_.target.mode == TargetMode::Largest ? -1.0 : 1.0;
  double far = nearest() ? 0.0 : -kInf, rest = kInf;
  bool last_is_zero = false;
  for (const Placed& p : placed_) {
    if (p.ours) {
      const double x = farthest(p.lower, p.upper);
      if (x >= far) last_is_zero = out_.zero[static_cast<std::size_t>(p.pair)] != 0;
      far = std::max(far, x);
    } else if (const double x = first(p.lower, p.upper); x < rest && !is_zero(p)) {
      rest = x;
      limit_ = Reason::Tie;
    }
  }
  for (const Gap& g : gaps_)
    if (const double x = first(g.lower, g.upper); x < rest) {
      rest = x;
      limit_ = g.why;
    }
  out_.far = sign * far;
  out_.rest = sign * rest;
  if (in_.returned == 0) return;  // NUMBER
  const double size = nearest() ? std::max(std::abs(sigma), far) : std::abs(far);
  // Which of two zeros is nearer is known no better than a zero is. Between values that can be told
  // from zero it has to be known, however small they are.
  out_.allowed = last_is_zero && size <= in_.zero_unit ? in_.zero_unit : kVerdictTie * size;
  out_.doubt = far - rest;
  if (!(out_.doubt <= out_.allowed)) add(limit_);
}

// V8 for an interval [L, U].
void Judge::judge_interval() {
  const double lower = in_.target.lower, upper = in_.target.upper, width = upper - lower;
  const auto outer = [&](double end) {
    return std::max(kVerdictTie * std::abs(end), in_.zero_unit);
  };
  const double out_low = outer(lower), out_up = outer(upper);
  const double in_low = std::min(out_low, kVerdictOpen * width),
               in_up = std::min(out_up, kVerdictOpen * width);
  out_.allowed = std::max(in_low, in_up);
  double deepest = 0.0;
  const auto look = [&](double lo, double hi, Reason why) {
    // How deep [lo, hi] reaches into the interval.
    const double a = std::max(lo, lower), b = std::min(hi, upper);
    if (!(a <= b)) return;
    const double middle = 0.5 * (lower + upper);
    const double from_below = b - lower, from_above = upper - a;
    const double depth = b < middle ? from_below : a > middle ? from_above : 0.5 * width;
    if (depth > deepest) {
      deepest = depth;
      limit_ = why;
    }
    if (hi > lower + in_low && lo < upper - in_up) add(why);
  };
  for (const Placed& p : placed_) {
    if (p.ours) {
      if (p.lower < lower - out_low || p.upper > upper + out_up) add(Reason::Extra);
    } else if (!is_zero(p)) {
      look(p.lower, p.upper, Reason::LeftOut);
    }
  }
  for (const Gap& g : gaps_) look(g.lower, g.upper, g.why);
  out_.doubt = deepest;
}

// V9. The size of a value is its own; near a shift, that of the shift, from which it is told apart.
double Judge::size_of(const Placed& p) const {
  return std::max(std::abs(p.value), nearest() ? std::abs(in_.target.sigma) : 0.0);
}

// An eigenvalue that an earlier verdict has told from zero may be that of this value, and is not
// that of another pair, apart from this one, that tells it from zero now.
bool Judge::told_before(const Placed& p) const {
  const double e = out_.value_error[static_cast<std::size_t>(p.pair)];
  return std::any_of(in_.told.begin(), in_.told.end(), [&](const ToldValue& t) {
    if (!(t.error < e && std::abs(t.value - p.value) <= t.error + e)) return false;
    return std::none_of(placed_.begin(), placed_.end(), [&](const Placed& q) {
      const double f = out_.error[static_cast<std::size_t>(q.pair)];
      return std::abs(q.value) > f && std::abs(q.value - p.value) > f + e &&
             std::abs(q.value - t.value) <= f + t.error;
    });
  });
}

// A zero is a value whose error reaches zero, or one that the rounding of the entries of A may have
// made out of a zero: the null vectors of an assembled matrix have such values, and the residual is
// sharper than that. If it is accurate all the same it is a value like any other.
void Judge::find_zeros() {
  out_.zero.assign(static_cast<std::size_t>(in_.returned), 0);
  for (const Placed& p : placed_) {
    if (!p.ours) continue;
    const double e = out_.value_error[static_cast<std::size_t>(p.pair)];
    out_.zero[static_cast<std::size_t>(p.pair)] =
        zero_by_entries(in_, static_cast<std::size_t>(p.pair), e) ||
        (std::abs(p.value) <= e && !told_before(p));
  }
}

// A zero needs an error of a zero unit only; one of the entries has the error it may have.
double Judge::accuracy_limit(const Placed& p) const {
  const auto j = static_cast<std::size_t>(p.pair);
  const double limit = in_.value_tol * size_of(p);
  if (!out_.zero[j]) return limit;
  const bool by_entries = zero_by_entries(in_, j, out_.value_error[j]);
  return std::max({limit, in_.zero_unit, by_entries ? entries_limit(in_, j) : 0.0});
}

void Judge::judge_accuracy() {
  for (const Placed& p : placed_)
    if (p.ours &&
        !(out_.value_error[static_cast<std::size_t>(p.pair)] <= accuracy_limit(p)))
      add(Reason::Accuracy);
}

// For the report: what the errors are, whatever is allowed.
void Judge::measure_accuracy() {
  if (!in_.weight_proven || (placed_.empty() && in_.returned > 0)) return;
  out_.accuracy = 0.0;
  for (const Placed& p : placed_) {
    if (!p.ours) continue;
    const double e = out_.value_error[static_cast<std::size_t>(p.pair)];
    if (out_.zero[static_cast<std::size_t>(p.pair)])
      ++out_.zero_values;
    else
      out_.accuracy = std::max(out_.accuracy, e / size_of(p));
  }
}

// The known part that the target's sentence starts from.
void Judge::describe_window() {
  // By the counts at its ends where there are any: the error of a zero may be larger than the band.
  // Not where those at the ends of the band are in doubt: there the pairs are known, zeros as well,
  // and the band holds the rest.
  const auto pairs_in = [&](const Stretch& s) {
    // Of several at the same end the one that leaves the least between them.
    const CountRecord *p = nullptr, *q = nullptr;
    for (const CountRecord& r : points_) {
      if ((std::isinf(r.s) ? r.s : up(r.s + r.error)) == s.lower && (!p || r.nu > p->nu)) p = &r;
      if ((std::isinf(r.s) ? r.s : down(r.s - r.error)) == s.upper && (!q || r.nu < q->nu)) q = &r;
    }
    const bool zeros = joined_ && joined_->upper > s.lower && joined_->lower < s.upper;
    if (p && q && (!zeros || band_certain_)) return q->nu - p->nu - (zeros ? out_.in_band : 0);
    const auto pairs =
        static_cast<index_t>(std::count_if(placed_.begin(), placed_.end(), [&](const Placed& x) {
          return x.lower >= s.lower && x.upper <= s.upper &&
                 !(zeros && x.upper > out_.band->lower && x.lower < out_.band->upper);
        }));
    if (p && q && zeros) out_.in_band = q->nu - p->nu - pairs;
    return pairs;
  };
  for (const Stretch& s : known_) out_.known.push_back({s.lower, s.upper, pairs_in(s)});
  const auto contains = [&](const KnownPart& s) {
    switch (in_.target.mode) {
      case TargetMode::Nearest: return s.lower <= in_.target.sigma && in_.target.sigma <= s.upper;
      case TargetMode::Smallest: return s.lower == -kInf;
      case TargetMode::Largest: return s.upper == kInf;
      case TargetMode::Interval: break;
    }
    const double middle = 0.5 * (in_.target.lower + in_.target.upper);
    return s.lower <= middle && middle <= s.upper;
  };
  const auto at = std::find_if(out_.known.begin(), out_.known.end(), contains);
  if (at == out_.known.end()) return;
  Stretch window{at->lower, at->upper};
  if (cleared_) {
    // Unlike two counts, a cleared radius does not say on which side of its end the eigenvalue of a
    // pair lies that is found there: the window ends before it.
    const double lo = cleared_->lower, hi = cleared_->upper;
    for (const ValueGroup& g : groups_) {
      if (at->lower == lo && g.lower < lo && lo <= g.upper) window.lower = up(g.upper);
      if (at->upper == hi && g.lower <= hi && hi < g.upper) window.upper = down(g.lower);
    }
    if (!contains({window.lower, window.upper, 0})) return;
  }
  out_.lower = window.lower;
  out_.upper = window.upper;
  out_.pairs = pairs_in(window);
  for (const CountRecord& p : points_)
    if (std::isfinite(p.s) && (up(p.s + p.error) == at->lower || down(p.s - p.error) == at->upper))
      out_.count_error = std::max(out_.count_error, p.error);
  if (cleared_ && (cleared_->lower == at->lower || cleared_->upper == at->upper))
    out_.count_error = std::max(out_.count_error, in_.cleared->error);
}

// Out of every group on the way in direction dir, a step beyond it.
double Judge::clear(double x, double dir, double step) const {
  for (std::size_t i = 0; i < groups_.size(); ++i) {
    const ValueGroup& g = groups_[dir > 0 ? i : groups_.size() - 1 - i];
    if (x > g.lower - 0.5 * step && x < g.upper + 0.5 * step)
      x = dir > 0 ? g.upper + step : g.lower - step;
  }
  return x;
}

Judge::Tried Judge::tried(double x) const {
  const auto same = [&](const CountRecord& r) { return std::abs(r.s - x) <= 1e-13 * std::abs(x); };
  if (std::any_of(points_.begin(), points_.end(), same)) return Tried::Counted;
  return std::any_of(in_.counts.begin(), in_.counts.end(), same) ? Tried::Failed : Tried::No;
}

// The counts would do if they were exact: on every side of the target, a point that is far enough
// from all pairs to be counted without an error. edge: where the target ends; dir: away from it;
// inside: how far inside it a count may lie; tie: how far beyond the last pair an eigenvalue does
// not matter.
void Judge::ask_again(double edge, double dir, double inside, double tie, double size) {
  const auto in_group = [&](double x) {
    return std::any_of(groups_.begin(), groups_.end(),
                       [&](const ValueGroup& g) { return g.lower <= x && x <= g.upper; });
  };
  const auto usable = [&](double x) {
    return std::isfinite(x) && x >= down(out_.lower) && x <= up(out_.upper) && !in_group(x);
  };
  std::vector<double> points;
  const auto m = static_cast<std::ptrdiff_t>(points_.size());
  const std::ptrdiff_t step = dir > 0.0 ? 1 : -1;
  std::ptrdiff_t first = dir > 0.0 ? 0 : m - 1;
  const auto s = [&](std::ptrdiff_t p) { return points_[static_cast<std::size_t>(p)].s; };
  while (first >= 0 && first < m && !(dir * (s(first) - edge) >= -inside && usable(s(first))))
    first += step;
  if (first >= 0 && first < m) {
    // Up to `last` nothing else was counted; the pairs end at `end`.
    const auto nu = [&](std::ptrdiff_t p) { return points_[static_cast<std::size_t>(p)].nu; };
    std::ptrdiff_t last = first;
    while (last + step >= 0 && last + step < m && usable(s(last + step)) &&
           nu(last + step) == nu(first))
      last += step;
    double end = -dir * kInf;
    for (const ValueGroup& g : groups_)
      if (dir > 0.0 ? g.upper < s(first) : g.lower > s(first))
        end = dir > 0.0 ? std::max(end, g.upper) : std::min(end, g.lower);
    if (std::isfinite(end)) {
      double middle = 0.5 * (s(last) + end);
      if (interval() && dir * (middle - edge) < -0.9 * inside) middle = edge - dir * 0.9 * inside;
      if (std::abs(middle - end) >= 0.3 * tie) points.push_back(middle);
    }
    points.push_back(edge + dir * 0.9 * tie);
    // Such a count has been made and there are more: copies of the last pair, if nothing lies
    // before it.
    if (std::any_of(made_.begin(), made_.end(), [&](const CountRecord& r) {
          return r.error == 0.0 && dir * (r.s - edge) >= 0.0 && dir * (r.s - edge) <= tie;
        }))
      points.push_back(edge - dir * 0.9 * inside);
    points.push_back(s(last));
    for (const double part : {1e-7, 1e-5, 1e-3})
      points.push_back(clear(edge + dir * part * size, dir, part * size));
  } else {
    // The pairs do not reach beyond the edge: others lie there as well, as far as they matter.
    points = {edge - dir * 0.9 * inside, edge - dir * 0.5 * inside};
  }
  for (const double x : points) {
    const bool done = std::any_of(made_.begin(), made_.end(), [&](const CountRecord& r) {
      return std::abs(r.s - x) <= 1e-13 * std::abs(x) && r.maker != CountMaker::Single &&
             !(r.error > 0.0);
    });
    if (in_group(x) || !std::isfinite(x) || done) continue;
    out_.ask.push_back(x);
    return;
  }
}

// How many pairs are missing between the two counts that enclose the target most tightly, outside
// of the zero band, and between which two counts all of them are.
void Judge::count_missing() {
  double lo = in_.target.lower, hi = in_.target.upper;
  if (!interval()) {
    if (!std::isfinite(out_.far)) return;
    lo = nearest()                                ? in_.target.sigma - out_.far
         : in_.target.mode == TargetMode::Largest ? out_.far
                                                  : -kInf;
    hi = nearest()                                ? in_.target.sigma + out_.far
         : in_.target.mode == TargetMode::Largest ? kInf
                                                  : out_.far;
  }
  const auto from = [](const CountRecord& p) { return std::isinf(p.s) ? p.s : up(p.s + p.error); };
  const auto to = [](const CountRecord& p) { return std::isinf(p.s) ? p.s : down(p.s - p.error); };
  const CountRecord *p = &points_.front(), *q = &points_.back();
  for (const CountRecord& r : points_) {
    if (from(r) <= lo && from(r) > from(*p)) p = &r;
    if (to(r) >= hi && to(r) < to(*q)) q = &r;
  }
  const auto lacking = [&](const CountRecord& a, const CountRecord& b) {
    index_t have = 0;
    for (const Placed& x : placed_) have += x.lower <= to(b) && x.upper >= from(a) && !is_zero(x);
    const bool zeros = joined_ && joined_->lower >= from(a) && joined_->upper <= to(b);
    return b.nu - a.nu - (zeros ? out_.in_band : 0) - have;
  };
  const index_t missing = lacking(*p, *q);
  if (missing <= 0) return;
  for (const CountRecord& r : points_)
    if (from(r) > from(*p) && from(r) < to(*q) && lacking(r, *q) >= missing) p = &r;
  for (const CountRecord& r : points_)
    if (to(r) < to(*q) && to(r) > from(*p) && lacking(*p, r) >= missing) q = &r;
  out_.missing = missing;
  out_.missing_lower = from(*p);
  out_.missing_upper = to(*q);
}

// Values whose error is too large for the target or for value_tol, although all counts are exact:
// two counts close beside such a value, or a cluster of them, enclose its eigenvalue.
void Judge::ask_beside() {
  constexpr std::size_t kMostPoints = 6;
  constexpr double kParts[] = {0.3, 0.6, 0.1};
  constexpr double kTogether = 0.35;
  struct Wanted {
    double lower, upper, limit;  ///< values, and by how much an eigenvalue may lie beside them
  };
  std::vector<Wanted> wanted;
  for (const Placed& p : placed_) {
    if (is_zero(p)) continue;
    double limit = kInf;
    const auto need = [&](double most) {
      if (p.upper - p.lower > most) limit = std::min(limit, most);
    };
    if (p.ours) {
      // No count tells a value below a zero unit from zero.
      const double own = in_.value_tol * size_of(p),
                   most = std::abs(p.value) <= in_.zero_unit ? std::max(own, in_.zero_unit) : own;
      if (out_.value_error[static_cast<std::size_t>(p.pair)] > most) need(most);
    }
    if (!interval()) {
      const double edge = in_.target.mode == TargetMode::Largest ? -out_.far : out_.far;
      const bool tie = out_.has(Reason::Tie) || out_.has(Reason::Cluster) ||
                       out_.has(Reason::Place) || out_.has(Reason::Count);
      if (tie && farthest(p.lower, p.upper) > edge - out_.doubt && first(p.lower, p.upper) < edge)
        need(out_.allowed);
    } else {
      for (const double end : {in_.target.lower, in_.target.upper}) {
        const double outer = std::max(kVerdictTie * std::abs(end), in_.zero_unit);
        const double most = std::min(outer, kVerdictOpen * (in_.target.upper - in_.target.lower));
        if (p.lower < end + outer && p.upper > end - outer) need(most);
      }
    }
    if (!(limit < kInf && limit > 0.0)) continue;
    // Values between the same two points: their distance adds to the error of each.
    if (!wanted.empty() &&
        p.value - wanted.back().lower <= kTogether * std::min(limit, wanted.back().limit)) {
      wanted.back().upper = p.value;
      wanted.back().limit = std::min(limit, wanted.back().limit);
    } else {
      wanted.push_back({p.value, p.value, limit});
    }
  }
  const auto ask = [&](double x) {
    const Tried before = tried(x);
    if (before == Tried::No && out_.beside.size() < kMostPoints) out_.beside.push_back(x);
    return before;
  };
  for (const Wanted& w : wanted)
    for (const double dir : {-1.0, 1.0}) {
      Tried before = Tried::Failed;
      for (const double part : kParts)
        if ((before = ask((dir < 0.0 ? w.lower : w.upper) + dir * part * w.limit)) != Tried::Failed)
          break;
      if (before != Tried::Counted) continue;
      // That says nothing as long as the eigenvalue may lie farther away than anybody has counted.
      for (const ValueGroup& g : groups_)
        if (g.lower <= w.upper && w.lower <= g.upper) {
          const double end = dir < 0.0 ? g.lower : g.upper;
          const bool beyond = std::any_of(made_.begin(), made_.end(), [&](const CountRecord& p) {
            return p.error == 0.0 && dir * (p.s - end) >= 0.0;
          });
          const double step = std::max(0.1 * g.error, w.limit);
          if (!beyond) ask(clear(end + dir * step, dir, step));
        }
    }
}

// The points of `ask` (judge() calls this for counts taken as exact). What decides is one count
// just beyond the last eigenvalue that is returned, on every side the target has: with all pairs up
// to there found, nothing else can be missing. Where the count shows more than was found, that may
// lie between that eigenvalue and the point, or be a further copy of the last one: one just before
// it.
void Judge::find_questions() {
  for (const Gap& g : open_)
    if (g.why == Reason::Cluster) {
      const CountRecord &p = points_[g.count - 1], &q = points_[g.count];
      const index_t have = std::max<index_t>(0, ended(q.s) - begun(p.s));
      if (out_.missing == 0) out_.missing_lower = p.s;
      out_.missing += std::max<index_t>(0, q.nu - p.nu - have);
      out_.missing_upper = q.s;
    }
  if (!interval() && !std::isfinite(out_.far)) return;
  ask_beside();
  const auto floor = [&](double x) { return std::max(std::abs(x), in_.zero_unit); };
  if (out_.doubt <= out_.allowed && out_.lower <= out_.upper) {
    const double sigma = in_.target.sigma, tie = out_.allowed;
    switch (in_.target.mode) {
      case TargetMode::Nearest:
        ask_again(sigma - out_.far, -1.0, tie, tie, floor(std::max(std::abs(sigma), out_.far)));
        ask_again(sigma + out_.far, 1.0, tie, tie, floor(std::max(std::abs(sigma), out_.far)));
        break;
      case TargetMode::Smallest:
        ask_again(out_.far, 1.0, tie, tie, floor(out_.far));
        break;
      case TargetMode::Largest:
        ask_again(out_.far, -1.0, tie, tie, floor(out_.far));
        break;
      case TargetMode::Interval: {
        const double lower = in_.target.lower, upper = in_.target.upper;
        const auto end = [&](double x, double dir) {
          const double outer = std::max(kVerdictTie * std::abs(x), in_.zero_unit);
          ask_again(x, dir, std::min(outer, kVerdictOpen * (upper - lower)), outer, floor(x));
        };
        end(lower, -1.0);
        end(upper, 1.0);
        break;
      }
    }
    return;
  }
  double worst = 0.0;
  for (const double e : out_.value_error) worst = std::max(worst, e);
  // from: where the last one ends; dir: away from what is asked for; size: its scale.
  const auto look = [&](double from, double back, double dir, double size) {
    for (const double part : {1e-7, 1e-5, 1e-3}) {
      const double step = std::max(part * size, 4.0 * worst);
      const double x = clear(from + dir * step, dir, step);
      const Tried before = tried(x);
      if (before == Tried::Counted) break;
      if (before == Tried::Failed) continue;
      out_.ask.push_back(x);
      return;
    }
    const double step = 0.5 * kVerdictTie * size, x = clear(back - dir * step, -dir, step);
    if (tried(x) == Tried::No) out_.ask.push_back(x);
  };
  if (interval()) {
    look(in_.target.lower, in_.target.lower, -1.0, floor(in_.target.lower));
    look(in_.target.upper, in_.target.upper, +1.0, floor(in_.target.upper));
  } else if (nearest()) {
    // Where the last ones begin, seen from sigma.
    double back = out_.far;
    for (const ValueGroup& g : groups_) {
      const double end = std::max(g.upper - in_.target.sigma, in_.target.sigma - g.lower);
      if (end >= out_.far * (1.0 - 4.0 * kUnit))
        back = std::min(back, std::max(g.lower - in_.target.sigma, in_.target.sigma - g.upper));
    }
    const double size = floor(std::max(std::abs(in_.target.sigma), out_.far));
    look(in_.target.sigma - out_.far, in_.target.sigma - back, -1.0, size);
    look(in_.target.sigma + out_.far, in_.target.sigma + back, +1.0, size);
  } else {
    look(out_.far, out_.far, in_.target.mode == TargetMode::Largest ? -1.0 : 1.0, floor(out_.far));
  }
  if (out_.band)
    out_.ask.erase(std::remove_if(out_.ask.begin(), out_.ask.end(),
                                  [&](double x) {
                                    return x >= out_.band->lower && x <= out_.band->upper;
                                  }),
                   out_.ask.end());
}

std::string Judge::sentence() const {
  std::string s;
  if (!in_.counting) return "nothing was counted: other eigenvalues may be missing";
  if (out_.lower <= out_.upper) {
    s = "every eigenvalue in [" + number(out_.lower) + ", " + number(out_.upper) + "]";
    if (out_.band)
      s += " outside of the zero band (" + number(out_.band->lower) + ", " +
           number(out_.band->upper) + "), in which " + std::to_string(out_.in_band) +
           " were counted,";
    s += " is one of the " + std::to_string(out_.pairs) + " found there";
    if (cleared_)
      s += ", with probability 1 - " + number(in_.cleared->failure_probability);
  }
  if (out_.success) {
    if (interval()) {
      s += "; all in the interval are returned";
    } else {
      s += "; no other eigenvalue is ";
      s += nearest()                                 ? "nearer to sigma"
           : in_.target.mode == TargetMode::Smallest ? "smaller"
                                                     : "larger";
      s += " than one that is returned";
    }
    if (out_.doubt > 0.0) s += ", up to " + number(out_.doubt);
  }
  for (const Reason r : out_.reasons)
    s += (s.empty() ? "" : "; ") + std::string(reason_code(r)) + ": " + reason_sentence(r);
  return s;
}

void Judge::finish() {
  constexpr Reason kFail[] = {Reason::NotFinite, Reason::Weight,         Reason::Residual,
                              Reason::Dependent, Reason::Orthonormality, Reason::NoCount,
                              Reason::Excess,    Reason::Count,          Reason::Place,
                              Reason::Cluster,   Reason::Band};
  const bool fails = std::any_of(std::begin(kFail), std::end(kFail),
                                 [&](Reason r) { return out_.has(r); });
  const bool window = out_.lower <= out_.upper;
  out_.passed = in_.counting && window && !fails;
  if (in_.counting && !window && out_.reasons.empty()) add(limit_);
  out_.success = out_.reasons.empty() && (out_.passed || !in_.counting);
  if (out_.passed) {
    out_.by_radius = cleared_.has_value();
    out_.rigorous = !cleared_ || in_.cleared->proven;
    out_.failure_probability = cleared_ ? in_.cleared->failure_probability : 0.0;
  }
  const bool refused = !out_.passed;
  out_.status = !in_.counting ? VerdictStatus::NotCounted
                : out_.success ? VerdictStatus::Proven
                : refused      ? VerdictStatus::Refused
                               : VerdictStatus::Narrower;
  measure_accuracy();
  if (!in_.weight_proven)
    out_.value_error.assign(static_cast<std::size_t>(in_.returned),
                            std::numeric_limits<double>::quiet_NaN());
  out_.statement = sentence();
}

Verdict Judge::run() {
  const auto refuse = [&](Reason r) {
    add(r);
    if (out_.value_error.empty())
      out_.value_error.assign(static_cast<std::size_t>(in_.returned),
                              std::numeric_limits<double>::quiet_NaN());
    finish();
    return out_;
  };
  if (!numbers_are_finite()) return refuse(Reason::NotFinite);
  if (!in_.weight_proven && in_.counting) add(Reason::Weight);
  for (index_t j = 0; j < in_.returned; ++j)
    if (!(in_.backward_error[static_cast<std::size_t>(j)] <= residual_limit(in_.tol)))
      add(Reason::Residual);
  if (!interval() && in_.returned != in_.target.k) add(Reason::Number);
  if (!(in_.gram < 0.5)) return refuse(Reason::Dependent);
  if (!(in_.overlap <= kVerdictOverlap)) add(Reason::Orthonormality);
  sort_pairs();
  groups_ = value_groups(lambda_, residual_, in_.gram);
  sharpen();
  place_values();
  if (!in_.counting) {
    finish();
    return out_;
  }
  if (in_.counts.empty() && !in_.cleared) return refuse(Reason::NoCount);
  if (!find_known() || !enclose_by_counts()) return refuse(Reason::Excess);
  sharpen();
  place_values();
  join_band();
  make_gaps();
  judge_zeros();
  if (interval())
    judge_interval();
  else
    judge_nearest_or_end();
  judge_accuracy();
  describe_window();
  if (questions_)
    find_questions();
  else
    count_missing();
  finish();
  return out_;
}

}  // namespace

std::vector<ValueGroup> value_groups(const std::vector<double>& lambda,
                                     const std::vector<double>& residual, double gram) {
  std::vector<ValueGroup> out;
  for (index_t last = 1; last <= static_cast<index_t>(lambda.size()); ++last) {
    ValueGroup g;
    g.first = last - 1;
    g.last = last;
    for (;;) {
      double sum = 0.0;
      for (index_t j = g.first; j < g.last; ++j)
        sum += residual[static_cast<std::size_t>(j)] * residual[static_cast<std::size_t>(j)];
      const double lo = lambda[static_cast<std::size_t>(g.first)],
                   hi = lambda[static_cast<std::size_t>(g.last - 1)];
      const double sums = 1.0 + 4.0 * kUnit * static_cast<double>(g.size());
      g.error = (0.5 * gram * (hi - lo) + std::sqrt(sum) * sums) / (1.0 - gram) * kSlack;
      g.lower = down(lo - g.error);
      g.upper = up(hi + g.error);
      if (out.empty() || out.back().upper < g.lower) break;
      g.first = out.back().first;
      out.pop_back();
    }
    out.push_back(g);
  }
  return out;
}

double entries_limit(const VerdictInput& in, std::size_t j) {
  if (j >= in.entries.size()) return 0.0;
  return std::min(kVerdictEntryUnits * in.entries[j], kVerdictZeroUnits * in.zero_unit);
}

bool zero_by_entries(const VerdictInput& in, std::size_t j, double error) {
  const double size = std::abs(in.lambda[j]);
  return size + error <= entries_limit(in, j) && !(error <= in.value_tol * size);
}

Verdict judge(const VerdictInput& in) {
  Verdict v = Judge(in).run();
  if (v.success || !in.counting) return v;
  // What would help: the verdict if every count were exact. If that is a success, the ends of its
  // window have to be counted again, so that their errors no longer matter.
  VerdictInput exact = in;
  const auto failed = [&](double s) {
    return std::any_of(in.counts.begin(), in.counts.end(), [&](const CountRecord& r) {
      return r.s == s && r.maker != CountMaker::Single && !(r.error >= 0.0);
    });
  };
  exact.counts.clear();
  for (CountRecord r : in.counts) {
    if (r.error > 0.0 && failed(r.s)) continue;
    r.error = std::min(r.error, 0.0);
    exact.counts.push_back(r);
  }
  Verdict w = Judge(exact, in.counts).run();
  if (w.has(Reason::Excess)) w = Judge(in, in.counts).run();
  if (w.missing > 0) {
    v.missing = w.missing;
    v.missing_lower = w.missing_lower;
    v.missing_upper = w.missing_upper;
  }
  const auto again = [&](double s) {
    const auto at = [&](const CountRecord& r) { return r.s == s && r.error == 0.0; };
    if (std::none_of(in.counts.begin(), in.counts.end(), at) &&
        std::find(v.ask.begin(), v.ask.end(), s) == v.ask.end())
      v.ask.push_back(s);
  };
  const double limit = 0.995 * band_limit(in);
  if (in.band &&
      (!v.band || v.has(Reason::Band) || v.band->lower < -limit || v.band->upper > limit)) {
    // At the ends of the band; where that is in vain or they are too far out, as far as it may be.
    for (const double sign : {-1.0, 1.0}) {
      const double end = sign > 0.0 ? in.band->upper : in.band->lower;
      if (std::abs(end) <= limit && !failed(end))
        again(end);
      else if (!failed(sign * limit))
        again(sign * limit);
    }
  }
  // The rest has to wait where it depends on the band.
  if (!v.ask.empty() && !w.success) return v;
  // No count at the ends helps against what is left if all counts are exact; one beside a value
  // may.
  const auto of_values = [](Reason r) {
    return r == Reason::Accuracy || r == Reason::Tie || r == Reason::Extra || r == Reason::LeftOut;
  };
  const auto at_ends = [&](Reason r) {
    return r != Reason::Residual && r != Reason::Orthonormality && r != Reason::Number &&
           !(of_values(r) && w.has(r));
  };
  if (std::any_of(v.reasons.begin(), v.reasons.end(), at_ends))
    for (const double s : w.ask) again(s);
  for (const double s : w.beside) again(s);
  return v;
}

double residual_limit(double tol) {
  return tol + std::min(tol, 8.0 * kUnit);
}

bool Verdict::has(Reason r) const {
  return std::find(reasons.begin(), reasons.end(), r) != reasons.end();
}

const char* count_maker_name(CountMaker maker) {
  switch (maker) {
    case CountMaker::Shift: return "shift";
    case CountMaker::Main: return "main_factorization";
    case CountMaker::Counter: return "inertia_counter";
    case CountMaker::Helper: return "helper";
    case CountMaker::Single: return "single_precision";
  }
  return "unknown";
}

const char* b_sign_name(BSign sign) {
  switch (sign) {
    case BSign::Unknown: return "unknown";
    case BSign::Definite: return "definite";
    case BSign::Indefinite: return "indefinite";
    case BSign::Undecided: return "undecided";
  }
  return "unknown";
}

const char* reason_code(Reason r) {
  switch (r) {
    case Reason::NotFinite: return "NAN";
    case Reason::Weight: return "WEIGHT";
    case Reason::Residual: return "RESIDUAL";
    case Reason::Number: return "NUMBER";
    case Reason::Dependent: return "DEPENDENT";
    case Reason::Orthonormality: return "ORTH";
    case Reason::NoCount: return "NOCOUNT";
    case Reason::Excess: return "EXCESS";
    case Reason::Count: return "COUNT";
    case Reason::Place: return "PLACE";
    case Reason::Cluster: return "CLUSTER";
    case Reason::Band: return "BAND";
    case Reason::Short: return "SHORT";
    case Reason::Tie: return "TIE";
    case Reason::LeftOut: return "LEFTOUT";
    case Reason::Extra: return "EXTRA";
    case Reason::Accuracy: return "ACC";
    case Reason::BSign: return "BSIGN";
  }
  return "UNKNOWN";
}

const char* reason_sentence(Reason r) {
  switch (r) {
    case Reason::NotFinite: return "a value, a vector or a residual is not a finite number";
    case Reason::Weight:
      return "B is not proven positive definite: no bound for its smallest eigenvalue";
    case Reason::Residual: return "a pair misses the residual tolerance";
    case Reason::Number: return "the number of pairs is not the one asked for";
    case Reason::Dependent: return "the eigenvectors are not independent";
    case Reason::Orthonormality: return "the eigenvectors are not B-orthonormal";
    case Reason::NoCount: return "no count of eigenvalues could be made";
    case Reason::Excess: return "more pairs were found than eigenvalues counted";
    case Reason::Count: return "rounding errors can have changed a count that is needed";
    case Reason::Place: return "a pair lies on an end of a counted window";
    case Reason::Cluster: return "the counts show eigenvalues that were not found";
    case Reason::Band: return "the zero band is not the one that was asked for";
    case Reason::Short: return "the counts do not reach as far as the pairs";
    case Reason::Tie: return "a pair that is not returned may be as near as one that is";
    case Reason::LeftOut: return "a pair found in the interval is not returned";
    case Reason::Extra: return "a returned eigenvalue may lie outside of the interval";
    case Reason::Accuracy: return "the proven error of a value is larger than value_tol";
    case Reason::BSign:
      return "rounding hides whether B is positive definite or indefinite (its least eigenvalue is "
             "too close to zero): a problem = generalized_definite or generalized_indefinite says "
             "which it is";
  }
  return "";
}

const char* verdict_status_name(VerdictStatus s) {
  switch (s) {
    case VerdictStatus::Proven: return "proven";
    case VerdictStatus::Narrower: return "narrower";
    case VerdictStatus::Refused: return "refused";
    case VerdictStatus::NotCounted: return "not_counted";
  }
  return "unknown";
}

}  // namespace hs::driver
