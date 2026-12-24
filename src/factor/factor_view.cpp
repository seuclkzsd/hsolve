// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Reading the factors of MUMPS 5.8.2 in place (factor_view.hpp).
#include "factor/factor_view.hpp"

#include <mutex>

#include "factor/mumps_api.hpp"
#include "hsolve/error.hpp"
#include "hsolve/types.hpp"

namespace hs::mumps {

static_assert(sizeof(MUMPS_INT) == sizeof(int), "MUMPS' integer arrays are read as int");

/// TYPE HSOLVE_FACTORS of patches/mumps-5.8.2-factor-view.patch, field by field.
struct RawFactors {
  int n, nsteps, l0_threads, pad;
  std::int64_t lis, ls;
  const int *keep, *infog, *is;
  const void* s;
  const int* ptlust;
  const std::int64_t* ptrfac;
  const int *step, *dad, *l0_mapping;
  const double *rowsca, *colsca;
};

// Weak: a MUMPS without the patch still links, and the functions are then null.
extern "C" {
__attribute__((weak)) int hsolve_dmumps_factors(int instance, RawFactors* f, int l0_capacity,
                                                const void** l0_a, std::int64_t* l0_la);
__attribute__((weak)) int hsolve_zmumps_factors(int instance, RawFactors* f, int l0_capacity,
                                                const void** l0_a, std::int64_t* l0_la);
}

namespace {

using RawFunction = int (*)(int, RawFactors*, int, const void**, std::int64_t*);

template <class S>
RawFunction raw_function() {
  if constexpr (is_complex_v<S>)
    return hsolve_zmumps_factors;
  else
    return hsolve_dmumps_factors;
}

// Positions in the header of a front (mumps_headers.h; the fields after the first KEEP(222) entries
// as MUMPS_SOL_GET_NPIV_LIELL_IPOS reads them).
constexpr int kHeaderSize = 14;   // KEEP(IXSZ) in core
constexpr int kRecordLength = 0;  // XXI
constexpr int kLowRank = 8;       // XXLR
constexpr int kBelow = kHeaderSize, kPivots = kHeaderSize + 3, kStep = kHeaderSize + 4,
              kSlaves = kHeaderSize + 5;
constexpr int kRows = kHeaderSize + 6;  // with no slaves

[[noreturn]] void corrupt(const std::string& what) {
  HS_THROW(Internal, "the factors of MUMPS are not laid out as in 5.8.2: " << what);
}

// Settings under which the factors look different. Every entry is what hsolve's own settings give
// in core; the text names what another value means.
void check_settings(const RawFactors& r) {
  const auto keep = [&](int i) { return r.keep[i - 1]; };
  const struct {
    int entry, value;
    const char* meaning;
  } expected[] = {
      {50, 2, "not a symmetric indefinite factorization"},
      {201, 0, "factors out of core or discarded"},
      {486, 0, "block low-rank factors"},
      {38, 0, "a ScaLAPACK root"},
      {20, 0, "a rank-revealing root"},
      {60, 0, "a Schur complement"},
      {23, 0, "a column permutation"},
      {222, kHeaderSize, "another front header"},
  };
  for (const auto& e : expected)
    if (keep(e.entry) != e.value)
      HS_THROW(Unsupported, "the factors cannot be exported: " << e.meaning << " (KEEP(" << e.entry
                                                               << ") = " << keep(e.entry) << ")");
  if (keep(459) < 1 || keep(460) < 1)
    corrupt("panel sizes " + std::to_string(keep(459)) + ", " + std::to_string(keep(460)));
  if (r.infog[0] < 0)
    HS_THROW(Unsupported, "the factors cannot be exported: the factorization failed");
  if (r.infog[27] != 0)
    HS_THROW(Unsupported, "the factors cannot be exported: " << r.infog[27] << " null pivots");
}

// Every child before its parent, by the parent links of the assembly tree; siblings stay in order.
template <class S>
void sort_fronts(std::vector<FrontView<S>>& fronts, const std::vector<int>& parent) {
  const int count = static_cast<int>(fronts.size());
  std::vector<int> child(static_cast<std::size_t>(count) + 1, -1),
      sibling(static_cast<std::size_t>(count), -1);
  for (int i = count - 1; i >= 0; --i) {
    const int p = parent[i] < 0 ? count : parent[i];  // the roots hang below one more node
    sibling[i] = child[p];
    child[p] = i;
  }
  std::vector<FrontView<S>> sorted;
  sorted.reserve(fronts.size());
  std::vector<int> path;
  for (int root = child[count]; root >= 0; root = sibling[root]) {
    path.push_back(root);
    while (!path.empty()) {
      const int i = path.back();
      if (child[i] >= 0) {
        const int down = child[i];
        child[i] = sibling[down];
        path.push_back(down);
      } else {
        sorted.push_back(fronts[i]);
        path.pop_back();
      }
    }
  }
  if (static_cast<int>(sorted.size()) != count) corrupt("the assembly tree has a cycle");
  fronts.swap(sorted);
}

}  // namespace

template <class S>
std::string factor_view_obstacle(const std::string& version) {
  if (version != "5.8.2")
    return "it reads the internal arrays of MUMPS 5.8.2, this is MUMPS " + version;
  if (raw_function<S>() == nullptr)
    return "this MUMPS was built without patches/mumps-5.8.2-factor-view.patch (hsolve's default "
           "build has it)";
  return {};
}

template <class S>
FactorView<S> view_factors(int instance, const std::string& version) {
  const std::string obstacle = factor_view_obstacle<S>(version);
  if (!obstacle.empty()) HS_THROW(Unsupported, "the factors cannot be exported: " << obstacle);

  RawFactors r{};
  std::vector<const void*> l0_values;
  std::vector<std::int64_t> l0_length;
  {
    // It looks into a table that JOB = -1 and -2 change.
    std::lock_guard<CallMutex> lock(call_mutex());
    const RawFunction raw = raw_function<S>();
    int rc = raw(instance, &r, 0, nullptr, nullptr);
    if (rc == 0 && r.l0_threads > 0) {
      l0_values.resize(static_cast<std::size_t>(r.l0_threads));
      l0_length.resize(static_cast<std::size_t>(r.l0_threads));
      rc = raw(instance, &r, r.l0_threads, l0_values.data(), l0_length.data());
    }
    if (rc == 2)
      HS_THROW(Unsupported, "the factors cannot be exported: MUMPS holds none in memory");
    if (rc != 0) corrupt("no arrays (" + std::to_string(rc) + ")");
  }
  check_settings(r);

  FactorView<S> view;
  view.order = r.n;
  view.negative_pivots = r.infog[11];
  view.scaling = r.rowsca;
  view.max_panels = r.keep[458];
  view.min_panel = r.keep[459];
  if (r.rowsca != nullptr)
    for (int i = 0; i < r.n; ++i)
      if (r.rowsca[i] != r.colsca[i]) corrupt("different row and column scaling");

  std::vector<int> front_of(static_cast<std::size_t>(r.nsteps), -1);
  std::vector<int> parent_step;
  std::int64_t pivots = 0;
  view.fronts.reserve(static_cast<std::size_t>(r.nsteps));
  for (int step = 1; step <= r.nsteps; ++step) {
    const std::string where = "front " + std::to_string(step);
    const std::int64_t start = r.ptlust[step - 1];  // 1-based
    if (start < 1 || start - 1 + kRows > r.lis) corrupt(where + " has no header");
    const int* h = r.is + (start - 1);
    const int below = h[kBelow], npiv = h[kPivots];
    if (h[kSlaves] != 0)
      HS_THROW(Unsupported, "the factors cannot be exported: " << where << " is distributed");
    if (h[kLowRank] != 0)
      HS_THROW(Unsupported, "the factors cannot be exported: " << where << " is low rank");
    if (h[kStep] != step) corrupt(where + " has the header of front " + std::to_string(h[kStep]));
    if (below < 0 || npiv < 0 || npiv > r.n || below > r.n - npiv)
      corrupt(where + " has impossible sizes");
    const std::int64_t nrow = static_cast<std::int64_t>(npiv) + below;
    const std::int64_t header = kRows + nrow + npiv;  // the rows, then the kinds of the pivots
    if (h[kRecordLength] < header || start - 1 + header > r.lis)
      corrupt(where + " has a short header");

    const int dad = r.dad[step - 1];
    if (dad < 0 || dad > r.n) corrupt(where + " has no valid parent");
    front_of[step - 1] = static_cast<int>(view.fronts.size());
    parent_step.push_back(dad == 0 ? 0 : r.step[dad - 1]);
    FrontView<S> f;
    f.npiv = npiv;
    f.nrow = static_cast<int>(nrow);
    f.rows = h + kRows;
    f.kind = h + kRows + nrow;
    for (int i = 0; i < npiv; ++i)
      if (f.kind[i] < 0 && (++i == npiv || f.kind[i] < 0)) corrupt(where + " cuts a 2x2 pivot");
    if (npiv > 0) {
      const int thread =
          r.l0_mapping != nullptr ? r.l0_mapping[step - 1] : 0;  // 1-based, 0: above the L0 layer
      if (thread < 0 || thread > r.l0_threads) corrupt(where + " belongs to no thread");
      const S* base = static_cast<const S*>(thread > 0 ? l0_values[thread - 1] : r.s);
      const std::int64_t length = thread > 0 ? l0_length[thread - 1] : r.ls;
      const std::int64_t at = r.ptrfac[step - 1];  // 1-based
      if (at < 1 || at > length) corrupt(where + " has no values");
      f.values = base + (at - 1);
      const S* below_pivots = view.panels(f, [](int, int, const S*) {});
      if (below_pivots - base + static_cast<std::int64_t>(below) * npiv > length)
        corrupt(where + " has too few values");
    }
    pivots += npiv;
    view.fronts.push_back(f);
  }
  if (pivots != r.n) corrupt(std::to_string(pivots) + " pivots for order " + std::to_string(r.n));

  std::vector<int> parent(view.fronts.size());
  for (std::size_t i = 0; i < parent.size(); ++i) {
    if (parent_step[i] < 0 || parent_step[i] > r.nsteps) corrupt("a parent outside the tree");
    parent[i] = parent_step[i] == 0 ? -1 : front_of[parent_step[i] - 1];
  }
  sort_fronts(view.fronts, parent);
  // Fronts whose pivots were all delayed to their parent hold nothing.
  view.fronts.erase(std::remove_if(view.fronts.begin(), view.fronts.end(),
                                   [](const auto& f) { return f.npiv == 0; }),
                    view.fronts.end());
  return view;
}

#define HS_INSTANTIATE_FACTOR_VIEW(S)                              \
  template FactorView<S> view_factors<S>(int, const std::string&); \
  template std::string factor_view_obstacle<S>(const std::string&);

HS_FOR_EACH_SCALAR(HS_INSTANTIATE_FACTOR_VIEW)
#undef HS_INSTANTIATE_FACTOR_VIEW

}  // namespace hs::mumps
