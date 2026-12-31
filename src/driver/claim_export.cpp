// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
#include "driver/claim_export.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <new>
#include <system_error>
#include <utility>

#if defined(__GLIBC__)
#include <malloc.h>
#endif

#include <nlohmann/json.hpp>

#include "hsolve/error.hpp"
#include "hsolve/io.hpp"
#include "hsolve/util.hpp"
#include "util/parallel_file.hpp"

namespace hs::driver {

namespace fs = std::filesystem;

namespace {

constexpr const char* kClaim = "claim.json";
constexpr const char* kMarker = "claim.json.partial";

// Where an end is tried when it is crowded or its count is not reproduced: farther out
// (ClaimEnd::inward: in) by these fractions of max(scale, |s|). The count must stay nu, so no
// eigenvalue is passed. The first is far above end_resolution and far below the usual gaps.
constexpr double kEndSteps[] = {0.0, 1e-6, 1e-8, 1e-4};

// Buffers of write_factors(): bytes per variable, and row indices as a share of the factor entries.
constexpr double kBytesPerVariable = 41.0;
constexpr double kRowShare = 0.1;
// The size of a file: the entries of the factors and 12 to 15% for the squares of the pivot blocks,
// the indices and D.
constexpr double kFileShare = 1.2;

nlohmann::ordered_json end_json(const ClaimEnd& end, const FactorFile* file, const char* name) {
  nlohmann::ordered_json j;
  if (file) {
    j["shift"] = file->shift;
    j["negatives"] = file->negative_pivots;
    j["file"] = name;
  } else {
    HS_ASSERT(!std::isfinite(end.s), "a finite window end without a factorization");
    j["shift"] = nullptr;
  }
  return j;
}

}  // namespace

ClaimExport::ClaimExport(const SolverConfig& cfg, bool helpers) : dir_(cfg.export_certificate) {
  if (cfg.inertia_check == Toggle::Off || cfg.certificate == CertificateMode::Off)
    HS_THROW(InvalidInput, "export_certificate needs the certificate, which is switched off");
  if (helpers)
    HS_THROW(Unsupported,
             "export_certificate: not with several processes (hsolve-mpi); use one process");
  if (cfg.problem == ProblemType::GeneralizedIndefinite) require_definite(cfg.problem, cfg.method);
  const std::string obstacle =
      make_mumps_factorization<double>(FactorOptions{})->write_factors_obstacle();
  if (!obstacle.empty())
    HS_THROW(Unsupported, "export_certificate: this build cannot write factors: " << obstacle);

  std::error_code ec;
  const bool existed = fs::exists(dir_, ec);
  if (existed && !(fs::is_directory(dir_, ec) && fs::is_empty(dir_, ec)))
    HS_THROW(Io,
             "export_certificate: '" << dir_.string() << "' exists and is not an empty directory");
  if (!existed) {
    fs::create_directories(dir_, ec);
    if (ec)
      HS_THROW(Io, "export_certificate: cannot create '" << dir_.string() << "': " << ec.message());
    created_.push_back(dir_);
  }
  // Until claim.json replaces it, the marker says that the directory is not complete.
  std::ofstream marker(dir_ / kMarker);
  marker << "hsolve is writing this directory, or was interrupted\n";
  marker.close();
  if (!marker) {
    fs::remove(dir_ / kMarker, ec);  // the destructor does not run
    if (!existed) fs::remove(dir_, ec);
    HS_THROW(Io, "export_certificate: cannot write to '" << dir_.string() << "'");
  }
  created_.push_back(dir_ / kMarker);
  in_memory_ = util::on_tmpfs(dir_.string());
}

ClaimExport::~ClaimExport() {
  if (complete_) return;
  std::error_code ec;
  for (auto it = created_.rbegin(); it != created_.rend(); ++it) fs::remove(*it, ec);
}

void ClaimExport::require_definite(ProblemType type, Method method) {
  if (type == ProblemType::GeneralizedIndefinite || method == Method::ShiftInvertKrylovSchur)
    HS_THROW(Unsupported,
             "export_certificate: only for problems with a positive definite B solved by "
             "shift_invert_lanczos; otherwise there is no count to certify");
}

template <class T>
void ClaimExport::plan_memory(Ctx& c, SparseFactorization<T>& fac) const {
  const double cap = fac.options().max_memory_mb;
  if (!(cap > 0)) return;
  const FactorEstimate est = fac.estimate();
  // Single-precision or BLR factors of a complex matrix are those of its real embedding; what is
  // written then is its L D L^H, with half the entries (end_file()).
  FactorOptions exact = fac.options();
  exact.precision = FactorPrecision::Double;
  exact.blr = exact.blr_estimates = false;
  const double share = fac.stats().complex_form == ComplexForm::RealEmbedding &&
                               resolved_complex_form<T>(exact) == ComplexForm::Hermitian
                           ? 0.5
                           : 1.0;
  const double entries_mb = share * 8.0 * static_cast<double>(est.factor_entries) / 1e6;
  const double buffers = kBytesPerVariable * static_cast<double>(fac.pivot_order().size()) / 1e6 +
                         kRowShare * entries_mb;
  // Files on a tmpfs are memory too: two ends, or four beside a zero band.
  const double files =
      in_memory_ ? (c.cfg.zero_filter_tol >= 0.0 ? 4.0 : 2.0) * kFileShare * entries_mb : 0.0;
  const double factors =
      share * est.incore_mb * (fac.options().precision == FactorPrecision::Single ? 2.0 : 1.0);
  event(c, "certificate_export_memory",
        {{"factors_mb", factors}, {"buffers_mb", buffers}, {"files_mb", files}, {"cap_mb", cap}});
  if (factors + buffers + files > cap)
    HS_THROW(OutOfMemoryBudget,
             "export_certificate needs double-precision factors in core: "
                 << factors << " MB, " << buffers << " MB to write them"
                 << (in_memory_ ? " and " + fmt(files) + " MB for files on a tmpfs" : "")
                 << " exceed the budget of " << cap << " MB");
  fac.set_max_memory_mb(cap - buffers - files);
}

void ClaimExport::rename(const fs::path& from, const fs::path& to) {
  std::error_code ec;
  fs::rename(from, to, ec);
  if (ec)
    HS_THROW(
        Io, "cannot rename '" << from.string() << "' to '" << to.string() << "': " << ec.message());
  std::replace(created_.begin(), created_.end(), from, to);
}

void ClaimExport::remove(const fs::path& path) {
  std::error_code ec;
  fs::remove(path, ec);
  created_.erase(std::remove(created_.begin(), created_.end(), path), created_.end());
}

template <class T>
void ClaimExport::write_factors(Ctx& c, const SparseFactorization<T>& fac, double s) {
  const Timer timer;
  const fs::path path = dir_ / ("factor" + std::to_string(++files_) + ".ldl.partial");
  const FactorFile file = fac.write_factors(path.string());
  created_.push_back(path);
  HS_ASSERT(file.shift == s, "the factorization is not that of the window end");
  kept_.push_back({s, fac.inertia().neg, file, path});
  event(c, "certificate_export_factors",
        {{"shift", s},
         {"negatives", static_cast<std::int64_t>(file.negative_pivots)},
         {"bytes", file.bytes},
         {"seconds", timer.seconds()}});
}

template <class T>
void ClaimExport::keep(Ctx& c, const SparseFactorization<T>& fac, double s) {
  if (!failure_.empty() || c.held.shift != s || c.held.detection_off ||
      !fac.write_factors_obstacle().empty())
    return;
  if (std::any_of(kept_.begin(), kept_.end(), [&](const Kept& k) { return k.s == s; })) return;
  const PhaseScope phase(c.clock, Phase::Certificate);
  const Timer timer;
  try {
    write_factors(c, fac, s);
  } catch (const Error& e) {
    failure_ = e.what();
  } catch (const std::bad_alloc&) {
    failure_ = "allocation failure (std::bad_alloc)";
  }
  seconds_ += timer.seconds();
}

void ClaimExport::restart() {
  for (const Kept& k : kept_) remove(k.path);
  kept_.clear();
  windows_.clear();
  passed_ = false;
  pairs_ = 0;
  note_.clear();
  obstacle_.clear();
}

void ClaimExport::set_windows(std::vector<ClaimWindow> windows, index_t pairs, std::string note) {
  windows_ = std::move(windows);
  passed_ = true;
  pairs_ = pairs;
  note_ = std::move(note);
}

// The factorization of an end: the kept one with the end's count, or one made here.
template <class T>
const ClaimExport::Kept& ClaimExport::end_file(Ctx& c, const ShiftedPencil<T>& pencil,
                                               std::unique_ptr<SparseFactorization<T>>& fac,
                                               const ClaimEnd& end, double direction) {
  const auto kept = std::find_if(kept_.begin(), kept_.end(),
                                 [&](const Kept& k) { return k.s == end.s && k.nu == end.nu; });
  const std::ptrdiff_t known = kept == kept_.end() ? -1 : kept - kept_.begin();
  if (known >= 0 && !end.crowded) return *kept;
  if (!fac->write_factors_obstacle().empty()) {
    // Inexact or out-of-core factors: a double-precision object on the same pivot order takes their
    // place.
    FactorOptions o = fac->options();
    o.precision = FactorPrecision::Double;
    o.blr = o.blr_estimates = false;
    o.out_of_core = o.ooc_on_memory_error = false;
    std::vector<int> order = fac->pivot_order();
    fac.reset();
#if defined(__GLIBC__)
    // The budget is charged with resident memory: give back what the factors freed.
    malloc_trim(0);
#endif
    o.max_memory_mb = 0.95 * budget_left(c) / 1e6;
    if (!(o.max_memory_mb > 0))
      HS_THROW(OutOfMemoryBudget, "the memory budget leaves nothing for a factorization");
    fac = make_mumps_factorization<T>(o);
    fac->set_pivot_order(std::move(order));
    fac->analyze(pencil, 1.0, -end.s);
    plan_memory(c, *fac);
  }
  c.held = FactorHeld{};
  SolveReport& rep = c.rep;
  auto factorize = [&](double s, bool detection) {
    ++rep.certificate_export.factorizations;
    fac->set_null_pivot_detection(detection);
    const bool good = fac->factorize(1.0, -s) && fac->inertia().neg == end.nu;
    fac->set_null_pivot_detection(true);
    return good;
  };
  double s = end.s;
  bool found = false;
  for (const double step : kEndSteps) {
    if (step == 0.0 && end.crowded) continue;
    s = end.s + direction * step * std::max(rep.scale, std::abs(end.s));
    if ((found = factorize(s, true))) break;
  }
  if (!found) {
    // Eigenvalues close to both sides of the end: the certificate's own count there.
    if (known >= 0) return kept_[static_cast<std::size_t>(known)];
    s = end.s;
    if (!factorize(s, false))
      HS_THROW(FactorizationFailed,
               "no factorization near the window end " << s << " reproduces its count");
    note_ += std::string(note_.empty() ? "" : "; ") +
             "an eigenvalue lies very close to the window end " + fmt(s);
  }
  write_factors(c, *fac, s);
  return kept_.back();
}

template <class T>
void ClaimExport::write_claims(Ctx& c, const ShiftedPencil<T>& pencil,
                               std::unique_ptr<SparseFactorization<T>>& fac,
                               const Solution<T>& sol) {
  CertificateExportReport& r = c.rep.certificate_export;
  if (!failure_.empty()) HS_THROW(Io, failure_);
  if (!obstacle_.empty()) HS_THROW(NotConverged, obstacle_);
  if (!passed_) HS_THROW(NotConverged, "the certificate did not pass");
  if (windows_.empty())
    HS_THROW(InvalidInput, "nothing to claim: the certified window lies in the zero band");
  const index_t returned = static_cast<index_t>(sol.eigenvalues.size());
  const DenseMatrix<T>& more = unreturned_vectors<T>(c);
  if (returned + more.cols() < pairs_)
    HS_THROW(NotConverged, "the certified windows hold " << pairs_ << " pairs, "
                                                         << returned + more.cols() << " are there");
  std::vector<double> lambda = sol.eigenvalues;
  lambda.insert(lambda.end(), c.unreturned_lambda.begin(), c.unreturned_lambda.end());

  // The files of all ends first: kept_ must not grow any more when pointers into it are taken.
  std::vector<std::pair<std::size_t, std::size_t>> files;
  constexpr std::size_t kOpen = static_cast<std::size_t>(-1);
  auto file_of = [&](const ClaimEnd& end, double outward) {
    if (!std::isfinite(end.s)) return kOpen;
    const Kept& k = end_file(c, pencil, fac, end, end.inward ? -outward : outward);
    return static_cast<std::size_t>(&k - kept_.data());
  };
  for (const ClaimWindow& w : windows_) {
    const std::size_t lower = file_of(w.lower, -1.0);
    files.emplace_back(lower, file_of(w.upper, +1.0));
  }

  created_.push_back(dir_ / "eigenvalues.npy");
  write_npy_vector(created_.back(), lambda);
  created_.push_back(dir_ / "eigenvectors.npy");
  write_npy_matrix(created_.back(), sol.eigenvectors, more);
  r.returned = returned;
  r.unreturned = more.cols();

  // One window: the claim is dir_ itself. The zero band can leave two, each a claim of its own.
  const bool one = windows_.size() == 1;
  std::vector<bool> used(kept_.size(), false);
  for (std::size_t i = 0; i < windows_.size(); ++i) {
    const ClaimWindow& w = windows_[i];
    const std::string name = one ? "" : "window" + std::to_string(i + 1);
    const fs::path dir = dir_ / name;
    if (!one) {
      std::error_code ec;
      fs::create_directory(dir, ec);
      if (ec) HS_THROW(Io, "cannot create '" << dir.string() << "': " << ec.message());
      created_.push_back(dir);
    }
    nlohmann::ordered_json j = {{"format", "hsolve-claim"},
                                {"version", 1},
                                {"n", pencil.order()},
                                {"complex", is_complex_v<T>}};
    CertificateExportReport::Window out;
    auto put_end = [&](const char* key, const char* file_name, const ClaimEnd& end,
                       std::size_t file, double& s) {
      const Kept* k = file == kOpen ? nullptr : &kept_[file];
      if (k) {
        rename(k->path, dir / file_name);
        used[file] = true;
        r.bytes += k->file.bytes;
      }
      j[key] = end_json(end, k ? &k->file : nullptr, file_name);
      s = k ? k->s : end.s;
    };
    put_end("lower", "lower.ldl", w.lower, files[i].first, out.lower);
    put_end("upper", "upper.ldl", w.upper, files[i].second, out.upper);
    out.count = w.upper.nu - w.lower.nu;
    const auto inside = std::count_if(lambda.begin(), lambda.end(),
                                      [&](double l) { return l > out.lower && l < out.upper; });
    if (inside != out.count)
      HS_THROW(NotConverged, "the window [" << out.lower << ", " << out.upper << "] holds "
                                            << out.count << " eigenvalues, " << inside
                                            << " of those computed lie in it");
    j["count"] = out.count;
    j["eigenvalues"] = one ? "eigenvalues.npy" : "../eigenvalues.npy";
    j["eigenvectors"] = one ? "eigenvectors.npy" : "../eigenvectors.npy";
    const fs::path marker = dir / kMarker;
    if (!one) created_.push_back(marker);
    std::ofstream text(marker, std::ios::trunc);
    text << j.dump(1) << '\n';
    text.close();
    if (!text) HS_THROW(Io, "writing '" << marker.string() << "' failed");
    r.windows.push_back(out);
  }
  for (std::size_t i = 0; i < kept_.size(); ++i)
    if (!used[i]) remove(kept_[i].path);
  // Nothing can fail between the claims but a rename.
  for (std::size_t i = 0; i < windows_.size(); ++i) {
    const fs::path dir = one ? dir_ : dir_ / ("window" + std::to_string(i + 1));
    rename(dir / kMarker, dir / kClaim);
  }
  if (!one) remove(dir_ / kMarker);
  complete_ = true;
}

template <class T>
void ClaimExport::finish(Ctx& c, const ShiftedPencil<T>& pencil,
                         std::unique_ptr<SparseFactorization<T>>& fac, const Solution<T>& sol) {
  const PhaseScope phase(c.clock, Phase::Certificate);
  const Timer timer;
  CertificateExportReport& r = c.rep.certificate_export;
  std::string why;
  try {
    write_claims(c, pencil, fac, sol);
  } catch (const Error& e) {
    why = e.what();
  } catch (const std::bad_alloc&) {
    why = "allocation failure (std::bad_alloc)";
  }
  r.written = complete_;
  if (!complete_) {
    r.windows.clear();
    r.bytes = 0;
    note_ = "not written: " + why;
  }
  if (c.cfg.secure) note_ = strip_paths(note_);
  r.note = note_;
  if (!note_.empty()) warn(c, "export_certificate: " + note_);
  r.seconds = seconds_ + timer.seconds();
  event(c, "certificate_export",
        {{"written", r.written},
         {"windows", static_cast<std::int64_t>(r.windows.size())},
         {"bytes", r.bytes},
         {"factorizations", static_cast<std::int64_t>(r.factorizations)},
         {"seconds", r.seconds},
         {"note", r.note}});
}

#define HS_INSTANTIATE_CLAIM_EXPORT(T)                                             \
  template void ClaimExport::plan_memory<T>(Ctx&, SparseFactorization<T>&) const;  \
  template void ClaimExport::keep<T>(Ctx&, const SparseFactorization<T>&, double); \
  template void ClaimExport::finish<T>(Ctx&, const ShiftedPencil<T>&,              \
                                       std::unique_ptr<SparseFactorization<T>>&,   \
                                       const Solution<T>&);
HS_FOR_EACH_SCALAR(HS_INSTANTIATE_CLAIM_EXPORT)
#undef HS_INSTANTIATE_CLAIM_EXPORT

}  // namespace hs::driver
