// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// SparseFactorization::write_factors (docs/FORMATS.md section 6): the factors MUMPS holds, written
// to a file, read back by an independent reader and multiplied out against the caller's A - s B.
// Real matrices, complex ones as L D L^H and in the real form, 2x2 and delayed pivots, orders 1 and
// 2, fronts of several panels, with and without the L0-OpenMP layer; the file of a 2x2 matrix byte
// by byte; the refusals (single precision, BLR, out of core, null pivots, released factors) and the
// failures of the file system. The walk of zmumps' arrays is tested on a complex symmetric matrix.
#include <gtest/gtest.h>
#include <omp.h>
#include <sys/resource.h>
#include <unistd.h>
#include <zmumps_c.h>

#include <algorithm>
#include <cmath>
#include <csignal>
#include <cstring>
#include <filesystem>
#include <functional>
#include <memory>
#include <mutex>
#include <random>
#include <string>
#include <vector>

#include "factor/factor_view.hpp"
#include "factor/ldl_file.hpp"
#include "factor/mumps_factorization.hpp"
#include "hsolve/error.hpp"
#include "hsolve/factor.hpp"
#include "hsolve/sparse.hpp"
#include "support/fixtures.hpp"
#include "support/ldl_reader.hpp"
#include "support/needs_factor_view.hpp"

namespace {

namespace fs = std::filesystem;
using hs::cplx;
using hs::CsrMatrix;
using hs::FactorOptions;
using hs::index_t;
using hs::ShiftedPencil;
using hs::test::defect;
using hs::test::LdlFile;
using hs::test::norm;
using hs::test::TempDir;
using hs::test::times;

class Threads {
 public:
  explicit Threads(int n) : before_(omp_get_max_threads()) { omp_set_num_threads(n); }
  ~Threads() { omp_set_num_threads(before_); }

 private:
  int before_;
};

double conjugate(double x) {
  return x;
}
cplx conjugate(cplx x) {
  return std::conj(x);
}

/// [[0, G], [G^H, 0]], G random m x m of full rank with a few entries per row: every pivot is part
/// of a 2x2 one or delayed. Its eigenvalues are plus and minus G's singular values.
template <class T>
CsrMatrix<T> off_diagonal_blocks(index_t m, std::uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(-1, 1);
  std::uniform_int_distribution<index_t> col(0, m - 1);
  std::vector<index_t> r, c;
  std::vector<T> v;
  const auto put = [&](index_t i, index_t j) {
    T x;
    if constexpr (hs::is_complex_v<T>)
      x = T(u(rng), u(rng));
    else
      x = u(rng);
    r.insert(r.end(), {i, m + j}), c.insert(c.end(), {m + j, i}),
        v.insert(v.end(), {x, conjugate(x)});
  };
  for (index_t i = 0; i < m; ++i) {
    put(i, i);
    for (int t = 0; t < 4; ++t) put(i, col(rng));
  }
  return hs::csr_from_coo<T>(2 * m, 2 * m, r, c, v);
}

/// 7-point Laplacian of an m^3 grid with a random diagonal perturbation; complex: phases on the
/// couplings (still Hermitian).
template <class T>
CsrMatrix<T> laplacian_3d(index_t m) {
  std::mt19937_64 rng(3);
  std::uniform_real_distribution<double> u(0, 1);
  std::vector<index_t> r, c;
  std::vector<T> v;
  const auto id = [m](index_t x, index_t y, index_t z) { return x + m * (y + m * z); };
  const auto couple = [&](index_t i, index_t j) {
    T x(-1);
    if constexpr (hs::is_complex_v<T>) x = std::polar(1.0, 3.0 + u(rng));
    r.insert(r.end(), {i, j}), c.insert(c.end(), {j, i}), v.insert(v.end(), {x, conjugate(x)});
  };
  for (index_t z = 0; z < m; ++z)
    for (index_t y = 0; y < m; ++y)
      for (index_t x = 0; x < m; ++x) {
        const index_t i = id(x, y, z);
        r.push_back(i), c.push_back(i), v.push_back(T(6 + 0.1 * u(rng)));
        if (x + 1 < m) couple(i, id(x + 1, y, z));
        if (y + 1 < m) couple(i, id(x, y + 1, z));
        if (z + 1 < m) couple(i, id(x, y, z + 1));
      }
  return hs::csr_from_coo<T>(m * m * m, m * m * m, r, c, v);
}

/// What make_mumps_factorization<T> makes for exact factors: K itself, real or complex.
template <class T>
using DoubleFactorization = hs::mumps::MumpsFactorization<T, T>;

template <class T>
struct Export {
  std::unique_ptr<hs::SparseFactorization<T>> factor;
  std::unique_ptr<LdlFile> file;
};

/// Factorizes A - s B, writes, reads and multiplies out.
template <class T>
Export<T> check(const CsrMatrix<T>& a, const CsrMatrix<T>* b, double s, const std::string& path,
                FactorOptions options = {}) {
  const ShiftedPencil<T> pencil(a, b);
  Export<T> out;
  out.factor = hs::make_mumps_factorization<T>(options);
  EXPECT_EQ(out.factor->write_factors_obstacle(), "");
  out.factor->analyze(pencil, 1.0, -s);
  EXPECT_TRUE(out.factor->factorize(1.0, -s));
  const hs::FactorFile written = out.factor->write_factors(path);
  out.file = std::make_unique<LdlFile>(path);
  const LdlFile& f = *out.file;
  // A complex K is factorized as it is (kind 2, the file holds conj(L)) or in its real form of
  // order 2n (kind 0).
  const bool embedded = options.complex_form == hs::ComplexForm::RealEmbedding;
  const int copies = hs::is_complex_v<T> && embedded ? 2 : 1;
  EXPECT_EQ(f.n, copies * a.nrows);
  EXPECT_EQ(f.kind, hs::is_complex_v<T> && !embedded ? 2 : 0);
  EXPECT_EQ(f.variables, copies - 1);
  EXPECT_EQ(f.flags, f.kind == 2 ? 1 : 0);
  EXPECT_EQ(f.shift, s);
  EXPECT_EQ(written.shift, s);
  EXPECT_EQ(written.bytes, static_cast<std::int64_t>(fs::file_size(path)));
  EXPECT_EQ(written.negative_pivots, f.negatives);
  EXPECT_EQ(f.negatives, copies * out.factor->inertia().neg);
  EXPECT_EQ(f.negatives_of_d(), f.negatives);
  EXPECT_LT(defect(f, pencil.assemble_full(1.0, -s)), 1e-12);
  return out;
}

template <class T>
class FactorExport : public hs::test::NeedsFactorView {};
using Scalars = testing::Types<double, cplx>;
TYPED_TEST_SUITE(FactorExport, Scalars);
using FactorExportComplex = hs::test::NeedsFactorView;
using FactorExportFormat = hs::test::NeedsFactorView;
using FactorExportRefusals = hs::test::NeedsFactorView;
using FactorExportFiles = hs::test::NeedsFactorView;

TYPED_TEST(FactorExport, StandardAndGeneralized) {
  const TempDir dir;
  const CsrMatrix<TypeParam> a = hs::test::random_hermitian<TypeParam>(700, 0.01, 1);
  const CsrMatrix<TypeParam> b = hs::test::random_hpd<TypeParam>(700, 0.01, 2);
  check<TypeParam>(a, nullptr, 0.3, dir.file("a"));
  check<TypeParam>(a, &b, -0.7, dir.file("b"));
}

TYPED_TEST(FactorExport, ScalingOnAndOff) {
  const TempDir dir;
  CsrMatrix<TypeParam> a = hs::test::random_hermitian<TypeParam>(400, 0.02, 5);
  for (index_t i = 0; i < a.nrows; ++i)  // rows of very different size
    for (index_t p = a.rowptr[i]; p < a.rowptr[i + 1]; ++p)
      a.values[p] *= std::ldexp(1.0, static_cast<int>(i % 13 + a.colind[p] % 13));
  bool scaled = false;
  for (const int scaling : {0, 7, 8, 77}) {
    FactorOptions options;
    options.scaling = scaling;
    const auto e = check<TypeParam>(a, nullptr, 0.25, dir.file(std::to_string(scaling)), options);
    const bool ones =
        std::all_of(e.file->scale.begin(), e.file->scale.end(), [](double s) { return s == 1.0; });
    EXPECT_TRUE(ones || scaling != 0);
    scaled = scaled || !ones;
  }
  EXPECT_TRUE(scaled);
}

TYPED_TEST(FactorExport, TwoByTwoAndDelayedPivots) {
  const TempDir dir;
  const CsrMatrix<TypeParam> a = off_diagonal_blocks<TypeParam>(900, 11);
  for (const int threads : {1, 4}) {
    const Threads scope(threads);
    const auto e = check<TypeParam>(a, nullptr, 0.0, dir.file(std::to_string(threads)));
    EXPECT_EQ(e.file->negatives, e.file->n / 2);
    EXPECT_GT(e.file->delayed_or_2x2(), 100);
    EXPECT_GT(e.factor->stats().delayed_pivots, 10);
  }
}

// The real form of a complex matrix, which hsolve uses where the linked MUMPS has no L D L^H.
TEST_F(FactorExportComplex, RealEmbedding) {
  const TempDir dir;
  FactorOptions options;
  options.complex_form = hs::ComplexForm::RealEmbedding;
  const CsrMatrix<cplx> a = hs::test::random_hermitian<cplx>(700, 0.01, 1);
  const CsrMatrix<cplx> b = hs::test::random_hpd<cplx>(700, 0.01, 2);
  check<cplx>(a, &b, -0.7, dir.file("a"), options);
  const auto e =
      check<cplx>(off_diagonal_blocks<cplx>(300, 11), nullptr, 0.0, dir.file("b"), options);
  EXPECT_GT(e.file->delayed_or_2x2(), 100);
  options.deterministic = true;
  const Threads scope(4);
  check<cplx>(laplacian_3d<cplx>(10), nullptr, 1.0, dir.file("c"), options);
}

// The checks above see both conjugations of a complex file: with the flag of L, or with the
// off-diagonal entries of the 2x2 pivots, the other way round the factors are not those of K.
TEST_F(FactorExportComplex, ConjugationsAreNotInterchangeable) {
  const TempDir dir;
  const CsrMatrix<cplx> a = off_diagonal_blocks<cplx>(300, 5);
  const auto e = check<cplx>(a, nullptr, 0.0, dir.file("a"));
  LdlFile flag = *e.file, entry = *e.file;
  flag.flags = 0;
  EXPECT_GT(defect(flag, a), 1e-3);
  for (cplx& v : entry.e) v = std::conj(v);
  EXPECT_GT(defect(entry, a), 1e-3);
}

// Large fronts (several column panels) and, with 16 threads, MUMPS' L0 layer: the small fronts are
// then in the arrays of its threads.
TYPED_TEST(FactorExport, ManyThreadsWithAndWithoutTheL0Layer) {
  const TempDir dir;
  const CsrMatrix<TypeParam> a = laplacian_3d<TypeParam>(hs::is_complex_v<TypeParam> ? 14 : 18);
  const Threads scope(16);
  for (const bool deterministic : {false, true}) {
    FactorOptions options;
    options.deterministic = deterministic;
    const auto e =
        check<TypeParam>(a, nullptr, 1.0, dir.file(deterministic ? "without" : "with"), options);
    const auto& mumps = dynamic_cast<const DoubleFactorization<TypeParam>&>(*e.factor);
    if (deterministic)
      EXPECT_EQ(mumps.instance().keep(400), 0);
    else
      EXPECT_GT(mumps.instance().keep(400), 0);
    EXPECT_GT(mumps.instance().keep(459), 1);
    const auto& first = e.file->first;
    int widest = 0;
    for (std::size_t b = 1; b < first.size(); ++b)
      widest = std::max(widest, first[b] - first[b - 1]);
    EXPECT_GT(widest, 2 * mumps.instance().keep(460)) << "no front has several panels";
  }
}

TYPED_TEST(FactorExport, OrdersOneAndTwo) {
  const TempDir dir;
  const CsrMatrix<TypeParam> one = hs::csr_from_coo<TypeParam>(1, 1, {0}, {0}, {TypeParam(-3)});
  const auto e = check<TypeParam>(one, nullptr, 1.0, dir.file("1"));
  EXPECT_EQ(e.factor->inertia().neg, 1);
  const CsrMatrix<TypeParam> swap =
      hs::csr_from_coo<TypeParam>(2, 2, {0, 1}, {1, 0}, {TypeParam(2), TypeParam(2)});
  const auto f = check<TypeParam>(swap, nullptr, 0.0, dir.file("2"));
  EXPECT_EQ(f.factor->inertia().neg, 1);
  EXPECT_GE(f.file->delayed_or_2x2(), 1);
}

// The factors stay usable, and a second factorization of the same object is written as well.
TYPED_TEST(FactorExport, FactorsStayUsable) {
  const TempDir dir;
  const CsrMatrix<TypeParam> a = hs::test::laplacian_2d<TypeParam>(25, 25);
  const ShiftedPencil<TypeParam> pencil(a, nullptr);
  const auto fac = hs::make_mumps_factorization<TypeParam>();
  fac->analyze(pencil, 1.0, 0.0);
  for (const double s : {0.1, 3.3}) {
    ASSERT_TRUE(fac->factorize(1.0, -s));
    const std::string path = dir.file(std::to_string(s));
    fac->write_factors(path);
    EXPECT_LT(defect(LdlFile(path), pencil.assemble_full(1.0, -s)), 1e-12);
    std::vector<TypeParam> x(625, TypeParam(1));
    fac->solve(x.data(), 1, 625);
    const std::vector<cplx> back =
        times(pencil.assemble_full(1.0, -s), std::vector<cplx>(x.begin(), x.end()));
    for (const cplx& v : back) EXPECT_NEAR(std::abs(v - 1.0), 0.0, 1e-10);
  }
}

// diag(2, -4) - 0 I without scaling: every byte of the file.
TEST_F(FactorExportFormat, EveryByteOfATinyFile) {
  const TempDir dir;
  const CsrMatrix<double> a =
      hs::csr_from_coo<double>(2, 2, {0, 0, 1, 1}, {0, 1, 0, 1}, {2.0, 1.0, 1.0, -4.0});
  FactorOptions options;
  options.scaling = 0;
  const auto e =
      check<double>(a, nullptr, -1.0, dir.file("f"), options);  // A + I = [[3, 1], [1, -3]]
  ASSERT_EQ(e.file->blocks, 1);  // one front, in either order of the two pivots
  const bool swapped = e.file->perm[0] == 1;
  std::string want(128 + 64 * 10, '\0');
  const auto put = [&](std::size_t at, auto... values) {
    const auto one = [&](auto v) {
      std::memcpy(&want[at], &v, sizeof v);
      at += sizeof v;
    };
    (one(values), ...);
  };
  using i32 = std::int32_t;
  using i64 = std::int64_t;
  want.replace(0, 8, "HSLDLT01");
  put(8, i64{2}, i64{1}, i64{0}, i64{4}, i64{0}, i64{0}, i64{0}, -1.0, i64{1}, i64(want.size()));
  std::size_t at = 128;
  const auto next = [&] { return (at += 64) - 64; };
  put(next(), i32{swapped}, i32{!swapped});  // perm
  put(next(), 1.0, 1.0);                     // scale
  const double pivot = swapped ? -3.0 : 3.0, l = 1.0 / pivot;
  put(next(), pivot, -pivot - l);  // d
  next();                          // e
  next();                          // two
  put(next(), i32{0}, i32{2});     // first
  put(next(), i64{0}, i64{0});     // rowptr
  put(next(), i64{0}, i64{4});     // valptr
  put(next(), 1.0, 0.0, l, 1.0);   // rows is empty: L
  want.resize(at);
  put(80, i64(want.size()));
  ASSERT_EQ(e.file->bytes.size(), want.size());
  for (std::size_t i = 0; i < want.size(); ++i)
    ASSERT_EQ(e.file->bytes[i], want[i]) << "byte " << i;
}

// A file whose D contradicts the count of the factorization proves the wrong thing: refused.
TEST(FactorExportPivots, TheSignsOfDGiveTheCountOfMumps) {
  const TempDir dir;
  const int rows[] = {1, 2}, kind[] = {1, 1};
  const double values[] = {2.0, 0.0, 0.5, -4.0};  // D = diag(2, -4), L(2, 1) = 0.5
  hs::mumps::FactorView<double> f;
  f.order = 2;
  f.fronts = {{2, 2, rows, kind, values}};
  f.negative_pivots = 1;
  EXPECT_GT(hs::mumps::write_ldl_file(f, {}, dir.file("right")), 0u);
  for (const int wrong : {0, 2}) {
    f.negative_pivots = wrong;
    const std::string path = dir.file("wrong" + std::to_string(wrong));
    try {
      hs::mumps::write_ldl_file(f, {}, path);
      ADD_FAILURE() << "no error for " << wrong;
    } catch (const hs::Error& e) {
      EXPECT_EQ(e.code(), hs::Error::Code::Internal);
      EXPECT_NE(std::string(e.what()).find("negative eigenvalues"), std::string::npos) << e.what();
    }
    EXPECT_FALSE(fs::exists(path));
  }
}

TEST(FactorExportPivots, SignsOfTwoByTwoPivots) {
  using hs::mumps::negatives_2x2;
  EXPECT_EQ(negatives_2x2(0, 0, 1, 0), 1);
  EXPECT_EQ(negatives_2x2(1, 1, 0.5, 0.5), 0);
  EXPECT_EQ(negatives_2x2(-1, -1, 0.5, -0.5), 2);
  EXPECT_EQ(negatives_2x2(1, 1, 1, 0), -1);
  EXPECT_EQ(negatives_2x2(25, 1, 3, 4), -1);
  // Determinants far below the rounding error of each product.
  const double up = 1 + 0x1p-52, down = 1 - 0x1p-52;
  EXPECT_EQ(negatives_2x2(up, down, 1, 0), 1);     // -2^-104
  EXPECT_EQ(negatives_2x2(1, up * up, up, 0), 1);  // up * up rounds down
  EXPECT_EQ(negatives_2x2(-1, -1 - 0x1p-52, 1, 0x1p-27), 2);
  EXPECT_EQ(negatives_2x2(-1, -1 - 0x1p-52, 1, 0x1p-25), 1);
  EXPECT_EQ(negatives_2x2(std::nan(""), 1, 1, 0), -1);
}

hs::Error::Code code_of(const std::function<void()>& f, std::string* message = nullptr) {
  try {
    f();
  } catch (const hs::Error& e) {
    if (message != nullptr) *message = e.what();
    return e.code();
  }
  ADD_FAILURE() << "no error";
  return hs::Error::Code::Internal;
}

TEST_F(FactorExportRefusals, OptionsAndStates) {
  using Code = hs::Error::Code;
  const TempDir dir;
  const CsrMatrix<double> a = hs::test::laplacian_1d<double>(100);
  const ShiftedPencil<double> pencil(a, nullptr);
  const auto obstacle = [&](const FactorOptions& o, const std::string& reason) {
    const auto fac = hs::make_mumps_factorization<double>(o);
    fac->analyze(pencil, 1.0, -1.0);
    EXPECT_TRUE(fac->factorize(1.0, -1.0));
    EXPECT_NE(fac->write_factors_obstacle().find(reason), std::string::npos)
        << fac->write_factors_obstacle();
    EXPECT_EQ(code_of([&] { fac->write_factors(dir.file("x")); }), Code::Unsupported);
  };
  FactorOptions o;
  o.precision = hs::FactorPrecision::Single;
  obstacle(o, "single precision");
  o = {};
  o.blr = true;
  obstacle(o, "low rank");
  o = {};
  o.out_of_core = true;
  o.ooc_dir = dir.path();
  obstacle(o, "out of core");

  const auto fac = hs::make_mumps_factorization<double>();
  EXPECT_EQ(code_of([&] { fac->write_factors(dir.file("x")); }), Code::Internal);
  fac->analyze(pencil, 1.0, 0.0);
  EXPECT_TRUE(fac->factorize(1.0, 0.0));
  fac->release_factors();
  EXPECT_EQ(code_of([&] { fac->write_factors(dir.file("x")); }), Code::Internal);
  const auto spectrum = hs::test::laplacian_1d_eigenvalues(100);
  EXPECT_FALSE(fac->factorize(1.0, -spectrum[40]));  // a null pivot
  EXPECT_EQ(code_of([&] { fac->write_factors(dir.file("x")); }), Code::Internal);
  static_cast<void>(fac->count(1.0, -1.0));  // factors discarded while they are computed
  EXPECT_EQ(code_of([&] { fac->write_factors(dir.file("x")); }), Code::Internal);
  EXPECT_FALSE(fs::exists(dir.file("x")));
  EXPECT_NE(hs::mumps::factor_view_obstacle<double>("5.7.3").find("5.7.3"), std::string::npos);
}

// Settings of MUMPS that hsolve does not use change the layout: the reader names them and stops.
TEST_F(FactorExportRefusals, UnknownLayouts) {
  const TempDir dir;
  const CsrMatrix<double> a = hs::test::laplacian_2d<double>(30, 30);
  const ShiftedPencil<double> pencil(a, nullptr);
  hs::mumps::MumpsFactorization<double, double> fac{FactorOptions{}};
  hs::mumps::MumpsControlOverrides low_rank;  // behind the options' back
  low_rank.icntl = {{35, 2}};
  fac.set_control_overrides(low_rank);
  fac.analyze(pencil, 1.0, -1.0);
  ASSERT_TRUE(fac.factorize(1.0, -1.0));
  ASSERT_EQ(fac.write_factors_obstacle(), "");
  std::string message;
  EXPECT_EQ(code_of([&] { fac.write_factors(dir.file("x")); }, &message),
            hs::Error::Code::Unsupported);
  EXPECT_NE(message.find("KEEP(486)"), std::string::npos) << message;
}

// Both ways of writing: the temporary directory (pwrite) and a tmpfs (a mapping).
TEST_F(FactorExportFiles, FailuresLeaveNothingBehind) {
  const CsrMatrix<double> a = laplacian_3d<double>(12);
  const ShiftedPencil<double> pencil(a, nullptr);
  const auto fac = hs::make_mumps_factorization<double>();
  fac->analyze(pencil, 1.0, 0.0);
  ASSERT_TRUE(fac->factorize(1.0, 0.0));
  for (const char* root : {static_cast<const char*>(nullptr), "/dev/shm"}) {
    if (root != nullptr && ::access(root, W_OK) != 0) continue;
    const TempDir dir(root);
    const std::string path = dir.file("f");
    const hs::FactorFile written = fac->write_factors(path);
    EXPECT_LT(defect(LdlFile(path), a), 1e-12);
    std::string message;  // an existing file is not touched
    EXPECT_EQ(code_of([&] { fac->write_factors(path); }, &message), hs::Error::Code::Io);
    EXPECT_NE(message.find("exists"), std::string::npos) << message;
    EXPECT_EQ(static_cast<std::int64_t>(fs::file_size(path)), written.bytes);
    EXPECT_EQ(code_of([&] { fac->write_factors(dir.file("no/such/directory")); }),
              hs::Error::Code::Io);
    // A file size limit stands in for a full disk: the same error path (EFBIG for ENOSPC).
    const auto before = ::signal(SIGXFSZ, SIG_IGN);
    rlimit old{};
    ASSERT_EQ(::getrlimit(RLIMIT_FSIZE, &old), 0);
    rlimit small = old;
    small.rlim_cur = static_cast<rlim_t>(written.bytes) / 2;
    ASSERT_EQ(::setrlimit(RLIMIT_FSIZE, &small), 0);
    EXPECT_EQ(code_of([&] { fac->write_factors(dir.file("g")); }), hs::Error::Code::Io);
    ASSERT_EQ(::setrlimit(RLIMIT_FSIZE, &old), 0);
    ::signal(SIGXFSZ, before);
    EXPECT_FALSE(fs::exists(dir.file("g")));
  }
}

// The same reader on zmumps, whose SYM = 2 factors a complex symmetric matrix as L D L^T: the tree,
// the panels and the pivots are those of a Hermitian LDL^H in the same arithmetic.
TEST_F(FactorExportComplex, WalkOfZmumps) {
  const TempDir dir;
  std::mt19937_64 rng(9);
  std::uniform_real_distribution<double> u(-1, 1);
  const CsrMatrix<double> pattern = off_diagonal_blocks<double>(300, 4);
  std::vector<int> irn, jcn;
  std::vector<cplx> val;
  const int n = static_cast<int>(pattern.nrows);
  for (int i = 0; i < n; ++i)
    for (index_t p = pattern.rowptr[i]; p < pattern.rowptr[i + 1]; ++p)
      if (pattern.colind[p] >= i)
        irn.push_back(i + 1), jcn.push_back(pattern.colind[p] + 1),
            val.emplace_back(u(rng), u(rng));
  auto z = std::make_unique<ZMUMPS_STRUC_C>();
  z->sym = 2, z->par = 1, z->comm_fortran = hs::mumps::kUseCommWorld;
  const auto run = [&](int job) {
    std::lock_guard<hs::mumps::CallMutex> lock(hs::mumps::call_mutex());
    z->job = job;
    zmumps_c(z.get());
    EXPECT_GE(z->infog[0], 0) << "job " << job;
  };
  run(-1);
  for (const int i : {0, 1, 2}) z->icntl[i] = -1;
  z->icntl[3] = 0;
  z->icntl[12] = 1;  // no ScaLAPACK root
  z->n = n, z->nnz = static_cast<std::int64_t>(val.size());
  z->irn = irn.data(), z->jcn = jcn.data(), z->a = reinterpret_cast<ZMUMPS_COMPLEX*>(val.data());
  run(1);
  run(2);
  const auto f = hs::mumps::view_factors<cplx>(z->instance_number, z->version_number);
  ASSERT_EQ(f.order, n);
  // y = L D L^T x by variable, x and y scaled.
  std::vector<cplx> x(n), y(n), g(n), out(n), image(n);
  for (cplx& v : x) v = cplx(u(rng), u(rng));
  for (int i = 0; i < n; ++i) g[i] = f.scaling != nullptr ? x[i] / f.scaling[i] : x[i];
  const auto each = [&](const auto& front, auto&& entry, auto&& pivot) {
    const cplx* below = f.panels(front, [&](int c0, int width, const cplx* v) {
      for (int i = c0; i < front.npiv; ++i, v += width)
        for (int j = c0; j < c0 + width; ++j) {
          const bool block =
              i < c0 + width && j + 1 == i && front.kind[j] < 0;  // below the diagonal of a 2x2
          if (j < i && !block) entry(front.rows[i] - 1, front.rows[j] - 1, v[j - c0]);
          if (j == i) entry(front.rows[i] - 1, front.rows[i] - 1, cplx(1));
          if (j == i || (j == i + 1 && front.kind[i] < 0))
            pivot(front.rows[i] - 1, front.rows[j] - 1, v[j - c0]);
        }
    });
    for (int i = front.npiv; i < front.nrow; ++i)
      for (int j = 0; j < front.npiv; ++j) entry(front.rows[i] - 1, front.rows[j] - 1, *below++);
  };
  const auto skip = [](int, int, cplx) {};
  for (const auto& front : f.fronts)
    each(front, [&](int i, int j, cplx v) { y[j] += v * g[i]; }, skip);
  std::vector<cplx> t(n);
  int two = 0;
  for (const auto& front : f.fronts)
    each(front, skip, [&](int i, int j, cplx v) {
      t[i] += v * y[j];
      if (i != j) t[j] += v * y[i], ++two;
    });
  for (const auto& front : f.fronts)
    each(front, [&](int i, int j, cplx v) { out[i] += v * t[j]; }, skip);
  for (std::size_t p = 0; p < val.size(); ++p) {
    const int i = irn[p] - 1, j = jcn[p] - 1;
    image[i] += val[p] * x[j];
    if (i != j) image[j] += val[p] * x[i];
  }
  if (f.scaling != nullptr)
    for (int i = 0; i < n; ++i) out[i] /= f.scaling[i];
  const double size = norm(image);
  for (int i = 0; i < n; ++i) image[i] -= out[i];
  EXPECT_LT(norm(image) / size, 1e-11);
  EXPECT_GT(two, 50);
  run(-2);
}

}  // namespace
