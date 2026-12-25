// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Writing one factorization as an .ldl file (ldl_file.hpp).
#include "factor/ldl_file.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstring>
#include <vector>

#include "hsolve/error.hpp"
#include "hsolve/types.hpp"
#include "hsolve/util.hpp"
#include "util/parallel_file.hpp"

namespace hs::mumps {

namespace {

constexpr std::uint64_t kAlign = 64;
constexpr int kHeaderWords = 16;
constexpr std::size_t kPiece = std::size_t{1} << 20;  // bytes per write (ParallelFile::write)

/// Where the segments of the file start.
struct Layout {
  std::uint64_t perm, scale, d, e, two, first, rowptr, valptr, rows, l, total;

  Layout(std::uint64_t n, std::uint64_t blocks, std::uint64_t nr, std::uint64_t nv,
         std::uint64_t scalar) {
    std::uint64_t at = kHeaderWords * 8;
    const auto segment = [&](std::uint64_t bytes) {
      const std::uint64_t begin = at;
      at = (at + bytes + kAlign - 1) / kAlign * kAlign;
      return begin;
    };
    perm = segment(4 * n);
    scale = segment(8 * n);
    d = segment(8 * n);
    e = segment(16 * n);
    two = segment(n);
    first = segment(4 * (blocks + 1));
    rowptr = segment(8 * (blocks + 1));
    valptr = segment(8 * (blocks + 1));
    rows = segment(4 * nr);
    l = segment(scalar * nv);
    total = at;
  }
};

struct Counts {
  std::uint64_t rows = 0, values = 0;
};

template <class S>
Counts count_entries(const FactorView<S>& f) {
  Counts c;
  for (const auto& x : f.fronts) {
    c.rows += static_cast<std::uint64_t>(x.nrow - x.npiv);
    c.values += static_cast<std::uint64_t>(x.nrow) * static_cast<std::uint64_t>(x.npiv);
  }
  return c;
}

/// One array as a segment, padded with zeros to a multiple of kAlign; in pieces, in parallel.
template <class V>
void write_segment(util::ParallelFile& file, std::uint64_t offset, const std::vector<V>& v) {
  const std::size_t bytes = v.size() * sizeof(V), padded = (bytes + kAlign - 1) / kAlign * kAlign;
  const auto* data = reinterpret_cast<const char*>(v.data());
  const std::int64_t pieces = static_cast<std::int64_t>((padded + kPiece - 1) / kPiece);
#pragma omp parallel for schedule(dynamic, 1) if (pieces > 1)
  for (std::int64_t p = 0; p < pieces; ++p) {
    const std::size_t begin = static_cast<std::size_t>(p) * kPiece,
                      end = std::min(padded, begin + kPiece);
    file.write(offset + begin, end - begin, [&](char* out) {
      const std::size_t filled = std::min(end, std::max(begin, bytes));
      std::memcpy(out, data + begin, filled - begin);
      std::memset(out + (filled - begin), 0, end - filled);
    });
  }
}

/// Rows [begin, end) of block b.
struct RowRange {
  int block, begin, end;
};

/// The rows of all blocks cut into pieces of about kPiece bytes, each contiguous in the file: small
/// blocks share a piece, large ones are split. starts[p] .. starts[p + 1] are the ranges of piece
/// p.
template <class S>
void cut_pieces(const FactorView<S>& f, std::vector<RowRange>& ranges,
                std::vector<std::size_t>& starts) {
  std::size_t in_piece = 0;
  starts = {0};
  for (int b = 0; b < static_cast<int>(f.fronts.size()); ++b) {
    const std::size_t row = static_cast<std::size_t>(f.fronts[b].npiv) * sizeof(S);
    for (int r = 0; r < f.fronts[b].nrow;) {
      const std::size_t room = in_piece < kPiece ? (kPiece - in_piece + row - 1) / row : 1;
      const int end = static_cast<int>(
          std::min<std::size_t>(f.fronts[b].nrow, r + std::max<std::size_t>(room, 1)));
      ranges.push_back({b, r, end});
      in_piece += static_cast<std::size_t>(end - r) * row;
      r = end;
      if (in_piece >= kPiece) {
        starts.push_back(ranges.size());
        in_piece = 0;
      }
    }
  }
  if (starts.back() != ranges.size()) starts.push_back(ranges.size());
}

}  // namespace

int negatives_2x2(double a, double b, double e_re, double e_im) {
  // a b - e_re^2 - e_im^2 as the exact sum of the products' rounded values and rounding errors,
  // accumulated without error (Shewchuk's grow-expansion): the largest nonzero term has the sign.
  const double products[3] = {a * b, -(e_re * e_re), -(e_im * e_im)};
  const double terms[6] = {std::fma(a, b, -products[0]),       products[0],
                           -std::fma(e_re, e_re, products[1]), products[1],
                           -std::fma(e_im, e_im, products[2]), products[2]};
  double expansion[6];
  int size = 0;
  for (double q : terms) {
    int kept = 0;
    for (int i = 0; i < size; ++i) {
      const double sum = q + expansion[i], shadow = sum - q;
      const double error = (q - (sum - shadow)) + (expansion[i] - shadow);
      if (error != 0.0) expansion[kept++] = error;
      q = sum;
    }
    if (q != 0.0) expansion[kept++] = q;
    size = kept;
  }
  if (size == 0 || !std::isfinite(expansion[size - 1])) return -1;
  if (expansion[size - 1] < 0.0) return 1;
  return a < 0.0 ? 2 : 0;
}

template <class S>
std::uint64_t ldl_file_bytes(const FactorView<S>& f) {
  const Counts c = count_entries(f);
  return Layout(static_cast<std::uint64_t>(f.order), f.fronts.size(), c.rows, c.values, sizeof(S))
      .total;
}

template <class S>
std::uint64_t ldl_work_bytes(const FactorView<S>& f) {
  const std::uint64_t n = static_cast<std::uint64_t>(f.order), blocks = f.fronts.size();
  // perm, its inverse, scale, d, e, two; first, rowptr, valptr; per row below a block its pivot
  // number and its place in the front; a few pieces per thread.
  return (4 + 4 + 8 + 8 + 16 + 1) * n + 20 * (blocks + 1) + 8 * count_entries(f).rows +
         4 * kPiece * static_cast<std::uint64_t>(max_threads());
}

template <class S>
std::uint64_t write_ldl_file(const FactorView<S>& f, const LdlMeaning& meaning,
                             const std::string& path) {
  const int n = f.order, blocks = static_cast<int>(f.fronts.size());
  const auto bad = [](const std::string& what) {
    HS_THROW(Internal, "exported factorization: " << what);
  };

  // The blocks and the order of the pivots.
  std::vector<std::int32_t> first(static_cast<std::size_t>(blocks) + 1, 0);
  std::vector<std::int64_t> rowptr(first.size(), 0), valptr(first.size(), 0);
  for (int b = 0; b < blocks; ++b) {
    const FrontView<S>& x = f.fronts[b];
    first[b + 1] = first[b] + x.npiv;
    rowptr[b + 1] = rowptr[b] + (x.nrow - x.npiv);
    valptr[b + 1] = valptr[b] + static_cast<std::int64_t>(x.nrow) * x.npiv;
  }
  if (first[blocks] != n) bad("the blocks do not hold every pivot");
  std::vector<std::int32_t> perm(static_cast<std::size_t>(n)),
      position(static_cast<std::size_t>(n), -1);
  for (int b = 0; b < blocks; ++b)
    for (int k = 0; k < f.fronts[b].npiv; ++k) {
      const int variable = f.fronts[b].rows[k] - 1;
      if (variable < 0 || variable >= n || position[variable] >= 0)
        bad("the pivots are not a permutation");
      perm[first[b] + k] = variable;
      position[variable] = first[b] + k;
    }

  // D and the rows below each block, sorted by pivot number (place: where the front has them).
  std::vector<double> scale(static_cast<std::size_t>(n), 1.0), d(static_cast<std::size_t>(n)),
      e(2 * static_cast<std::size_t>(n), 0.0);
  std::vector<std::uint8_t> two(static_cast<std::size_t>(n), 0);
  std::vector<std::int32_t> rows(static_cast<std::size_t>(rowptr[blocks])), place(rows.size());
  bool scaling_ok = true, rows_ok = true, d_ok = true;
  std::int64_t negatives = 0;
#pragma omp parallel reduction(&& : scaling_ok, rows_ok, d_ok) reduction(+ : negatives)
  {
    if (f.scaling != nullptr) {
#pragma omp for schedule(static)
      for (int i = 0; i < n; ++i) {
        scale[i] = f.scaling[i];
        scaling_ok = scaling_ok && std::isfinite(scale[i]) && scale[i] > 0.0;
      }
    }
    std::vector<std::uint64_t> keys;
#pragma omp for schedule(dynamic, 16)
    for (int b = 0; b < blocks; ++b) {
      const FrontView<S>& x = f.fronts[b];
      const int below = x.nrow - x.npiv, p0 = first[b];
      f.panels(x, [&](int c0, int width, const S* a) {
        for (int i = c0; i < c0 + width; ++i, a += width) {
          d[p0 + i] = std::real(a[i - c0]);
          d_ok = d_ok && std::imag(a[i - c0]) == 0.0;
          if (x.kind[i] >= 0) continue;
          const S off = a[i - c0 + 1];  // D[k + 1, k]
          two[p0 + i] = 1;
          e[2 * static_cast<std::size_t>(p0 + i)] = std::real(off);
          e[2 * static_cast<std::size_t>(p0 + i) + 1] = std::imag(off);
        }
      });
      for (int i = p0; i < p0 + x.npiv; ++i) {
        if (two[i]) {
          const int minus = negatives_2x2(d[i], d[i + 1], e[2 * static_cast<std::size_t>(i)],
                                          e[2 * static_cast<std::size_t>(i) + 1]);
          d_ok = d_ok && minus >= 0;
          negatives += std::max(minus, 0);
          ++i;
        } else {
          d_ok = d_ok && std::isfinite(d[i]) && d[i] != 0.0;
          negatives += d[i] < 0.0;
        }
      }
      keys.resize(static_cast<std::size_t>(below));
      for (int i = 0; i < below; ++i) {
        const int variable = x.rows[x.npiv + i] - 1;
        const int pivot = variable >= 0 && variable < n ? position[variable] : -1;
        rows_ok = rows_ok && pivot >= first[b + 1];
        keys[i] = static_cast<std::uint64_t>(static_cast<std::uint32_t>(std::max(pivot, 0))) << 32 |
                  static_cast<std::uint32_t>(i);
      }
      std::sort(keys.begin(), keys.end());
      for (int i = 0; i < below; ++i) {
        rows[rowptr[b] + i] = static_cast<std::int32_t>(keys[i] >> 32);
        place[rowptr[b] + i] = static_cast<std::int32_t>(keys[i] & 0xffffffffu);
        rows_ok = rows_ok && (i == 0 || keys[i] >> 32 != keys[i - 1] >> 32);
      }
    }
  }
  if (!scaling_ok) bad("a scaling factor is not finite and positive");
  if (!rows_ok) bad("a row below a block is not eliminated after it, once");
  if (!d_ok) bad("a singular or non-finite pivot");
  if (negatives != f.negative_pivots)
    bad("D has " + std::to_string(negatives) + " negative eigenvalues, MUMPS counted " +
        std::to_string(f.negative_pivots));

  const Layout at(static_cast<std::uint64_t>(n), static_cast<std::uint64_t>(blocks), rows.size(),
                  static_cast<std::uint64_t>(valptr[blocks]), sizeof(S));
  util::ParallelFile file(path, at.total);
  std::vector<std::uint64_t> header(kHeaderWords, 0);
  std::memcpy(&header[0], "HSLDLT01", 8);
  header[1] = static_cast<std::uint64_t>(n);
  header[2] = static_cast<std::uint64_t>(blocks);
  header[3] = rows.size();
  header[4] = static_cast<std::uint64_t>(valptr[blocks]);
  header[5] = is_complex_v<S> ? 2 : 0;
  header[6] = meaning.real_form ? 1 : 0;
  header[7] = meaning.conjugate_l ? 1 : 0;
  std::memcpy(&header[8], &meaning.shift, 8);
  header[9] = static_cast<std::uint64_t>(negatives);
  header[10] = at.total;
  write_segment(file, 0, header);
  write_segment(file, at.perm, perm);
  write_segment(file, at.scale, scale);
  write_segment(file, at.d, d);
  write_segment(file, at.e, e);
  write_segment(file, at.two, two);
  write_segment(file, at.first, first);
  write_segment(file, at.rowptr, rowptr);
  write_segment(file, at.valptr, valptr);
  write_segment(file, at.rows, rows);

  // L: the unit lower triangle of the pivot rows (zero where D has the 2x2 pivots), then the rows
  // below in their new order.
  std::vector<RowRange> ranges;
  std::vector<std::size_t> starts;
  cut_pieces(f, ranges, starts);
  const auto fill_rows = [&](const RowRange& r, S* out) {
    const FrontView<S>& x = f.fronts[r.block];
    const int k = x.npiv, p0 = first[r.block];
    const auto row_of = [&](int i) { return out + static_cast<std::ptrdiff_t>(i - r.begin) * k; };
    const S* below = f.panels(x, [&](int c0, int width, const S* a) {
      for (int i = std::max(c0, r.begin); i < std::min(k, r.end); ++i) {
        const S* from = a + static_cast<std::ptrdiff_t>(i - c0) * width;
        S* row = row_of(i);
        std::copy(from, from + std::min(width, i - c0), row + c0);
        if (i >= c0 + width) continue;
        if (i > c0 && two[p0 + i - 1]) row[i - 1] = S(0);
        row[i] = S(1);
        std::fill(row + i + 1, row + k, S(0));
      }
    });
    for (int i = std::max(k, r.begin); i < r.end; ++i) {
      const S* from = below + static_cast<std::ptrdiff_t>(place[rowptr[r.block] + (i - k)]) * k;
      std::copy(from, from + k, row_of(i));
    }
  };
  const std::int64_t pieces = static_cast<std::int64_t>(starts.size()) - 1;
#pragma omp parallel for schedule(dynamic, 1)
  for (std::int64_t p = 0; p < pieces; ++p) {
    const RowRange& begin = ranges[starts[p]];
    std::size_t count = 0;
    for (std::size_t i = starts[p]; i < starts[p + 1]; ++i)
      count += static_cast<std::size_t>(ranges[i].end - ranges[i].begin) *
               static_cast<std::size_t>(f.fronts[ranges[i].block].npiv);
    const std::uint64_t offset = static_cast<std::uint64_t>(valptr[begin.block]) +
                                 static_cast<std::uint64_t>(begin.begin) *
                                     static_cast<std::uint64_t>(f.fronts[begin.block].npiv);
    const std::uint64_t end = at.l + (offset + count) * sizeof(S);
    const std::size_t padding = p + 1 == pieces ? static_cast<std::size_t>(at.total - end) : 0;
    file.write(at.l + offset * sizeof(S), count * sizeof(S) + padding, [&](char* bytes) {
      S* out = reinterpret_cast<S*>(bytes);
      for (std::size_t i = starts[p]; i < starts[p + 1]; ++i) {
        fill_rows(ranges[i], out);
        out += static_cast<std::ptrdiff_t>(ranges[i].end - ranges[i].begin) *
               f.fronts[ranges[i].block].npiv;
      }
      std::memset(bytes + count * sizeof(S), 0, padding);
    });
  }
  file.close();
  return at.total;
}

#define HS_INSTANTIATE_LDL_FILE(S)                                                  \
  template std::uint64_t ldl_file_bytes<S>(const FactorView<S>&);                   \
  template std::uint64_t ldl_work_bytes<S>(const FactorView<S>&);                   \
  template std::uint64_t write_ldl_file<S>(const FactorView<S>&, const LdlMeaning&, \
                                           const std::string&);

HS_FOR_EACH_SCALAR(HS_INSTANTIATE_LDL_FILE)
#undef HS_INSTANTIATE_LDL_FILE

}  // namespace hs::mumps
