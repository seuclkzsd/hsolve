// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// QL (?syev / ?heev) against divide and conquer (?syevd / ?heevd) on the projected matrices of a
// restarted block Lanczos run - diag(theta) of the kept Ritz pairs, the arrow of p coupling rows,
// then block tridiagonal - by order: eigenvectors wanted. Calibrates lapack::kHeevdMinOrder
// and the test cost of the probe schedule (src/eigen/probe_schedule.hpp).
//
//   python3 tools/run/guard.py --exclusive --timeout 300 --
//     build/release/bench_heevd_orders [--p 8] [--reps 9] [--threads 1,4,16] [--orders 16,32,...]
// One JSON object per order, scalar type and thread count: medians in ms, and the largest
// ||S^H S - I||_max of both.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "hsolve/dense.hpp"
#include "hsolve/types.hpp"
#include "hsolve/util.hpp"
#include "linalg/blas_lapack.hpp"
#include "linalg/dense_ops.hpp"

namespace {

using hs::cplx;
using hs::DenseMatrix;
using hs::index_t;

std::vector<int> int_list(const char* s) {
  std::vector<int> v;
  std::stringstream ss(s);
  for (std::string e; std::getline(ss, e, ',');) v.push_back(std::stoi(e));
  return v;
}

/// Projected matrix of order m after a restart that kept two thirds of it.
template <class T>
DenseMatrix<T> projected(index_t m, index_t p) {
  DenseMatrix<T> r(m, m), h(m, m);
  for (index_t j = 0; j < m; ++j) hs::linalg::fill_random(r.col(j), m, 7, j);
  h.set_zero();
  const index_t k = 2 * m / 3 / p * p;
  for (index_t j = 0; j < m; ++j)
    for (index_t i = j; i < m; ++i) {
      T v(0);
      if (i == j)
        v = T(j < k ? 1.0 + 0.3 * std::real(r(i, j)) : 0.5 * std::real(r(i, j)));
      else if (j < k ? (i >= k && i < k + p) : i <= j + p)
        v = r(i, j) * (j < k ? 1e-5 : 0.1);
      h(i, j) = v;
      h(j, i) = hs::conj_if(v);
    }
  return h;
}

template <class T>
double orthogonality(const DenseMatrix<T>& s) {
  const index_t m = s.rows();
  double worst = 0.0;
  for (index_t j = 0; j < m; ++j)
    for (index_t i = 0; i <= j; ++i)
      worst = std::max(worst, std::abs(hs::linalg::dot(m, s.col(i), s.col(j)) - T(i == j ? 1 : 0)));
  return worst;
}

template <class T, class Solver>
double median_ms(const DenseMatrix<T>& h, int reps, DenseMatrix<T>& s, std::vector<double>& w,
                 Solver&& solve) {
  std::vector<double> t;
  for (int r = 0; r < reps; ++r) {
    s = h;
    hs::Timer timer;
    solve(static_cast<int>(h.rows()), s.data(), w.data());
    t.push_back(timer.seconds());
  }
  std::sort(t.begin(), t.end());
  return 1e3 * t[t.size() / 2];
}

template <class T>
void run(const char* scalar, index_t m, index_t p, int reps, int threads) {
  const DenseMatrix<T> h = projected<T>(m, p);
  DenseMatrix<T> s;
  std::vector<double> w(static_cast<std::size_t>(m));
  const double ql = median_ms(
      h, reps, s, w, [](int n, T* a, double* e) { hs::lapack::heev('V', 'L', n, a, n, e); });
  const double oql = orthogonality(s);
  const double dc =
      median_ms(h, reps, s, w, [](int n, T* a, double* e) { hs::lapack::heevd('L', n, a, n, e); });
  std::printf(
      "{\"scalar\": \"%s\", \"threads\": %d, \"m\": %ld, \"p\": %ld, \"reps\": %d, "
      "\"ql_ms\": %.4f, \"dc_ms\": %.4f, \"ql_orth\": %.1e, \"dc_orth\": %.1e}\n",
      scalar, threads, static_cast<long>(m), static_cast<long>(p), reps, ql, dc, oql,
      orthogonality(s));
  std::fflush(stdout);
}

}  // namespace

int main(int argc, char** argv) {
  index_t p = 8;
  int reps = 9;
  std::vector<int> threads{hs::max_threads()},
      orders{16, 24, 32, 48, 64, 96, 128, 200, 300, 500, 800};
  for (int i = 1; i + 1 < argc; i += 2) {
    if (!std::strcmp(argv[i], "--p"))
      p = std::atol(argv[i + 1]);
    else if (!std::strcmp(argv[i], "--reps"))
      reps = std::atoi(argv[i + 1]);
    else if (!std::strcmp(argv[i], "--threads"))
      threads = int_list(argv[i + 1]);
    else if (!std::strcmp(argv[i], "--orders"))
      orders = int_list(argv[i + 1]);
  }
  for (int t : threads) {
#ifdef _OPENMP
    omp_set_num_threads(t);
#endif
    for (int m : orders) {
      run<double>("real", m, p, reps, t);
      run<cplx>("complex", m, p, reps, t);
    }
  }
  return 0;
}
