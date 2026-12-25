// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// The OpenMP thread count of a solve (src/driver/internal.hpp team_size): a configured count, a
// count from OMP_NUM_THREADS and one the caller set are kept; only the automatic "all cores" is
// lowered, for small problems.
#include <gtest/gtest.h>

#include <algorithm>
#include <cstdlib>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "driver/internal.hpp"
#include "hsolve/solver.hpp"
#include "support/fixtures.hpp"

namespace {

using hs::index_t;
using hs::driver::kSmallProblemOrder;
using hs::driver::kSmallProblemThreads;
using hs::driver::team_size;

TEST(DriverThreads, OnlyTheAutomaticCountOfASmallProblemIsLowered) {
  const index_t small = 1000, large = kSmallProblemOrder;
  // Automatic: nothing configured, no OMP_NUM_THREADS, every core available.
  EXPECT_EQ(team_size(0, nullptr, 16, 16, small, false), kSmallProblemThreads);
  EXPECT_EQ(team_size(0, "", 64, 64, small, true), kSmallProblemThreads);
  // The order decides, a complex one three times as strongly.
  EXPECT_EQ(team_size(0, nullptr, 16, 16, large - 1, false), kSmallProblemThreads);
  EXPECT_EQ(team_size(0, nullptr, 16, 16, large, false), 0);
  EXPECT_EQ(team_size(0, nullptr, 16, 16, large / 3 - 1, true), kSmallProblemThreads);
  EXPECT_EQ(team_size(0, nullptr, 16, 16, large / 3, true), 0);
  EXPECT_EQ(team_size(0, nullptr, 16, 16, 0, false), kSmallProblemThreads);
  // Never more threads than there would be.
  for (int procs = 1; procs <= kSmallProblemThreads; ++procs)
    EXPECT_EQ(team_size(0, nullptr, procs, procs, small, false), 0) << procs;
}

TEST(DriverThreads, EveryExplicitCountIsKept) {
  for (const int t : {1, 2, 8, 16, 64}) EXPECT_EQ(team_size(t, nullptr, 16, 16, 1000, false), t);
  EXPECT_EQ(team_size(12, "4", 4, 16, 1000, false), 12);
  // OMP_NUM_THREADS, also where it names every core.
  EXPECT_EQ(team_size(0, "16", 16, 16, 1000, false), 0);
  EXPECT_EQ(team_size(0, "4", 4, 16, 1000, false), 0);
  // omp_set_num_threads by the calling program.
  EXPECT_EQ(team_size(0, nullptr, 12, 16, 1000, false), 0);
  EXPECT_EQ(team_size(0, nullptr, 32, 16, 1000, false), 0);
}

#ifdef _OPENMP
/// Threads the factorization of a small solve used (its options name the resolved count).
int threads_of_a_solve(int configured) {
  hs::SolverConfig cfg;
  cfg.target.mode = hs::TargetMode::Nearest;
  cfg.target.sigma = 0.3;
  cfg.target.k = 4;
  cfg.threads = configured;
  cfg.memory_budget_gb = 4.0;
  const auto sol = hs::solve(hs::test::laplacian_2d<double>(12, 11), nullptr, cfg);
  EXPECT_TRUE(sol.report.success);
  return sol.report.factor_options.threads;
}

TEST(DriverThreads, ASolveFollowsTheRuleAndRestoresTheCallersCount) {
  const char* env = std::getenv("OMP_NUM_THREADS");
  const std::string saved = env ? env : "";
  const int before = omp_get_max_threads(), procs = omp_get_num_procs();
  EXPECT_EQ(threads_of_a_solve(3), 3);
  EXPECT_EQ(omp_get_max_threads(), before);
  // The variable is read when the solve starts; libgomp's own count was fixed at program start.
  unsetenv("OMP_NUM_THREADS");
  omp_set_num_threads(procs);
  EXPECT_EQ(threads_of_a_solve(0), std::min(procs, kSmallProblemThreads));
  EXPECT_EQ(omp_get_max_threads(), procs);
  EXPECT_EQ(threads_of_a_solve(5), 5);
  omp_set_num_threads(procs + 1);  // the program's choice
  EXPECT_EQ(threads_of_a_solve(0), procs + 1);
  setenv("OMP_NUM_THREADS", std::to_string(procs).c_str(), 1);
  omp_set_num_threads(procs);
  EXPECT_EQ(threads_of_a_solve(0), procs);
  if (env) {
    setenv("OMP_NUM_THREADS", saved.c_str(), 1);
  } else {
    unsetenv("OMP_NUM_THREADS");
  }
  omp_set_num_threads(before);
}
#endif

}  // namespace
