// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// For the tests that write factors: skipped with the environment's MUMPS (HS_MUMPS=env), which was
// built without patches/mumps-5.8.2-factor-view.patch. That the default build has the patch is
// checked by tests/py/test_check_claim.py, which skips by the configuration of the build only.
#pragma once

#include <gtest/gtest.h>

#include <string>

#include "hsolve/factor.hpp"

namespace hs::test {

/// Why default factors cannot be written with the MUMPS of this build ("" = they can).
inline std::string factor_view_obstacle() {
  return make_mumps_factorization<double>()->write_factors_obstacle();
}

class NeedsFactorView : public ::testing::Test {
 protected:
  void SetUp() override {
    if (const std::string why = factor_view_obstacle(); !why.empty()) GTEST_SKIP() << why;
  }
};

}  // namespace hs::test
