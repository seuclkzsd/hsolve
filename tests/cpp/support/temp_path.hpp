// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
// Files that a test writes and reads again.
#pragma once

#include <gtest/gtest.h>
#include <unistd.h>

#include <filesystem>
#include <string>
#include <system_error>

namespace hs::test {

/// A directory of this process alone, removed at its end: two copies of a test program may run at
/// the same time.
inline const std::string& temp_dir() {
  struct Dir {
    std::string path = ::testing::TempDir() + "/hsolve-test-" + std::to_string(::getpid());
    Dir() { std::filesystem::create_directories(path); }
    ~Dir() {
      std::error_code ec;
      std::filesystem::remove_all(path, ec);
    }
  };
  static const Dir dir;
  return dir.path;
}

}  // namespace hs::test
