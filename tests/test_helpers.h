#ifndef ICCING_TEST_HELPERS_H
#define ICCING_TEST_HELPERS_H

#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

#include <unistd.h>

//  A new empty directory for one test, removed when the test ends
class ScratchDir
{
public:
  ScratchDir()
  {
    const testing::TestInfo *test = testing::UnitTest::GetInstance()->current_test_info();
    path_ = std::filesystem::temp_directory_path()
          / ("iccing_" + std::string(test->test_suite_name()) + "_" + test->name() + "_"
             + std::to_string(getpid()));
    std::filesystem::remove_all(path_);
    std::filesystem::create_directories(path_);
  }
  ~ScratchDir() { std::filesystem::remove_all(path_); }
  ScratchDir(const ScratchDir &) = delete;
  ScratchDir &operator=(const ScratchDir &) = delete;

  //  Path of name inside the directory
  std::string operator/(const std::string &name) const { return (path_ / name).string(); }

private:
  std::filesystem::path path_;
};

inline void WriteFile(const std::string &path, const std::string &content)
{
  std::ofstream output(path);
  output << content;
}

inline std::string ReadFile(const std::string &path)
{
  std::ifstream input(path);
  std::stringstream content;
  content << input.rdbuf();
  return content.str();
}

#endif
