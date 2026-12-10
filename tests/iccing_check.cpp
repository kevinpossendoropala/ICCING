//  Checks ICCING output directories; used by the example tests (tests/CMakeLists.txt).
//
//    iccing_check compare [--exact] <expected dir> <actual dir>
//        Every file in <expected dir> must match the file of the same name in <actual dir>,
//        number by number: within a relative 1e-5 (the outputs are written with 6 digits), or
//        an absolute 1e-9 times the largest |number| in the file. --exact: identical bytes.
//        <name>.summary in <expected dir> is compared with the summary of <name>. Files in
//        <actual dir> missing from <expected dir> are errors too. run_parameters* files are
//        skipped: they hold the output directory.
//    iccing_check summarize <file>
//        Prints the summary of a file: its rows and columns, then per column the sum, the sum
//        of |x|, the minimum and the maximum.
//    iccing_check snapshot <output dir> <reference dir>
//        Writes <reference dir> for compare: files up to 16 KiB copied, larger ones summarized.
//    iccing_check conservation <output dir> <event>
//        densities<event>.dat holds the energy of ic_converted<event>.dat (relative 1e-5), and
//        each charge sums to zero (within 1e-6 of the sum of its |x|).
//
//  Exit status 0 if the check passes, 1 if not, 2 on wrong usage.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace
{
const double relative_tolerance = 1e-5;
const double absolute_tolerance = 1e-9;  //  times the largest |number| in the file
const std::uintmax_t largest_copied = 16*1024;
const int mismatches_shown = 10;

std::string ReadText(const fs::path &path)
{
  std::ifstream input(path, std::ios::binary);
  if (!input)
  {
    std::cerr << "iccing_check: cannot open '" << path.string() << "'\n";
    std::exit(1);
  }
  std::stringstream text;
  text << input.rdbuf();
  return text.str();
}

//  Whitespace-separated words, with the line each is on; lines starting with # are skipped
struct Word
{
  std::string text;
  int line;
};

std::vector<Word> Words(const std::string &text)
{
  std::vector<Word> words;
  std::istringstream lines(text);
  std::string line;
  int number = 0;
  while (std::getline(lines, line))
  {
    number++;
    if (!line.empty() && line[0] == '#') { continue; }
    std::istringstream fields(line);
    std::string word;
    while (fields >> word) { words.push_back({word, number}); }
  }
  return words;
}

bool ToNumber(const std::string &word, double &value)
{
  char *end = nullptr;
  value = std::strtod(word.c_str(), &end);
  return end != word.c_str() && *end == '\0';
}

//  Rows of numbers of a file
std::vector<std::vector<double>> Table(const fs::path &path)
{
  std::vector<std::vector<double>> rows;
  std::istringstream lines(ReadText(path));
  std::string line;
  while (std::getline(lines, line))
  {
    std::istringstream fields(line);
    std::vector<double> row;
    std::string word;
    double value;
    while (fields >> word)
    {
      if (!ToNumber(word, value))
      {
        std::cerr << "iccing_check: '" << path.string() << "' holds '" << word << "', not a number\n";
        std::exit(1);
      }
      row.push_back(value);
    }
    if (!row.empty()) { rows.push_back(row); }
  }
  return rows;
}

std::string Summary(const fs::path &path)
{
  const std::vector<std::vector<double>> rows = Table(path);
  size_t columns = 0;
  for (const auto &row : rows) { columns = std::max(columns, row.size()); }

  std::ostringstream summary;
  summary << std::setprecision(17);
  summary << "# summary of " << path.filename().string()
          << ": rows and columns, then per column: sum, sum of |x|, minimum, maximum\n";
  summary << rows.size() << ' ' << columns << '\n';
  for (size_t column = 0; column < columns; column++)
  {
    double sum = 0, abs_sum = 0;
    double low = INFINITY, high = -INFINITY;
    for (const auto &row : rows)
    {
      if (column >= row.size()) { continue; }
      const double value = row[column];
      sum += value;
      abs_sum += std::fabs(value);
      low = std::min(low, value);
      high = std::max(high, value);
    }
    summary << sum << ' ' << abs_sum << ' ' << low << ' ' << high << '\n';
  }
  return summary.str();
}

//  Number of mismatches between expected and actual text, each reported under name
int CompareText(const std::string &name, const std::string &expected, const std::string &actual,
                bool exact)
{
  if (exact)
  {
    if (expected == actual) { return 0; }
    std::cerr << name << ": differs\n";
    return 1;
  }

  const std::vector<Word> want = Words(expected);
  const std::vector<Word> got = Words(actual);
  if (want.size() != got.size())
  {
    std::cerr << name << ": " << got.size() << " numbers, expected " << want.size() << '\n';
    return 1;
  }

  double scale = 0;  //  largest |number| in the expected file
  for (const Word &word : want)
  {
    double value;
    if (ToNumber(word.text, value) && std::isfinite(value)) { scale = std::max(scale, std::fabs(value)); }
  }

  int mismatches = 0;
  for (size_t i = 0; i < want.size(); i++)
  {
    if (want[i].text == got[i].text) { continue; }
    double a, b;
    const bool numbers = ToNumber(want[i].text, a) && ToNumber(got[i].text, b);
    if (numbers && std::fabs(a - b) <= relative_tolerance*std::max(std::fabs(a), std::fabs(b))
                                       + absolute_tolerance*scale)
    {
      continue;
    }
    if (mismatches < mismatches_shown)
    {
      std::cerr << name << " line " << got[i].line << ": " << got[i].text << ", expected "
                << want[i].text << '\n';
    }
    mismatches++;
  }
  if (mismatches > mismatches_shown)
  {
    std::cerr << name << ": " << mismatches << " numbers differ in all\n";
  }
  return mismatches;
}

bool Skipped(const fs::path &file)
{
  return file.filename().string().rfind("run_parameters", 0) == 0;
}

std::set<std::string> FileNames(const fs::path &dir)
{
  if (!fs::is_directory(dir))
  {
    std::cerr << "iccing_check: '" << dir.string() << "' is not a directory\n";
    std::exit(1);
  }
  std::set<std::string> names;
  for (const auto &entry : fs::directory_iterator(dir))
  {
    if (entry.is_regular_file() && !Skipped(entry.path()) && entry.path().filename() != "README.md")
    {
      names.insert(entry.path().filename().string());
    }
  }
  return names;
}

int Compare(const fs::path &expected_dir, const fs::path &actual_dir, bool exact)
{
  int failed_files = 0;
  std::set<std::string> unchecked = FileNames(actual_dir);
  for (const std::string &name : FileNames(expected_dir))
  {
    const bool summary = fs::path(name).extension() == ".summary";
    const std::string output = summary ? fs::path(name).stem().string() : name;
    if (!fs::exists(actual_dir/output))
    {
      std::cerr << output << ": missing from " << actual_dir.string() << '\n';
      failed_files++;
      continue;
    }
    unchecked.erase(output);
    const std::string expected = ReadText(expected_dir/name);
    const std::string actual = summary ? Summary(actual_dir/output) : ReadText(actual_dir/output);
    if (CompareText(summary ? name : output, expected, actual, exact && !summary) > 0)
    {
      failed_files++;
    }
  }
  for (const std::string &name : unchecked)
  {
    std::cerr << name << ": not in " << expected_dir.string() << '\n';
    failed_files++;
  }
  if (failed_files > 0)
  {
    std::cerr << failed_files << " file(s) of " << actual_dir.string() << " do not match "
              << expected_dir.string() << '\n';
    return 1;
  }
  return 0;
}

int Snapshot(const fs::path &output_dir, const fs::path &reference_dir)
{
  fs::create_directories(reference_dir);
  for (const std::string &name : FileNames(output_dir))
  {
    const fs::path file = output_dir/name;
    if (fs::file_size(file) <= largest_copied)
    {
      fs::copy_file(file, reference_dir/name, fs::copy_options::overwrite_existing);
    }
    else
    {
      std::ofstream(reference_dir/(name + ".summary")) << Summary(file);
    }
  }
  return 0;
}

int Conservation(const fs::path &output_dir, const std::string &event)
{
  //  densities: a header line, then x y e rho_B rho_S rho_Q; ic_converted: x y e
  std::vector<std::vector<double>> densities = Table(output_dir/("densities" + event + ".dat"));
  const std::vector<std::vector<double>> converted = Table(output_dir/("ic_converted" + event + ".dat"));
  if (densities.empty())
  {
    std::cerr << "densities" << event << ".dat is empty\n";
    return 1;
  }
  densities.erase(densities.begin());

  double energy = 0, initial_energy = 0;
  double charge[3] = {0, 0, 0}, abs_charge[3] = {0, 0, 0};
  for (const auto &row : densities)
  {
    if (row.size() < 6)
    {
      std::cerr << "densities" << event << ".dat: a row has " << row.size() << " numbers, not 6\n";
      return 1;
    }
    energy += row[2];
    for (int k = 0; k < 3; k++)
    {
      charge[k] += row[3 + k];
      abs_charge[k] += std::fabs(row[3 + k]);
    }
  }
  for (const auto &row : converted) { initial_energy += row.at(2); }

  bool ok = true;
  std::cout << std::setprecision(10);
  const double energy_change = std::fabs(energy - initial_energy)/initial_energy;
  std::cout << "energy " << energy << ", initial " << initial_energy << ": relative change "
            << energy_change << '\n';
  if (!(energy_change < 1e-5)) { ok = false; }

  const char *names[3] = {"baryon", "strangeness", "electric charge"};
  for (int k = 0; k < 3; k++)
  {
    const double imbalance = abs_charge[k] > 0 ? std::fabs(charge[k])/abs_charge[k] : 0;
    std::cout << names[k] << ": net " << charge[k] << ", sum of |x| " << abs_charge[k]
              << ", ratio " << imbalance << '\n';
    if (!(imbalance < 1e-6)) { ok = false; }
  }
  if (!ok) { std::cerr << "energy or charge not conserved\n"; }
  return ok ? 0 : 1;
}

int Usage()
{
  std::cerr << "usage: iccing_check compare [--exact] <expected dir> <actual dir>\n"
               "       iccing_check summarize <file>\n"
               "       iccing_check snapshot <output dir> <reference dir>\n"
               "       iccing_check conservation <output dir> <event>\n";
  return 2;
}
}  // namespace

int main(int argc, char *argv[])
{
  std::vector<std::string> args(argv + 1, argv + argc);
  if (args.empty()) { return Usage(); }
  const std::string command = args[0];
  args.erase(args.begin());

  if (command == "compare")
  {
    const bool exact = !args.empty() && args[0] == "--exact";
    if (exact) { args.erase(args.begin()); }
    if (args.size() != 2) { return Usage(); }
    return Compare(args[0], args[1], exact);
  }
  if (command == "summarize" && args.size() == 1)
  {
    std::cout << Summary(args[0]);
    return 0;
  }
  if (command == "snapshot" && args.size() == 2) { return Snapshot(args[0], args[1]); }
  if (command == "conservation" && args.size() == 2) { return Conservation(args[0], args[1]); }
  return Usage();
}
