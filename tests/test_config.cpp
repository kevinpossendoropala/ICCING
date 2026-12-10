//  Reading a config file: names, values, errors, and run_parameters<N>.dat
#include "io.h"
#include "test_helpers.h"

using testing::ExitedWithCode;

namespace
{
//  The parameters every run needs, writing to dir/out
std::string Required(const ScratchDir &dir)
{
  return "eos_file              eos.dat\n"
         "quark_input_file      chemistry.dat\n"
         "output_dir            " + (dir / "out") + "\n";
}

//  The value run_parameters0.dat records for name, or "" if it has no such line
std::string Recorded(const ScratchDir &dir, const std::string &name)
{
  std::istringstream lines(ReadFile(dir / "out/run_parameters0.dat"));
  std::string line;
  while (std::getline(lines, line))
  {
    std::istringstream words(line);
    std::string key, value;
    if (words >> key >> std::ws && key == name && std::getline(words, value)) { return value; }
  }
  return "";
}
}  // namespace

TEST(Config, MinimalConfigWritesRunParameters)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", Required(dir) + "seed 7\n");
  IO io(dir / "a.conf");

  EXPECT_EQ(io.GetOutputDir(), dir / "out/");  //  a directory, with or without the slash
  EXPECT_EQ(Recorded(dir, "seed"), "7");
  EXPECT_EQ(Recorded(dir, "grid_step"), "0.06");  //  default
  EXPECT_EQ(Recorded(dir, "test"), "\"\"");       //  empty strings are written quoted
}

TEST(Config, SeedZeroRecordsTheSeedUsed)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", Required(dir) + "seed 0\n");
  IO io(dir / "a.conf");
  EXPECT_NE(Recorded(dir, "seed"), "0");
  EXPECT_NE(Recorded(dir, "seed"), "");
}

TEST(Config, ReadsOlderNamesCommentsAndQuotes)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf",
            "# a comment line\n"
            "\n"
            "eos_file \"eos table.dat\"   # quoted: holds a space\n"
            "quark_input_file chemistry.dat\n"
            "output_dir " + (dir / "out") + "\n"
            "seed_ 12345\n"
            "kappa_ 1.5\n"
            "greens_functions_chuncks 4\n"
            "test \"\"\n");
  IO io(dir / "a.conf");

  EXPECT_EQ(Recorded(dir, "seed"), "12345");
  EXPECT_EQ(Recorded(dir, "kappa"), "1.5");
  EXPECT_EQ(Recorded(dir, "greens_functions_chunks"), "4");
  EXPECT_EQ(Recorded(dir, "eos_file"), "\"eos table.dat\"");
}

TEST(Config, LaterValueWinsWithAWarning)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", Required(dir) + "seed 1\nseed 2\n");
  testing::internal::CaptureStderr();
  IO io(dir / "a.conf");
  const std::string warnings = testing::internal::GetCapturedStderr();

  EXPECT_EQ(Recorded(dir, "seed"), "2");
  EXPECT_NE(warnings.find("a.conf:5: seed is set again (line 4); this value is used"),
            std::string::npos) << warnings;
}

TEST(Config, UnusedParameterWarns)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", Required(dir) + "background_points 10\n");
  testing::internal::CaptureStderr();
  IO io(dir / "a.conf");
  const std::string warnings = testing::internal::GetCapturedStderr();
  EXPECT_NE(warnings.find("background_points has no effect and is ignored"), std::string::npos)
      << warnings;
  EXPECT_EQ(Recorded(dir, "background_points"), "");  //  and is not recorded
}

//  run_parameters<N>.dat is a config that reads back to the same parameters
TEST(Config, RunParametersReadBackUnchanged)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", Required(dir) +
            "seed 99\n"
            "grid_step 0.03\n"
            "density_profile_type Kernel\n"
            "max_charge_to_energy 1\n"
            "alpha_s 0.1234567890123\n");
  IO first(dir / "a.conf");
  const std::string written = ReadFile(dir / "out/run_parameters0.dat");
  std::filesystem::copy_file(dir / "out/run_parameters0.dat", dir / "again.conf");

  IO second(dir / "again.conf");
  EXPECT_EQ(ReadFile(dir / "out/run_parameters0.dat"), written);
  EXPECT_EQ(Recorded(dir, "alpha_s"), "0.1234567890123");
}

//  --print-defaults lists every parameter with a value the reader accepts
TEST(Config, PrintDefaultsIsAValidConfig)
{
  ScratchDir dir;
  std::ostringstream defaults;
  IO::PrintDefaults(defaults);
  WriteFile(dir / "a.conf", defaults.str() + Required(dir));

  testing::internal::CaptureStderr();  //  the required files are set a second time
  IO io(dir / "a.conf");
  testing::internal::GetCapturedStderr();
  EXPECT_EQ(Recorded(dir, "grid_max"), "12");
}

//__________________________________________________________________________________________
//  Mistakes stop the run with exit status 1 and say where they are

TEST(ConfigErrors, MissingFile)
{
  ScratchDir dir;
  EXPECT_EXIT(IO(dir / "missing.conf"), ExitedWithCode(1),
              "iccing: error: cannot open config file '.*missing.conf'");
}

TEST(ConfigErrors, UnknownNameSuggestsTheClosestOne)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", Required(dir) + "e_chop 1e-19\n");
  EXPECT_EXIT(IO(dir / "a.conf"), ExitedWithCode(1),
              "a.conf:4: unknown parameter 'e_chop' \\(did you mean 's_chop'\\?\\)");
}

TEST(ConfigErrors, ValueOfTheWrongType)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", Required(dir) + "grid_step 0.1x\n");
  EXPECT_EXIT(IO(dir / "a.conf"), ExitedWithCode(1),
              "a.conf:4: grid_step needs a number, not '0.1x'");

  WriteFile(dir / "b.conf", Required(dir) + "seed 1.5\n");
  EXPECT_EXIT(IO(dir / "b.conf"), ExitedWithCode(1), "b.conf:4: seed needs an integer, not '1.5'");
}

TEST(ConfigErrors, MissingOrExtraValue)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", Required(dir) + "seed\n");
  EXPECT_EXIT(IO(dir / "a.conf"), ExitedWithCode(1), "a.conf:4: no value for seed");

  WriteFile(dir / "b.conf", Required(dir) + "seed 1 2\n");
  EXPECT_EXIT(IO(dir / "b.conf"), ExitedWithCode(1), "b.conf:4: more than one value for seed: '2'");

  WriteFile(dir / "c.conf", Required(dir) + "test \"unclosed\n");
  EXPECT_EXIT(IO(dir / "c.conf"), ExitedWithCode(1), "c.conf:4: no closing \"");
}

TEST(ConfigErrors, ValueNotAllowed)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", Required(dir) + "dipole_model XYZ\n");
  EXPECT_EXIT(IO(dir / "a.conf"), ExitedWithCode(1),
              "a.conf:4: dipole_model must be one of GBW, MV, not 'XYZ'");
}

TEST(ConfigErrors, ValueOutOfRange)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", Required(dir) + "grid_step -1\n");
  EXPECT_EXIT(IO(dir / "a.conf"), ExitedWithCode(1), "a.conf:4: grid_step must be positive, not -1");

  WriteFile(dir / "b.conf", Required(dir) + "first_event 3\nlast_event 2\n");
  EXPECT_EXIT(IO(dir / "b.conf"), ExitedWithCode(1),
              "b.conf:5: last_event must be at least first_event \\(3\\), not 2");
}

TEST(ConfigErrors, RequiredFileNotSet)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", "quark_input_file chemistry.dat\n");
  EXPECT_EXIT(IO(dir / "a.conf"), ExitedWithCode(1), "eos_file must be set, not \"\" \\(its default\\)");
}

TEST(ConfigErrors, ParametersThatDoNotWorkTogether)
{
  ScratchDir dir;
  WriteFile(dir / "a.conf", Required(dir) + "density_profile_type Kernel\ngreens_evolution 2\n");
  EXPECT_EXIT(IO(dir / "a.conf"), ExitedWithCode(1),
              "density_profile_type must be Greens with greens_evolution 2");
}
