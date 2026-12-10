#include "io.h"
#include "error.h"
#include "version.h"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <filesystem>
#include <iomanip>
#include <sstream>
#include <system_error>
#include <type_traits>

using namespace std;

//__________________________________________________________________________________________
//##########################################################################################
//  Config parameters
//    One row per parameter: group, name, other names it is read under, member, default
//    (written as in a config file), description, allowed values (empty: any value of the
//    member's type) and, last, true for parameters that no longer do anything (still read,
//    so that old configs run, with a warning).
//    Defaults, reading, run_parameters<N>.dat and --print-defaults all come from this table.
//##########################################################################################
const vector<IO::ConfigParam> &IO::ConfigTable()
{
  static const vector<ConfigParam> table = {
    {"Input and output files", "trento_input_dir", {}, &IO::trento_input_dir, "",
      "directory holding TRENTo's ic<N>.dat, TA<N>.dat and TB<N>.dat"},
    {"Input and output files", "quark_input_file", {}, &IO::quark_input_file, "",
      "quark chemistry table (GBW_Chemistry.dat)"},
    {"Input and output files", "eos_file", {}, &IO::eos_file, "",
      "equation of state table (derv21.dat)"},
    {"Input and output files", "background_attractor_file", {}, &IO::background_attractor_file, "",
      "background attractor table (BackgroundAttractorRTA.txt); greens_evolution 1 and 2"},
    {"Input and output files", "greens_functions_file", {}, &IO::greens_functions_file, "",
      "Green's function table (GreensFunctionsRTA_New.txt); greens_evolution 1 and 2"},
    {"Input and output files", "output_dir", {}, &IO::output_dir, "",
      "directory the outputs are written to; created if missing"},
    {"Input and output files", "input_type", {}, &IO::input_type, "1",
      "TRENTo files: 0 full grid, 1 sparse", {"0", "1"}},
    {"Input and output files", "output_type", {}, &IO::output_type, "1",
      "output grids: 0 full grid, 1 sparse", {"0", "1"}},

    {"Run", "seed", {"seed_"}, &IO::seed_, "0",
      "random seed; 0 seeds from the clock, and run_parameters<N>.dat records the seed used"},
    {"Run", "test", {"test_"}, &IO::test_, "",
      "diagnostic run instead of a normal one; \"\" for a normal run",
      {"\"\"", "GluonEnergyDist", "CorrelationFunction", "SingleQuark", "QuarkRatio",
       "ConvertEvent", "hotspots", "SChop", "AllGlue"}},
    {"Run", "sub_test", {}, &IO::sub_test, "",
      "variant of a diagnostic run", {"\"\"", "SmoothProfile", "SingleChemistry"}},
    {"Run", "density_profile_type", {}, &IO::density_profile_type, "Gaussian",
      "spatial profile of a quark's deposit; Greens needs greens_evolution 1 or 2",
      {"Uniform", "Gaussian", "Kernel", "Greens"}},
    {"Run", "greens_evolution", {}, &IO::greens_evolution, "0",
      "0 none, 1 evolve the background to tau_hydro, 2 also spread the quarks with Green's functions",
      {"0", "1", "2"}},

    {"Events", "event_label", {}, &IO::event_label, "", "no effect", {}, true},
    {"Events", "first_event", {}, &IO::first_event, "0", "number of the first TRENTo event read"},
    {"Events", "last_event", {}, &IO::last_event, "0", "number of the last TRENTo event read"},
    {"Events", "repeat_event", {}, &IO::repeat_event, "0",
      "samples every event this many extra times (outputs <N>_<k> instead of <N>)"},
    {"Events", "t_a", {}, &IO::t_a, "0", "1: read TA<N>.dat and write it out", {"0", "1"}},
    {"Events", "t_b", {}, &IO::t_b, "1",
      "TB<N>.dat is always read, since the saturation scale Q_s is computed from T_B", {"1"}},

    {"Gluons and quark pairs", "kappa", {"kappa_"}, &IO::kappa_, "1",
      "saturation scale Q_s = kappa*sqrt(T_B)"},
    {"Gluons and quark pairs", "gluon_radius", {"rad_"}, &IO::rad_, "0.5", "gluon radius (fm)"},
    {"Gluons and quark pairs", "quark_radius", {"qrad_"}, &IO::qrad_, "0.5",
      "quark radius (fm) of the Uniform, Gaussian and Kernel profiles"},
    {"Gluons and quark pairs", "lambda", {"lambda_"}, &IO::lambda_, "1",
      "gluon energies E are sampled from 1/E^lambda"},
    {"Gluons and quark pairs", "perturbative_regime", {}, &IO::perturbative_regime, "1",
      "a pair is placed only where each deposit is below perturbative_regime times the local energy; 0: no pairs (no charge), 1: no check"},
    {"Gluons and quark pairs", "max_charge_to_energy", {}, &IO::max_charge_to_energy, "0",
      "largest |charge density|/energy density (1/GeV) a pair may leave in a cell; 0: no limit (1 keeps CCAKE from failing in dilute cells)"},

    {"Quark pair splitting", "dipole_model", {}, &IO::dipole_model, "GBW",
      "dipole model of the pair correlation", {"GBW", "MV"}},
    {"Quark pair splitting", "alpha_s", {}, &IO::alpha_s, "0.3", "strong coupling"},
    {"Quark pair splitting", "alpha_min", {}, &IO::alpha_min, "0.01",
      "the quark's momentum fraction is sampled in [alpha_min, 1 - alpha_min]"},
    {"Quark pair splitting", "r_max", {}, &IO::r_max, "1",
      "the pair's separation is sampled in [0, r_max]"},
    {"Quark pair splitting", "lambda_bym", {}, &IO::lambda_bym, "0", "Lambda of the MV model"},
    {"Quark pair splitting", "up_chem", {}, &IO::up_chem, "0",
      "fixed probability of a u pair; if all four *_chem are 0 they come from quark_input_file"},
    {"Quark pair splitting", "down_chem", {}, &IO::down_chem, "0",
      "fixed probability of a d pair (see up_chem)"},
    {"Quark pair splitting", "strange_chem", {}, &IO::strange_chem, "0",
      "fixed probability of an s pair (see up_chem)"},
    {"Quark pair splitting", "charm_chem", {}, &IO::charm_chem, "0",
      "fixed probability of a c pair (see up_chem)"},

    {"Entropy to energy", "a_trento", {}, &IO::a_trento, "119",
      "entropy density = a_trento * TRENTo density"},
    {"Entropy to energy", "s_chop", {}, &IO::s_chop, "1e-19",
      "cells with entropy density at or below s_chop get no energy"},
    {"Entropy to energy", "up_chop", {}, &IO::up_chop, "0", "no effect", {}, true},
    {"Entropy to energy", "down_chop", {}, &IO::down_chop, "0", "no effect", {}, true},
    {"Entropy to energy", "strange_chop", {}, &IO::strange_chop, "0", "no effect", {}, true},
    {"Entropy to energy", "charm_chop", {}, &IO::charm_chop, "0", "no effect", {}, true},

    {"Green's function evolution", "background_points", {}, &IO::background_points, "0",
      "no effect", {}, true},
    {"Green's function evolution", "greens_functions_points", {}, &IO::greens_functions_points, "0",
      "rows in each w-tilde block of greens_functions_file"},
    {"Green's function evolution", "greens_functions_chunks", {"greens_functions_chuncks"},
      &IO::greens_functions_chuncks, "0", "number of w-tilde blocks in greens_functions_file"},
    {"Green's function evolution", "c_infinity", {}, &IO::c_infinity, "0",
      "C_infinity of the attractor"},
    {"Green's function evolution", "eta_over_s", {}, &IO::eta_over_s, "0",
      "shear viscosity over entropy density of the evolution"},
    {"Green's function evolution", "omega_tilde", {}, &IO::omega_tilde, "-1",
      "w-tilde used for every cell; negative: computed for each cell"},
    {"Green's function evolution", "tau_hydro", {}, &IO::tau_hydro, "0",
      "time (fm/c) the evolution runs to"},

    {"Grid and thresholds", "grid_max", {}, &IO::grid_max, "12",
      "the grid spans [-grid_max, grid_max] in x and y (fm)"},
    {"Grid and thresholds", "grid_step", {}, &IO::grid_step, "0.06", "grid spacing (fm)"},
    {"Grid and thresholds", "tau_0", {}, &IO::tau_0, "0.6", "initial time (fm/c)"},
    {"Grid and thresholds", "e_thresh", {}, &IO::e_thresh, "0.25",
      "smallest gluon energy (GeV) that makes a quark pair"},
    {"Grid and thresholds", "freezeout_thresh", {}, &IO::freezeout_thresh, "0",
      "if not 0, e_thresh = freezeout_thresh*pi*gluon_radius^2*tau_0"},
    {"Grid and thresholds", "charge_type", {}, &IO::charge_type, "BSQ",
      "charges tracked: BSQ (baryon, strangeness, electric) or UDS (quark flavours)",
      {"BSQ", "UDS"}},
    {"Grid and thresholds", "eccentricity_type", {}, &IO::eccentricity_type, "COM",
      "eccentricity reference: COM centre of mass, COC centre of each sign of charge",
      {"COM", "COC"}},
  };
  return table;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Look a parameter up by its name or one of its other names; nullptr if there is none
//##########################################################################################
const IO::ConfigParam *IO::FindParam(const string &key)
{
  for (const ConfigParam &param : ConfigTable())
  {
    if (param.name == key
        || find(param.aliases.begin(), param.aliases.end(), key) != param.aliases.end())
    {
      return &param;
    }
  }
  return nullptr;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Helpers for reading and writing config values
//##########################################################################################
//  Number of single-character edits that turn a into b
static size_t EditDistance(const string &a, const string &b)
{
  vector<size_t> row(b.size() + 1);
  for (size_t j = 0; j <= b.size(); j++) { row[j] = j; }
  for (size_t i = 1; i <= a.size(); i++)
  {
    size_t diagonal = row[0];
    row[0] = i;
    for (size_t j = 1; j <= b.size(); j++)
    {
      const size_t above = row[j];
      row[j] = min({row[j] + 1, row[j - 1] + 1, diagonal + (a[i - 1] == b[j - 1] ? 0 : 1)});
      diagonal = above;
    }
  }
  return row[b.size()];
}

//  Splits a config line into tokens: whitespace separates them, a token that starts with #
//  starts a comment, and "..." is one token that may be empty or hold spaces
static vector<string> SplitConfigLine(const string &line, const string &where)
{
  vector<string> tokens;
  size_t i = 0;
  while (true)
  {
    while (i < line.size() && isspace(static_cast<unsigned char>(line[i]))) { i++; }
    if (i == line.size() || line[i] == '#') { break; }

    if (line[i] == '"')
    {
      const size_t close = line.find('"', i + 1);
      if (close == string::npos)
      {
        Fatal(where + ": no closing \" in '" + line + "'");
      }
      tokens.push_back(line.substr(i + 1, close - i - 1));
      i = close + 1;
      if (i < line.size() && !isspace(static_cast<unsigned char>(line[i])))
      {
        Fatal(where + ": text right after a closing \" in '" + line + "'");
      }
    }
    else
    {
      size_t end = i;
      while (end < line.size() && !isspace(static_cast<unsigned char>(line[end]))) { end++; }
      tokens.push_back(line.substr(i, end - i));
      i = end;
    }
  }
  return tokens;
}

//  A string value as a config file token: quoted when empty or when it would not read back
static string QuoteIfNeeded(const string &value)
{
  const bool needs_quotes = value.empty() || value[0] == '#' || value[0] == '"'
    || any_of(value.begin(), value.end(), [](char c) { return isspace(static_cast<unsigned char>(c)); });
  return needs_quotes ? "\"" + value + "\"" : value;
}

//  Shortest text that reads back to exactly this double
static string FormatNumber(double value)
{
  char buffer[32];
  const to_chars_result result = to_chars(buffer, buffer + sizeof(buffer), value);
  return string(buffer, result.ptr);
}

static string JoinValues(const vector<string> &values)
{
  string joined;
  for (size_t i = 0; i < values.size(); i++)
  {
    joined += (i == 0 ? "" : ", ") + values[i];
  }
  return joined;
}

//  Appends value as "stream << value" writes it with the default format (printf's %.6g),
//  without the stream's per-number cost: the grids hold up to a few hundred thousand numbers
static void AppendNumber(string &text, double value)
{
  char buffer[32];
  const to_chars_result result = to_chars(buffer, buffer + sizeof(buffer), value,
                                          chars_format::general, 6);
  text.append(buffer, result.ptr);
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Set a parameter from its text value
//    Numbers must be the whole token ("0.3x" or, for an integer, "1.5" is an error), and
//    a parameter with allowed values must take one of them.
//##########################################################################################
void IO::SetParam(const ConfigParam &param, const string &value, const string &where)
{
  visit([&](auto member)
  {
    using T = remove_reference_t<decltype(this->*member)>;
    if constexpr (is_same_v<T, string>)
    {
      this->*member = value;
    }
    else
    {
      istringstream parse(value);
      T parsed;
      if (!(parse >> parsed) || !(parse >> ws).eof())
      {
        Fatal(where + ": " + param.name + " needs " + (is_same_v<T, int> ? "an integer" : "a number")
              + ", not '" + value + "'");
      }
      this->*member = parsed;
    }
  }, param.target);

  if (!param.allowed.empty()
      && find(param.allowed.begin(), param.allowed.end(), FormatValue(param)) == param.allowed.end())
  {
    Fatal(where + ": " + param.name + " must be "
          + (param.allowed.size() == 1 ? param.allowed[0] : "one of " + JoinValues(param.allowed))
          + ", not '" + value + "' (" + param.description + ")");
  }
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  A parameter's current value as a config file token that reads back to the same value
//##########################################################################################
string IO::FormatValue(const ConfigParam &param) const
{
  return visit([&](auto member) -> string
  {
    const auto &value = this->*member;
    using T = decay_t<decltype(value)>;
    if constexpr (is_same_v<T, string>)
    {
      return QuoteIfNeeded(value);
    }
    else if constexpr (is_same_v<T, int>)
    {
      return to_string(value);
    }
    else
    {
      return FormatNumber(value);
    }
  }, param.target);
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Read a config file
//    One "name value" pair per line; blank lines and everything from a # that starts a
//    token are ignored. Unknown names, missing or extra values and values of the wrong type
//    stop the run with the file and line; a parameter set twice keeps the later value.
//##########################################################################################
void IO::ReadConfig(const string &file)
{
  ifstream input;
  OpenInput(input, file, "config file");

  map<const ConfigParam *, int> set_on_line;  //  line each parameter was last set on
  string line;
  int line_number = 0;
  while (getline(input, line))
  {
    line_number++;
    const string where = file + ":" + to_string(line_number);
    const vector<string> tokens = SplitConfigLine(line, where);
    if (tokens.empty()) { continue; }

    const string &key = tokens[0];
    const ConfigParam *param = FindParam(key);
    if (param == nullptr)
    {
      //  Suggest the closest name, if one is close enough to be a likely typo
      string closest;
      size_t closest_distance = 4;
      for (const ConfigParam &candidate : ConfigTable())
      {
        vector<string> names = candidate.aliases;
        names.push_back(candidate.name);
        for (const string &name : names)
        {
          const size_t distance = EditDistance(key, name);
          if (distance < closest_distance && distance < name.size()/2)
          {
            closest = name;
            closest_distance = distance;
          }
        }
      }
      Fatal(where + ": unknown parameter '" + key + "'"
            + (closest.empty() ? "" : " (did you mean '" + closest + "'?)"));
    }
    if (tokens.size() == 1)
    {
      Fatal(where + ": no value for " + key + " (write \"\" for an empty one)");
    }
    if (tokens.size() > 2)
    {
      Fatal(where + ": more than one value for " + key + ": '" + tokens[2]
            + "' (a comment starts with #)");
    }

    if (param->unused)
    {
      Warn(where + ": " + key + " has no effect and is ignored");
    }
    const auto previous = set_on_line.find(param);
    if (previous != set_on_line.end())
    {
      Warn(where + ": " + key + " is set again (line " + to_string(previous->second)
           + "); this value is used");
    }
    set_on_line[param] = line_number;
    param_source[param->name] = where;

    SetParam(*param, tokens[1], where);
  }
  if (input.bad())
  {
    Fatal("cannot read config file '" + file + "'");
  }
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Check the parameters' ranges and how they combine
//    Values that would crash the run, sample from a distribution that does not exist, or
//    contradict another parameter stop it here, naming the line that set the parameter.
//##########################################################################################
void IO::CheckConfig() const
{
  //  Stops the run with message, prefixed by where parameter name was set
  const auto fail = [this](const string &name, const string &message)
  {
    const auto source = param_source.find(name);
    Fatal((source == param_source.end() ? "" : source->second + ": ") + message);
  };
  //  Stops the run unless ok; requirement completes "<name> must be ..."
  const auto require = [this, &fail](bool ok, const string &name, const string &requirement)
  {
    if (ok) { return; }
    fail(name, name + " must be " + requirement + ", not " + FormatValue(*FindParam(name))
         + (param_source.count(name) ? "" : " (its default)"));
  };

  //  Tables every run reads
  require(!eos_file.empty(), "eos_file", "set");
  require(!quark_input_file.empty(), "quark_input_file", "set");

  //  Grid and events
  require(grid_max > 0, "grid_max", "positive");
  require(grid_step > 0, "grid_step", "positive");
  require(tau_0 > 0, "tau_0", "positive");
  require(first_event >= 0, "first_event", "0 or more");
  require(last_event >= first_event, "last_event", "at least first_event (" + to_string(first_event) + ")");
  require(repeat_event >= 0, "repeat_event", "0 or more");

  //  Gluons and quark pairs
  require(kappa_ > 0, "kappa", "positive");
  require(rad_ > 0, "gluon_radius", "positive");
  require(qrad_ > 0 || density_profile_type == "Greens", "quark_radius", "positive");
  //  Gluon energies are drawn by rejection under the value of 1/E^lambda at e_thresh, which
  //  is its largest value only if it does not grow with E
  require(lambda_ >= 0, "lambda", "0 or more");
  require(e_thresh > 0, "e_thresh", "positive");
  require(freezeout_thresh >= 0, "freezeout_thresh", "0 or positive");
  require(perturbative_regime >= 0, "perturbative_regime", "0 or positive");
  require(max_charge_to_energy >= 0, "max_charge_to_energy", "0 (no limit) or positive");

  //  Splitting: the momentum fraction is drawn in [alpha_min, 1 - alpha_min], the
  //  separation in [0, r_max]; the MV model takes log(1/(r*lambda_bym))
  require(alpha_s >= 0, "alpha_s", "0 or positive");
  require(alpha_min >= 0 && alpha_min < 0.5, "alpha_min", "in [0, 0.5)");
  require(r_max > 0, "r_max", "positive");
  require(dipole_model != "MV" || lambda_bym > 0, "lambda_bym", "positive with dipole_model MV");
  require(up_chem >= 0, "up_chem", "0 or positive");
  require(down_chem >= 0, "down_chem", "0 or positive");
  require(strange_chem >= 0, "strange_chem", "0 or positive");
  require(charm_chem >= 0, "charm_chem", "0 or positive");
  if (up_chem + down_chem + strange_chem + charm_chem > 1)
  {
    //  The rest, 1 minus their sum, is the probability that the gluon makes no pair
    fail("up_chem", "up_chem + down_chem + strange_chem + charm_chem must be at most 1, not "
         + FormatNumber(up_chem + down_chem + strange_chem + charm_chem));
  }

  //  Entropy to energy
  require(a_trento > 0, "a_trento", "positive");
  require(s_chop >= 0, "s_chop", "0 or positive");

  //  Green's function evolution
  //    The "Greens" quark profile is sized by the evolution time, so it needs mode 1 or 2.
  //    With greens_evolution 2 the charge Green's function Fss is itself the quark's spatial
  //    profile: on top of another profile (Kernel, Gaussian, Uniform) the charge is no longer
  //    conserved (and before greens_rad was set for those profiles, none was deposited at all).
  //    The Green's functions are evaluated at distance/(tau_hydro - tau_0): with no evolution
  //    time every point gives inf, and the point itself 0/0 = NaN in the densities.
  require(greens_evolution != 0 || density_profile_type != "Greens", "greens_evolution",
          "1 or 2 with density_profile_type Greens");
  require(greens_evolution != 2 || density_profile_type == "Greens", "density_profile_type",
          "Greens with greens_evolution 2");
  if (greens_evolution != 0)
  {
    require(!background_attractor_file.empty(), "background_attractor_file", "set with greens_evolution 1 or 2");
    require(!greens_functions_file.empty(), "greens_functions_file", "set with greens_evolution 1 or 2");
    require(c_infinity > 0, "c_infinity", "positive with greens_evolution 1 or 2");
    require(eta_over_s > 0, "eta_over_s", "positive with greens_evolution 1 or 2");
    require(tau_hydro >= tau_0, "tau_hydro", "at least tau_0 (" + FormatValue(*FindParam("tau_0")) + ")");
  }
  require(greens_evolution != 2 || tau_hydro > tau_0, "tau_hydro",
          "more than tau_0 (" + FormatValue(*FindParam("tau_0")) + ") with greens_evolution 2");
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Default constructor: every parameter at its default
//##########################################################################################
IO::IO()
{
  for (const ConfigParam &param : ConfigTable())
  {
    SetParam(param, param.default_value, "default " + param.name);
  }
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Class constructor
//    Reads in config file and initializes variables
//##########################################################################################
IO::IO(string configFile) : IO()
{
  ReadConfig(configFile);
  CheckConfig();

  //  Both are directories that file names are appended to, so "out" means "out/"
  for (string *directory : {&trento_input_dir, &output_dir})
  {
    if (!directory->empty() && directory->back() != '/')
    {
      *directory += '/';
    }
  }

  //  seed_ 0 means "seed from the clock"; the value used is written to run_parameters
  if (seed_ == 0)
  {
    seed_ = time(NULL);
  }
  get_random_number.seed(seed_);  //  Set random seed from input or timestamp

  //  Setting flag for type of charge tracked (the table allows only BSQ and UDS)
  tracked_charge = (charge_type == "UDS") ? 1 : 0;

  current_event = first_event;  //  Set current_event to first_event

  grid_points = 2*(grid_max/grid_step); //  Calculate # grid_points

  //  Calculate e_thresh using an energy correlating to a freezeout temperature
  if (freezeout_thresh != 0.0)
  {
    //  e_thresh = freezeout_energy*M_PI*qluon_radius^2*tau_0*d/eta
    //  d/eta (per unit rapidity) = 1
    e_thresh = freezeout_thresh*M_PI*pow(rad_, 2)*tau_0*1;
  }

  //  Create the output directory ("" is the working directory)
  if (!output_dir.empty())
  {
    error_code error;
    filesystem::create_directories(output_dir, error);
    if (!filesystem::is_directory(output_dir))
    {
      Fatal("cannot create output directory '" + output_dir + "'"
            + (error ? ": " + error.message() : ""));
    }
  }

  // Output all values, specified and unspecified, used by run of code
  OutputConfig(output_dir + "run_parameters" + to_string(current_event) + ".dat");
}// End of Class constructor
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Copy config file to ICCING output folder for future reference
//##########################################################################################
void IO::OutputConfig(string file_name)
{
  ofstream output(file_name);
  if (!output.is_open())
  {
    Fatal("cannot write '" + file_name + "'");
  }

  //  Every parameter that has an effect, so that the file can be read back as the config of
  //  this run; seed is the seed used, also when the config asked for 0 (the clock)
  output << "# Parameters of this ICCING run; this file is a config that repeats the run\n"
         << "# ICCING " << IccingVersion() << '\n';
  string group;
  for (const ConfigParam &param : ConfigTable())
  {
    if (param.unused) { continue; }
    if (param.group != group)
    {
      group = param.group;
      output << "\n# " << group << '\n';
    }
    output << left << setw(26) << param.name << ' ' << FormatValue(param) << '\n';
  }
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Write every parameter that has an effect with its default, as a config file
//##########################################################################################
void IO::PrintDefaults(ostream &out)
{
  const IO defaults;
  out << "# ICCING parameters at their defaults, with what each one does\n";
  string group;
  for (const ConfigParam &param : ConfigTable())
  {
    if (param.unused) { continue; }
    if (param.group != group)
    {
      group = param.group;
      out << "\n# " << group << '\n';
    }
    out << "# " << param.description;
    if (!param.aliases.empty())
    {
      out << " (also read as " << JoinValues(param.aliases) << ")";
    }
    if (!param.allowed.empty())
    {
      out << "; one of " << JoinValues(param.allowed);
    }
    out << '\n' << left << setw(26) << param.name << ' ' << defaults.FormatValue(param) << '\n';
  }
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Initialize the Event Object
//##########################################################################################
Event IO::InitializeEvent()
{
  Event event_in; //  Temp Event object used to store event specific data
  //  Set variables in event with data from configFile
  event_in.kappa_ = kappa_;
  event_in.lambda_ = lambda_;
  event_in.tau_0 = tau_0;
  event_in.e_thresh = e_thresh;
  event_in.kappa_ = kappa_;
  event_in.grid_max = grid_max;
  event_in.grid_step = grid_step;
  event_in.grid_points = grid_points;
  event_in.test_ = test_;
  event_in.greens_evolution = greens_evolution;
  event_in.up_chop = up_chop;
  event_in.down_chop = down_chop;
  event_in.strange_chop = strange_chop;
  event_in.charm_chop = charm_chop;
  event_in.perturbative_regime = perturbative_regime;
  event_in.max_charge_to_energy = max_charge_to_energy;
  event_in.output_dir = output_dir;
  event_in.eccentricity_type = eccentricity_type;

  //  Initialize input grid to 0 with dimensions grid_points + 1
  event_in.initial_energy.resize(grid_points + 1, vector<double>(grid_points + 1, 0.));

  vector<vector<vector<double>>> mom;
  mom.resize(grid_points + 1, vector<vector<double>>(grid_points + 1, vector<double>(2, 0.)));

  for (int i = 0; i < 4; i++)
  {
    event_in.density.push_back(event_in.initial_energy);
    event_in.momentum.push_back(mom);
  }

  //******************************************************************************************
  //  Define Greens Functions Used for pre hydro evolution
  //******************************************************************************************
  if (greens_evolution != 0)
  {
    event_in.tau_hydro = tau_hydro;
    event_in.eta_over_s = eta_over_s;
    event_in.omega_tilde = omega_tilde;
    event_in.w_tilde.resize(grid_points + 1, vector<double>(grid_points + 1, 0.));
    event_in.evolution = GreensFunctions(background_attractor_file, greens_functions_file, background_points, greens_functions_points, greens_functions_chuncks, c_infinity, eta_over_s, tau_hydro);
  }

  //******************************************************************************************
  //  Initialze Gluon Distribution for sampling
  // `  Using this simple mask, makes repeat calculations quick and easy since there is no
  //    need to calculate the circle multiple times.
  //******************************************************************************************
  event_in.gluon_rad = round(rad_/grid_step); //  Set radius of gluons in grid points
  //  Set size of gluon_dist grid used to sample energy from initial_energy
  event_in.gluon_dist = Mask("Uniform", event_in.gluon_rad, grid_step, tau_0);

  //******************************************************************************************
  //  Calculate Quark distribution for depositing densities
  //    This gaussian weighted mask simplifies and streamlines the deposit of quarks, since
  //    there is no need to repeat the normalization and profile calculation.
  //    This mask gets weighted by quark charges and energy for deposit in output.
  //******************************************************************************************
  if (density_profile_type != "Greens")
  {
    event_in.quark_rad = round(qrad_/grid_step); //  Set radius of quarks
    //  Set size of quark_dist grid used to create quarks
    event_in.quark_dist = Mask(density_profile_type, event_in.quark_rad, grid_step, tau_0);
  }
  else
  {
    //  Set size of quark_dist grid used to create quarks
    if (greens_evolution == 1)
    {
      event_in.quark_rad = round((tau_hydro - tau_0)/grid_step); //  Set radius of quarks
      event_in.greens_rad = round((tau_hydro - tau_0)/grid_step); //  Set radius of quarks
      
      event_in.quark_dist = Mask(density_profile_type, event_in.quark_rad, grid_step, tau_hydro);
    }
    else if (greens_evolution == 2)
    {
      event_in.quark_rad = round((1.5*(tau_hydro - tau_0))/grid_step); //  Set radius of quarks
      event_in.greens_rad = round((1.5*(tau_hydro - tau_0))/grid_step); //  Set radius of quarks
      event_in.quark_dist = Mask("Uniform", event_in.quark_rad, grid_step, tau_hydro);
    }
  }
  //  With Green's functions the quark masks are placed with greens_rad: it must be the radius
  //  the quark mask was built with, whatever the profile (it was left unset for every profile
  //  but "Greens", which shifted the quark charges by an arbitrary offset)
  event_in.greens_rad = event_in.quark_rad;

  return event_in;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Initialize the Splitter Object
//##########################################################################################
Splitter IO::InitializeSplitter()
{

  Splitter init_splitter; //  Temp Splitter object used to store splitter specific data

  //  Set variables in splitter with data from configFile
  if (charge_type == "BSQ")  { init_splitter.charge_type = 0;  }
  if (charge_type == "UDS")  { init_splitter.charge_type = 1;  }
  init_splitter.alpha_s = alpha_s;
  init_splitter.alpha_min = alpha_min;
  init_splitter.r_max = r_max;
  init_splitter.e_thresh = e_thresh;
  init_splitter.lambda_ = lambda_;
  init_splitter.grid_step = grid_step;
  init_splitter.up_chem = up_chem;
  init_splitter.down_chem = down_chem;
  init_splitter.strange_chem = strange_chem;
  init_splitter.charm_chem = charm_chem;
  init_splitter.test_ = test_;
  init_splitter.sub_test = sub_test;
  init_splitter.output_dir = output_dir;

  //  Initialization of correlator function with correct dipole_model
  init_splitter.Model_Correlator = Correlator(dipole_model, lambda_bym, alpha_s);

  if (up_chem == 0.0 && down_chem == 0.0 && strange_chem == 0.0 && charm_chem == 0.0)
  {
    //******************************************************************************************
    //  Read in quark chemistry file for use in splitting probabilities
    //    This is an interpolation function used to get the splitting probability for a given
    //    quark and q_s.
    //******************************************************************************************
    vector<double> ratio_q_s;
    vector<vector<double>> ratio_quarks(4); // 0 = up, 1 = down, 2 = strange, 3 = charm
    init_splitter.flavor_chemistry.resize(4);

    //  Each row: q_s, then the up, down, strange and charm splitting probabilities
    vector<vector<double>> table = ReadTable(quark_input_file, "quark chemistry file", 5);
    if (table.size() < 2)
    {
      Fatal("quark chemistry file '" + quark_input_file + "' needs at least 2 rows");
    }

    //  Add the q_s value and the 4 flavor probabilities of each row to their lists
    for (size_t row = 0; row < table.size(); row++)
    {
      ratio_q_s.push_back(table[row][0]);
      for (int i = 0; i < 4; i++)
      {
        ratio_quarks[i].push_back(table[row][i + 1]);
      }
    }

    //  Initialize Cubic Spline interpolators for each set of flavor with the same list of q_s
    for (int i = 0; i < 4; i++)
    {
      init_splitter.flavor_chemistry[i] = CubicSpline(ratio_q_s, ratio_quarks[i]);
    }
  }

  return init_splitter;
}
//__________________________________________________________________________________________


//__________________________________________________________________________________________
//##########################################################################################
// Initialize equation of state
//##########################################################################################
void IO::InitializeEOS()
{
  //  The first line holds the number of rows. It is only checked, never used to drive the
  //  reading: a count larger than the file used to append a bogus knot from the last value
  //  read (derv21.dat declared 1993 rows and has 1992).
  ifstream input;
  OpenInput(input, eos_file, "equation of state file");
  int length = 0;
  input >> length;
  input.close();

  //******************************************************************************************
  //  Each row: energy density, (unused), entropy density, (unused)
  //******************************************************************************************
  vector<vector<double>> table = ReadTable(eos_file, "equation of state file", 4, 1);
  if (table.size() < 3)
  {
    Fatal("equation of state file '" + eos_file + "' needs at least 3 rows");
  }
  if ((size_t)length != table.size())
  {
    Warn("equation of state file '" + eos_file + "' declares " + to_string(length)
         + " rows but contains " + to_string(table.size()) + "; using the rows present");
  }

  vector<double> energy;
  vector<double> entropy;
  for (size_t row = 0; row < table.size(); row++)
  {
    energy.push_back(table[row][0]);
    entropy.push_back(table[row][2]);
    if (row > 0 && entropy[row] <= entropy[row - 1])
    {
      Fatal("equation of state file '" + eos_file + "': entropy density (third column) must "
            "increase from row to row (data row " + to_string(row + 1) + ")");
    }
  }

  //  Initialze Cubic Spline for use in converting initial condition from entropy to energy
  eos_interped = CubicSpline(entropy, energy);
  eos_max_entropy = entropy.back();
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Convert event input to energy
//##########################################################################################
void IO::ConvertEvent(vector<vector<double>> &input, double &total)
{
  SplineSet range;
  double entropy;
  int above_table = 0;  //  Points whose entropy lies beyond the EOS table (extrapolated)
  double max_entropy = 0.0;

  //  For each point in grid convert from entropy to energy
  for (int i = 0; i < (int)input.size(); i++)
  {
    for (int j = 0; j < (int)input[i].size(); j++)
    {
      //  If point is valued, do calculation
      if (input[i][j] > 0)
      {
        //  Multiply by scaling factor, this is because Trento uses thickness Functions
        //  which are not entropy but proportional to entropy
        entropy = a_trento*input[i][j];

        //  If entropy is above specified entropy cuttoff then convert to energy,
        //  otherwise set to 0 since these points won't be seen by hydro anyway
        if (entropy > s_chop)
        {
          if (entropy > eos_max_entropy)
          {
            above_table++;
            max_entropy = max(max_entropy, entropy);
          }

          //  Find range where entropy lies in eos
          range = FindRange(eos_interped, entropy);

          //  Make conversion from entropy to energy and add to total tracker
          input[i][j] = InterpolateValue(range, entropy);
          total += input[i][j];
        }
        else
        { input[i][j] = 0;  }
      }
    }
  }

  if (above_table > 0)
  {
    Warn(to_string(above_table) + " grid points have an entropy density above the largest in "
         "the equation of state table (" + to_string(eos_max_entropy) + ", up to "
         + to_string(max_entropy) + "); their energy density is extrapolated");
  }
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Print Density Grids with filler 0s
//##########################################################################################
void IO::OutputFullDensityGrids(vector<vector<double>> &density_grid, string file_name)
{
  //  One grid row per line
  string text;
  for (int i = 0; i < (int)density_grid.size(); i++)
  {
    for (int j = 0; j < (int)density_grid[0].size(); j++)
    {
      AppendNumber(text, density_grid[i][j]);
      text += (j == (int)density_grid[0].size() - 1) ? '\n' : ' ';
    }
  }

  ofstream output(file_name);
  output << text;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Print Density Grids without filler 0s
//##########################################################################################
void IO::OutputSparseDensityGrids(vector<vector<double>> &density_grid, string file_name)
{
  //  "x y value" for every cell that is not 0
  string text;
  for (int i = 0; i < (int)density_grid.size(); i++)
  {
    for (int j = 0; j < (int)density_grid[0].size(); j++)
    {
      if (density_grid[i][j] != 0)
      {
        AppendNumber(text, -grid_max + i*grid_step);  //  x
        text += ' ';
        AppendNumber(text, -grid_max + j*grid_step);  //  y
        text += ' ';
        AppendNumber(text, density_grid[i][j]);
        text += '\n';
      }
    }
  }

  ofstream output(file_name);
  output << text;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Print Density Grids without filler 0s (Overload for output densities)
//##########################################################################################
void IO::OutputSparseDensityGrids(vector<vector<vector<double>>> &density_grid, double tot_energy, string file_name)
{
  //  "x y e rho_B rho_S rho_Q" for every cell with energy
  string text;
  for (int i = 0; i < (int)density_grid[0].size(); i++)
  {
    for (int j = 0; j < (int)density_grid[0][0].size(); j++)
    {
      if (density_grid[0][i][j] != 0)
      {
        AppendNumber(text, -grid_max + i*grid_step);  //  x
        text += ' ';
        AppendNumber(text, -grid_max + j*grid_step);  //  y
        for (int k = 0; k < 4; k++)
        {
          text += ' ';
          AppendNumber(text, density_grid[k][i][j]);
        }
        text += '\n';
      }
    }
  }

  ofstream output(file_name);
  output << current_event << " " << grid_step << " " << grid_step << " " << tot_energy << " " << -grid_max << " " << -grid_max << endl;
  output << text;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Print Eccentricities
//##########################################################################################
void IO::OutputEccentricities(double total_entropy, vector<vector<double>> eccentricities, string density_type, string file_name)
{
  //  If outputing energy eccentricities, run these commands
  if (density_type == "Energy")
  {
    ofstream output;
    output.open(file_name + ".dat", ios::app);  //  Append event to end of file

    //  Print event number and total entropy
    output << current_event << " " << total_entropy << " ";

    //  Print magnitude and angle of eccentricities
    for (int i = 0; i < (int)eccentricities.size(); i++)
    {
      output << eccentricities[i][0] << " " << eccentricities[i][1] << " " << eccentricities[i][2] << " ";
    }

    //  Output radius
    output << endl;

    output.close();
  }
  //  If outputing charge eccentricities, print negative and positive to different files
  else if (density_type == "Charge")
  {
    ofstream output_pos, output_neg;
    output_neg.open(file_name + "_neg.dat", ios::app);  //  Append event to end of file
    output_pos.open(file_name + "_pos.dat", ios::app);  //  Append event to end of file

    //  Print event number and total entropy
    output_neg << current_event << " " << total_entropy << " ";
    output_pos << current_event << " " << total_entropy << " ";

    //  Print magnitude and angle of eccentricities
    for (int i = 0; i < (int)eccentricities.size(); i++)
    {
      output_neg << eccentricities[i][0] << " " << eccentricities[i][1] << " " << eccentricities[i][2] << " ";
      output_pos << eccentricities[i][3] << " " << eccentricities[i][4] << " " << eccentricities[i][5] << " ";
    }

    output_neg << endl;
    output_pos << endl;
	  
    output_neg.close();
    output_pos.close();
  }
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Print quark counts
//##########################################################################################
void IO::OutputQuarkCounts(double total_entropy, int gluon, int up, int down, int strange, int charm, string file_name)
{
  ofstream output;
  output.open(file_name, ios::app);  //  Append event to end of file

  output << current_event << " " << total_entropy << " " << gluon << " " << up << " " << down << " " << strange << " " << charm << endl;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Print current grids
//##########################################################################################
void IO::OutputSparseCurrentGrids(vector<vector<vector<vector<double>>>> &current_grid, vector<vector<vector<double>>> &density_grid, double tot_energy, string file_name)
{
  ofstream output;
  output.open(file_name);

  output << current_event << " " << grid_step << " " << grid_step << " " << tot_energy << " " << -grid_max << " " << -grid_max << endl;

  double x, y;
  for (int i = 0; i < (int)density_grid[0].size(); i++)
  {
    for (int j = 0; j < (int)density_grid[0][0].size(); j++)
    {
      if (density_grid[0][i][j] != 0)
      {
        x = -grid_max + i*grid_step;  //  Converts grid point to physical x-value
        y = -grid_max + j*grid_step;  //  Converts grid point to physical y-value
        output << x << " " << y << " "
        << current_grid[0][i][j][0] << " " << current_grid[0][i][j][1] << " "
        << current_grid[1][i][j][0] << " " << current_grid[1][i][j][1] << " "
        << current_grid[2][i][j][0] << " " << current_grid[2][i][j][1] << " "
        << current_grid[3][i][j][0] << " " << current_grid[3][i][j][1] << endl;
      }
    }
  }

  output.close();
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Print Gluon Grids without filler 0s
//##########################################################################################
void IO::OutputSparseGluonGrids(vector<vector<vector<double>>> density_grid, int num_points, string file_name)
{
  ofstream output;
  output.open(file_name);

  double x, y, value, qs;

  for (int i = 0; i < (int)density_grid[0].size(); i++)
  {
    for (int j = 0; j < (int)density_grid[0][0].size(); j++)
    {
      if (density_grid[0][i][j] != 0)
      {
        x = -grid_max + i*grid_step;  //  Converts grid point to physical x-value
        y = -grid_max + j*grid_step;  //  Converts grid point to physical y-value
        value = density_grid[0][i][j];
        qs = density_grid[1][i][j];
	      
        output << x << " " << y << " " << value <<  " " << value/num_points << " " << qs << " " << qs/num_points << endl;
      }
    }
  }

  output.close();
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Read a sparse grid file (TRENTo ic/TA/TB output)
//    One header line, then "y x value" per line in fm: TRENTo stores its grid as
//    TR_[iy][ix] and write_sparse_file walks it row by row, writing the row (y)
//    coordinate first (it calls it xcoor) and the column (x) coordinate second, both
//    at the cell's lower corner. Positions are converted to grid indices; a point
//    outside the ICCING grid stops the run.
//##########################################################################################
vector<IO::SparsePoint> IO::ReadSparseGrid(const string &path, const string &what, int grid_size)
{
  vector<vector<double>> rows = ReadTable(path, what, 3, 1);

  vector<SparsePoint> points;
  points.reserve(rows.size());
  for (size_t row = 0; row < rows.size(); row++)
  {
    //  Take physical point and convert x and y values into grid indicies
    SparsePoint point;
    point.x = (int)round((rows[row][1] + grid_max)/grid_step);
    point.y = (int)round((rows[row][0] + grid_max)/grid_step);
    point.value = rows[row][2];

    if (point.x < 0 || point.y < 0 || point.x >= grid_size || point.y >= grid_size)
    {
      Fatal("point (x, y) = (" + to_string(rows[row][1]) + ", " + to_string(rows[row][0]) + ") in "
            + what + " '" + path + "' lies outside the ICCING grid (grid_max = "
            + to_string(grid_max) + ")");
    }
    points.push_back(point);
  }

  return points;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Read a full grid file (TRENTo ic/TA/TB output on the whole grid)
//    Returned as in the file: rows[iy][ix], one row per y (TRENTo's TR_[iy][ix]).
//##########################################################################################
vector<vector<double>> IO::ReadFullGrid(const string &path, const string &what, size_t grid_size)
{
  vector<vector<double>> rows = ReadTable(path, what, 1, 1);

  if (rows.size() > grid_size)
  {
    Fatal(what + " '" + path + "' has " + to_string(rows.size()) + " rows, more than the "
          + to_string(grid_size) + " points of the ICCING grid (grid_max = " + to_string(grid_max) + ")");
  }
  for (size_t row = 0; row < rows.size(); row++)
  {
    if (rows[row].size() > grid_size)
    {
      Fatal(what + " '" + path + "' row " + to_string(row + 1) + " has " + to_string(rows[row].size())
            + " values, more than the " + to_string(grid_size) + " points of the ICCING grid");
    }
  }

  return rows;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Read Event specific Energy densities
//    Create Event and set densities and variables
//##########################################################################################
Event IO::ReadEvent(Event event_in)
{
  const string ic_file = trento_input_dir + "ic" + to_string(current_event) + ".dat";

  // Loop input variables
  int x = 0, y = 0;
  double value, numpoints = 0;

  //******************************************************************************************
  //  Loop through file until end is reached
  //    If input_type = 0, then read in file as full grid with filler 0's, else
  //    if input_type = 1, then read in file as sparse (only valued points) format
  //******************************************************************************************
  if (input_type == 0)
  {
    vector<vector<double>> rows = ReadFullGrid(ic_file, "initial condition file",
                                               event_in.initial_energy.size());

    //  Row y of the file holds the values at y index y; column x the value at x index x
    for (y = 0; y < (int)rows.size(); y++)
    {
        for (x = 0; x < (int)rows[y].size(); x++)
        {
          value = rows[y][x];
          event_in.valued_points.push_back({x, y});

          event_in.initial_energy[x][y] = value;
          event_in.total_initial_entropy += value;
          if(value > 0) { numpoints++;  }
        }
    }
  }
  else if (input_type == 1)
  {
    vector<SparsePoint> points = ReadSparseGrid(ic_file, "initial condition file",
                                                event_in.initial_energy.size());
    for (size_t point = 0; point < points.size(); point++)
    {
        value = points[point].value;

        if (sub_test == "SmoothProfile")
        { value = 20.0; }

        x = points[point].x;
        y = points[point].y;
        event_in.valued_points.push_back({x, y});

        //  Set point in event's initial energy density grid
        event_in.initial_energy[x][y] = value;
        event_in.total_initial_entropy += value;
        numpoints++;
    }
  }
  else
  {
    Fatal("input_type must be 0 (full grid) or 1 (sparse), not " + to_string(input_type));
  }

  if (numpoints == 0)
  {
    Fatal("initial condition file '" + ic_file + "' contains no points");
  }

  event_in.total_initial_entropy = a_trento*event_in.total_initial_entropy/numpoints;
  ConvertEvent(event_in.initial_energy, event_in.total_initial_energy);

  event_in.initial_energy_backup = event_in.initial_energy;

    if (greens_evolution != 0)
    {
  //    cout << "Reading in event" << endl;
      // This is where I want to preevolve the event energy density
//      cout << "number of points " << event_in.valued_points.size() << endl;

      for (int i = 0; i < (int)event_in.valued_points.size(); i++)
      {
//        cout << "current point " << i << endl;
        int x = event_in.valued_points[i][0];
        int y = event_in.valued_points[i][1];
        double evolved_energy = 0, wtilde = 0;
//        cout << "x " << x << " y " << y << endl;
//        cout << "energy " << tau_0*event_in.initial_energy[x][y] << " tau_hydro " << tau_hydro << " eta_over_s " << eta_over_s << endl;
  //      event_in.evolution.GetValues(tau_0*event_in.initial_energy[x][y], tau_hydro, eta_over_s, evolved_energy, wtilde);
        event_in.evolution.GetValues(tau_0*event_in.initial_energy[x][y], tau_hydro, eta_over_s, evolved_energy, wtilde);
//      cout << "evolved_energy " << evolved_energy << " wtilde " << wtilde << endl;
        event_in.density[0][x][y] = evolved_energy;
        event_in.w_tilde[x][y] = wtilde;
//        cout << "Evolved energy " << event_in.density[0][x][y] << " Original energy " << tau_0*event_in.initial_energy[x][y] << " w_tilde " << event_in.w_tilde[x][y] << endl;
      //  exit(0);
      }

      event_in.final_energy_backup = event_in.density[0];
//      cout << "Finished evolving event" << endl;
    }

  //******************************************************************************************
  //  If method requires T_a energy density, read it into event
  //******************************************************************************************
  if (t_a == 1)
  {
    const string ta_file = trento_input_dir + "TA" + to_string(current_event) + ".dat";
    //  Initialize t_a grid to 0 with dimensions grid_points + 1
    event_in.t_a.resize(grid_points + 1, vector<double>(grid_points + 1, 0));

    //  Loop through file until end is reached
    if (input_type == 0)
    {
      vector<vector<double>> rows = ReadFullGrid(ta_file, "T_A file", event_in.t_a.size());
      for (size_t row = 0; row < rows.size(); row++)
      {
          for (size_t column = 0; column < rows[row].size(); column++)
          {
            event_in.t_a[column][row] = rows[row][column];  //  rows are y, columns x
          }
      }
    }
    else if (input_type == 1)
    {
      vector<SparsePoint> points = ReadSparseGrid(ta_file, "T_A file", event_in.t_a.size());
      for (size_t point = 0; point < points.size(); point++)
      {
          //  Set point in event's T_A grid
          event_in.t_a[points[point].x][points[point].y] = points[point].value;
      }
    }
  }

  //******************************************************************************************
  //  If method requires T_b energy density, read it into event
  //******************************************************************************************
  if (t_b == 1)
  {
    const string tb_file = trento_input_dir + "TB" + to_string(current_event) + ".dat";
    //  Initialize t_b grid to 0 with dimensions grid_points + 1
    event_in.t_b.resize(grid_points + 1, vector<double>(grid_points + 1, 0));

    //  Loop through file until end is reached
    if (input_type == 0)
    {
      vector<vector<double>> rows = ReadFullGrid(tb_file, "T_B file", event_in.t_b.size());
      for (size_t row = 0; row < rows.size(); row++)
      {
          for (size_t column = 0; column < rows[row].size(); column++)
          {
            event_in.t_b[column][row] = rows[row][column];  //  rows are y, columns x
          }
      }
    }
    else if (input_type == 1)
    {
      vector<SparsePoint> points = ReadSparseGrid(tb_file, "T_B file", event_in.t_b.size());
      for (size_t point = 0; point < points.size(); point++)
      {
        //  Set point in event's T_B grid
        event_in.t_b[points[point].x][points[point].y] = points[point].value;
      }
    }
  }

  return event_in;  //  Return event with data
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Write Energy densities, eccentricities, and configFile
//    Needs to be updated as code is being written
//##########################################################################################
void IO::WriteEvent(Event event)
{

  string event_number;

  if (repeat_event > 0)
  { event_number = to_string(current_event) + "_" + to_string(rep_event); }
  else
  { event_number = to_string(current_event); }

  //******************************************************************************************
  //  Output Full Density Grids
  //******************************************************************************************
  if (output_type == 0)
  {
    OutputFullDensityGrids(event.density[0], output_dir + "energy_density_" + event_number + ".dat");
    OutputFullDensityGrids(event.density[1], output_dir + "baryon_density_" + event_number + ".dat");
    OutputFullDensityGrids(event.density[2], output_dir + "strange_density_" + event_number + ".dat");
    OutputFullDensityGrids(event.density[3], output_dir + "charge_density_" + event_number + ".dat");

    if (t_a == 1)  //  Output T_a if flag is true
    {
      OutputFullDensityGrids(event.t_a, output_dir + "ta" + event_number + ".dat");
    }
    if (t_b == 1)  //  Output T_b if flag is true
    {
      OutputFullDensityGrids(event.t_b, output_dir + "tb" + event_number + ".dat");
    }
  }
  //******************************************************************************************
  //  Output Sparse Density Grids
  //******************************************************************************************
  else if (output_type == 1)
  {
    OutputSparseDensityGrids(event.initial_energy_backup, output_dir + "ic_converted" + event_number + ".dat");

    OutputSparseDensityGrids(event.density, event.total_energy, output_dir + "densities" + event_number + ".dat");

    if (t_a == 1)  //  Output T_a if flag is true
    {
      OutputSparseDensityGrids(event.t_a, output_dir + "ta" + event_number + ".dat");
    }
    if (t_b == 1)  //  Output T_b if flag is true
    {
      OutputSparseDensityGrids(event.t_b, output_dir + "tb" + event_number + ".dat");
    }
  }

//  if (greens_evolution == 1)
//  {
//    OutputSparseCurrentGrids(event.momentum, event.density, event.total_energy, output_dir + "currents" + event_number + ".dat");
//  }

  if (test_ == "AllGlue")
  {
      OutputSparseGluonGrids(event.GetAllGlue(), event.GetMaskPoints(), output_dir + "all_gluons" + event_number + ".dat");
//      OutputSparseGluonGrids(event.GetAllQs(), event.GetMaskPoints(), output_dir + "all_qs" + event_number + ".dat");
  }
//  cout << "testing eccentricities " << event.initial_eccentricities[0][0] << " " << event.initial_eccentricities[0][1] << " " << event.initial_eccentricities[0][2] << endl;
  OutputEccentricities(event.total_initial_entropy, event.initial_eccentricities, "Energy", output_dir + "initial_eccentricities");
  if (test_ != "ConvertEvent")
  {
      OutputEccentricities(event.total_initial_entropy, event.eccentricities[0], "Energy", output_dir + "energy_eccentricities");
      OutputEccentricities(event.total_initial_entropy, event.eccentricities[1], "Charge", output_dir + "baryon_eccentricities");
      OutputEccentricities(event.total_initial_entropy, event.eccentricities[2], "Charge", output_dir + "strange_eccentricities");
      OutputEccentricities(event.total_initial_entropy, event.eccentricities[3], "Charge", output_dir + "charge_eccentricities");
      OutputQuarkCounts(event.total_initial_entropy, event.number_gluon, event.number_up, event.number_down, event.number_strange, event.number_charm, output_dir + "quark_counts.dat");

      OutputEccentricities(event.total_initial_entropy, event.estimator_integrals[0], "Energy", output_dir + "baryon_estimator_integrals");
      OutputEccentricities(event.total_initial_entropy, event.estimator_integrals[1], "Energy", output_dir + "strange_estimator_integrals");
      OutputEccentricities(event.total_initial_entropy, event.estimator_integrals[2], "Energy", output_dir + "charge_estimator_integrals");
  }

  //  Used for tracking which event has been processed
  if (rep_event < repeat_event)
  {
    rep_event++;
  }
  else
  {
    rep_event = 0;
    current_event++;
  }
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Return true if on last event
//##########################################################################################
bool IO::LastEvent()
{
  if (current_event > last_event)
  { return true;  }
  else
  { return false; }
}
//__________________________________________________________________________________________
