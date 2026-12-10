#include "io.h"
#include "error.h"

#include <filesystem>
#include <sstream>
#include <system_error>

//__________________________________________________________________________________________
//##########################################################################################
//  Read the value of config parameter key from input into target
//    The whole whitespace-separated token must parse as the parameter's type, so that
//    "0.3x" for a double or "1.5" for an integer is an error instead of being split.
//##########################################################################################
template <typename T>
static void ReadValue(istream &input, T &target, const string &key, const string &file)
{
  string token;
  if (!(input >> token))
  {
    Fatal("missing value for parameter '" + key + "' in config file '" + file + "'");
  }

  istringstream parse(token);
  T value;
  if (!(parse >> value) || !(parse >> ws).eof())
  {
    Fatal("invalid value '" + token + "' for parameter '" + key + "' in config file '"
          + file + "'");
  }
  target = value;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Class constructor
//    Reads in config file and initializes variables
//##########################################################################################
IO::IO(string configFile)
{
  Initialize(); // Initialze config params and map for reading in config params

  //  config input stream
  ifstream input;
  OpenInput(input, configFile, "config file");

  string var_type;  //  Used to record parameter type read from file
  //******************************************************************************************
  //  Loop through config file
  //******************************************************************************************
  while (input >> var_type)  //  Read parameter type
	{
    //  Look the parameter up without inserting it: operator[] would add unknown keys with
    //  the first enum value and silently read their value into trento_input_dir
    map<string, ConfigParams>::const_iterator param = mapConfigParams.find(var_type);
    if (param == mapConfigParams.end())
    {
      Fatal("unknown parameter '" + var_type + "' in config file '" + configFile + "'");
    }

    //  Switch through the possible parameter types
    //  uses var_type as key to map then reads value to class variable
    switch(param->second)
    {
      //  case ConfigParam (Does var_type map to ConfigParam?)
      //  ReadValue(input, input_var, ...) (Read in value of var_type, checked)
      //  break; (Stop checking switch and move on)
      case trentoinputdir: ReadValue(input, trento_input_dir, var_type, configFile); break;
      case quarkinputfile: ReadValue(input, quark_input_file, var_type, configFile); break;
      case eosfile: ReadValue(input, eos_file, var_type, configFile); break;
      case backgroundattractorfile: ReadValue(input, background_attractor_file, var_type, configFile); break;
      case greensfunctionsfile: ReadValue(input, greens_functions_file, var_type, configFile); break;
      case outputdir:  ReadValue(input, output_dir, var_type, configFile); break;
      case inputtype: ReadValue(input, input_type, var_type, configFile); break;
      case outputtype:  ReadValue(input, output_type, var_type, configFile); break;
      case seed: ReadValue(input, seed_, var_type, configFile); break;

      case test: ReadValue(input, test_, var_type, configFile); break;
      case subtest: ReadValue(input, sub_test, var_type, configFile); break;
      case densityprofiletype: ReadValue(input, density_profile_type, var_type, configFile); break;
      case greensevolution: ReadValue(input, greens_evolution, var_type, configFile); break;

      case eventlabel: ReadValue(input, event_label, var_type, configFile); break;
      case firstevent: ReadValue(input, first_event, var_type, configFile); break;
      case lastevent: ReadValue(input, last_event, var_type, configFile); break;
      case repeatevent: ReadValue(input, repeat_event, var_type, configFile); break;
      case ta:  ReadValue(input, t_a, var_type, configFile); break;
      case tb:  ReadValue(input, t_b, var_type, configFile); break;

      case kappa:  ReadValue(input, kappa_, var_type, configFile); break;
      case rad:  ReadValue(input, rad_, var_type, configFile); break;
      case qrad:  ReadValue(input, qrad_, var_type, configFile); break;
      case lambda:  ReadValue(input, lambda_, var_type, configFile); break;
      case perturbativeregime: ReadValue(input, perturbative_regime, var_type, configFile); break;
      case maxchargetoenergy: ReadValue(input, max_charge_to_energy, var_type, configFile); break;

      case dipolemodel:  ReadValue(input, dipole_model, var_type, configFile); break;
      case alphas:  ReadValue(input, alpha_s, var_type, configFile); break;
      case alphamin:  ReadValue(input, alpha_min, var_type, configFile); break;
      case rmax:  ReadValue(input, r_max, var_type, configFile); break;
      case lambdabym: ReadValue(input, lambda_bym, var_type, configFile); break;
      case upchem:  ReadValue(input, up_chem, var_type, configFile); break;
      case downchem:  ReadValue(input, down_chem, var_type, configFile); break;
      case strangechem:  ReadValue(input, strange_chem, var_type, configFile); break;
      case charmchem:  ReadValue(input, charm_chem, var_type, configFile); break;

      case atrento:  ReadValue(input, a_trento, var_type, configFile); break;
      case schop:  ReadValue(input, s_chop, var_type, configFile); break;
      case upchop:  ReadValue(input, up_chop, var_type, configFile); break;
      case downchop:  ReadValue(input, down_chop, var_type, configFile); break;
      case strangechop:  ReadValue(input, strange_chop, var_type, configFile); break;
      case charmchop:  ReadValue(input, charm_chop, var_type, configFile); break;

      case backgroundpoints: ReadValue(input, background_points, var_type, configFile); break;
      case greensfunctionspoints: ReadValue(input, greens_functions_points, var_type, configFile); break;
      case greensfunctionschuncks: ReadValue(input, greens_functions_chuncks, var_type, configFile); break;
      case cinfinity: ReadValue(input, c_infinity, var_type, configFile); break;
      case etaovers: ReadValue(input, eta_over_s, var_type, configFile); break;
      case omegatilde: ReadValue(input, omega_tilde, var_type, configFile); break;
      case tauhydro: ReadValue(input, tau_hydro, var_type, configFile); break;

      case gridmax: ReadValue(input, grid_max, var_type, configFile); break;
      case gridstep:  ReadValue(input, grid_step, var_type, configFile); break;
      case tau0:  ReadValue(input, tau_0, var_type, configFile); break;
      case ethresh:  ReadValue(input, e_thresh, var_type, configFile); break;
      case freezeoutthresh:  ReadValue(input, freezeout_thresh, var_type, configFile); break;
      case chargetype:  ReadValue(input, charge_type, var_type, configFile); break;
      case eccentricitytype:  ReadValue(input, eccentricity_type, var_type, configFile); break;

      //  Every key in mapConfigParams needs a case above
      default: Fatal("parameter '" + var_type + "' is recognised but not handled"); break;

      //#CONFIGPARAM
    }// End of switch
  }// End of while loop

  //  seed_ 0 means "seed from the clock"; the value used is written to run_parameters
  if (seed_ == 0)
  {
    seed_ = time(NULL);
  }
  get_random_number.seed(seed_);  //  Set random seed from input or timestamp

  //  Green's function evolution: 0 off, 1 background evolution only, 2 with Green's functions
  if (greens_evolution < 0 || greens_evolution > 2)
  {
    Fatal("greens_evolution must be 0, 1 or 2, not " + to_string(greens_evolution));
  }
  //  The Green's functions are evaluated at distance/(tau_hydro - tau_0): with no evolution
  //  time every point gives inf, and the point itself 0/0 = NaN in the densities
  //  The "Greens" quark profile is sized by the evolution time, so it needs mode 1 or 2
  if (density_profile_type == "Greens" && greens_evolution == 0)
  {
    Fatal("density_profile_type Greens needs greens_evolution 1 or 2");
  }
  //  With greens_evolution 2 the charge Green's function Fss is itself the quark's spatial
  //  profile: on top of another profile (Kernel, Gaussian, Uniform) the charge is no longer
  //  conserved (and before greens_rad was set for those profiles, none was deposited at all)
  if (greens_evolution == 2 && density_profile_type != "Greens")
  {
    Fatal("greens_evolution 2 needs density_profile_type Greens, not " + density_profile_type);
  }
  if (greens_evolution == 2 && !(tau_hydro > tau_0))
  {
    Fatal("greens_evolution 2 needs tau_hydro > tau_0 (tau_0 = " + to_string(tau_0)
          + ", tau_hydro = " + to_string(tau_hydro) + ")");
  }
  //  t_a only switches reading and writing T_A; T_B is always needed, because the
  //  saturation scale of every gluon is computed from it (Event::GetGlue)
  if (t_a != 0 && t_a != 1)
  {
    Fatal("t_a must be 0 or 1, not " + to_string(t_a));
  }
  if (t_b != 1)
  {
    Fatal("t_b must be 1: the saturation scale Q_s is computed from T_B, so the T_B file is always read");
  }
  if (max_charge_to_energy < 0)
  {
    Fatal("max_charge_to_energy must be 0 (no limit) or positive, not " + to_string(max_charge_to_energy));
  }

  //  Setting flag for type of charge tracked
  if(charge_type == "BSQ") {  tracked_charge = 0; }
  else if (charge_type == "UDS") {  tracked_charge = 1; }

  current_event = first_event;  //  Set current_event to first_event

  grid_points = 2*(grid_max/grid_step); //  Calculate # grid_points

  //  Calculate e_thresh using an energy correlating to a freezeout temperature
  if (freezeout_thresh != 0.0)
  {
    //  e_thresh = freezeout_energy*M_PI*qluon_radius^2*tau_0*d/eta
    //  d/eta (per unit rapidity) = 1
    e_thresh = freezeout_thresh*M_PI*pow(rad_, 2)*tau_0*1;
  }

  //  Output file names are output_dir + name, so the directory to create is the parent of
  //  output_dir + name: "out/" gives "out", and a prefix such as "out/run1_" also gives "out"
  const filesystem::path output_parent = filesystem::path(output_dir + "x").parent_path();
  if (!output_parent.empty())
  {
    error_code error;
    filesystem::create_directories(output_parent, error);
    if (!filesystem::is_directory(output_parent))
    {
      Fatal("cannot create output directory '" + output_parent.string() + "'"
            + (error ? ": " + error.message() : ""));
    }
  }

  // Output all values, specified and unspecified, used by run of code
  OutputConfig(output_dir + "run_parameters" + to_string(current_event) + ".dat");
}// End of Class constructor
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Class Destructor
//##########################################################################################
IO::~IO()
{

}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  IO Copy Function
//##########################################################################################
void IO::CopyIO(const IO &e)
{
  trento_input_dir = e.trento_input_dir;
  quark_input_file = e.quark_input_file;
  eos_file = e.eos_file;
  background_attractor_file = e.background_attractor_file;
  greens_functions_file = e.greens_functions_file;
  output_dir = e.output_dir;
  input_type = e.input_type;
  output_type = e.output_type;
  seed_ = e.seed_;

  test_ = e.test_;
  sub_test = e.sub_test;
  density_profile_type = e.density_profile_type;
  greens_evolution = e.greens_evolution;

  event_label = e.event_label;
  first_event = e.first_event;
  last_event = e.last_event;
  repeat_event = e.repeat_event;
  t_a = e.t_a;
  t_b = e.t_b;

  kappa_ = e.kappa_;
  rad_ = e.rad_;
  qrad_ = e.qrad_;
  lambda_ = e.lambda_;
  perturbative_regime = e.perturbative_regime;
  max_charge_to_energy = e.max_charge_to_energy;

  dipole_model = e.dipole_model;
  alpha_s = e.alpha_s;
  alpha_min = e.alpha_min;
  r_max = e.r_max;
  lambda_bym = e.lambda_bym;
  up_chem = e.up_chem;
  down_chem = e.down_chem;
  strange_chem = e.strange_chem;
  charm_chem = e.charm_chem;

  a_trento = e.a_trento;
  s_chop = e.s_chop;
  up_chop = e.up_chop;
  down_chop = e.down_chop;
  strange_chop = e.strange_chop;
  charm_chop = e.charm_chop;

  background_points = e.background_points;
  greens_functions_points = e.greens_functions_points;
  greens_functions_chuncks = e.greens_functions_chuncks;
  c_infinity = e.c_infinity;
  eta_over_s = e.eta_over_s;
  omega_tilde = e.omega_tilde;
  tau_hydro = e.tau_hydro;

  grid_max = e.grid_max;
  grid_step = e.grid_step;
  tau_0 = e.tau_0;
  e_thresh = e.e_thresh;
  freezeout_thresh = e.freezeout_thresh;
  charge_type = e.charge_type;
  eccentricity_type = e.eccentricity_type;
  //#CONFIGPARAM

  tracked_charge = e.tracked_charge;
  current_event = e.current_event;
  grid_points = e.grid_points;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Implicit Copy
//##########################################################################################
IO::IO(const IO &original)
{
  CopyIO(original);
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Overide operator=
//##########################################################################################
IO& IO::operator= (const IO& original)
{
	CopyIO(original);
	return *this;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Initialze variables and map
//##########################################################################################
void IO::Initialize()
{
  //******************************************************************************************
  //  Set variables to default values
  //******************************************************************************************
  trento_input_dir = "";
  quark_input_file = "";
  eos_file = "";
  background_attractor_file = "";
  greens_functions_file = "";
  output_dir = "";
  input_type = 1;
  output_type = 1;
  seed_ = 0;

  test_ = "";
  sub_test = "";
  density_profile_type = "Gaussian";
  greens_evolution = 0;

  event_label = "";
  first_event = 0;
  last_event = 0;
  repeat_event = 0;
  t_a = 0;
  t_b = 1;

  kappa_ = 1.0;
  rad_ = 0.5;
  qrad_ = 0.5;
  lambda_ = 1.0;
  perturbative_regime = 1.0;
  max_charge_to_energy = 1.0;  //  1/GeV; 0 switches the limit off

  dipole_model = "";
  alpha_s = 0.3;
  alpha_min = 0.01;
  r_max = 1.0;
  lambda_bym = 0.0;
  up_chem = 0.0;
  down_chem = 0.0;
  strange_chem = 0.0;
  charm_chem = 0.0;

  a_trento = 119.0;
  s_chop = 10.0E-20;
  up_chop = 0.0;
  down_chop = 0.0;
  strange_chop = 0.0;
  charm_chop = 0.0;

  background_points = 0;
  greens_functions_points = 0;
  greens_functions_chuncks = 0;
  c_infinity = 0.0;
  eta_over_s = 0.0;
  omega_tilde = -1.0;
  tau_hydro = 0.0;

  grid_max = 12.0;
  grid_step = 0.06;
  tau_0 = 0.6;
  e_thresh = 0.25;
  freezeout_thresh = 0.0;
  charge_type = "BSQ";
  eccentricity_type = "COM";
  //#CONFIGPARAM

  tracked_charge = 0;
  rep_event = 0;
  current_event = 0;
  grid_points = 0;

  //******************************************************************************************
  //  Initialze map for reading in config file
  //******************************************************************************************
  mapConfigParams["trento_input_dir"] = trentoinputdir;
  mapConfigParams["quark_input_file"] = quarkinputfile;
  mapConfigParams["eos_file"] = eosfile;
  mapConfigParams["background_attractor_file"] = backgroundattractorfile;
  mapConfigParams["greens_functions_file"] = greensfunctionsfile;
  mapConfigParams["output_dir"] = outputdir;
  mapConfigParams["input_type"] = inputtype;
  mapConfigParams["output_type"] = outputtype;
  mapConfigParams["seed_"] = seed;

  mapConfigParams["test_"] = test;
  mapConfigParams["sub_test"] = subtest;
  mapConfigParams["density_profile_type"] = densityprofiletype;
  mapConfigParams["greens_evolution"] = greensevolution;

  mapConfigParams["event_label"] = eventlabel;
  mapConfigParams["first_event"] = firstevent;
  mapConfigParams["last_event"] = lastevent;
  mapConfigParams["repeat_event"] = repeatevent;
  mapConfigParams["t_a"] = ta;
  mapConfigParams["t_b"] = tb;

  mapConfigParams["kappa_"] = kappa;
  mapConfigParams["rad_"] = rad;
  mapConfigParams["qrad_"] = qrad;
  mapConfigParams["lambda_"] = lambda;
  mapConfigParams["perturbative_regime"] = perturbativeregime;
  mapConfigParams["max_charge_to_energy"] = maxchargetoenergy;

  mapConfigParams["dipole_model"] = dipolemodel;
  mapConfigParams["alpha_s"] = alphas;
  mapConfigParams["alpha_min"] = alphamin;
  mapConfigParams["r_max"] = rmax;
  mapConfigParams["lambda_bym"] = lambdabym;
  mapConfigParams["up_chem"] = upchem;
  mapConfigParams["down_chem"] = downchem;
  mapConfigParams["strange_chem"] = strangechem;
  mapConfigParams["charm_chem"] = charmchem;

  mapConfigParams["a_trento"] = atrento;
  mapConfigParams["s_chop"] = schop;
  mapConfigParams["up_chop"] = upchop;
  mapConfigParams["down_chop"] = downchop;
  mapConfigParams["strange_chop"] = strangechop;
  mapConfigParams["charm_chop"] = charmchop;

  mapConfigParams["background_points"] = backgroundpoints;
  mapConfigParams["greens_functions_points"] = greensfunctionspoints;
  mapConfigParams["greens_functions_chuncks"] = greensfunctionschuncks;
  mapConfigParams["c_infinity"] = cinfinity;
  mapConfigParams["eta_over_s"] = etaovers;
  mapConfigParams["omega_tilde"] = omegatilde;
  mapConfigParams["tau_hydro"] = tauhydro;

  mapConfigParams["grid_max"] = gridmax;
  mapConfigParams["grid_step"] = gridstep;
  mapConfigParams["tau_0"] = tau0;
  mapConfigParams["e_thresh"] = ethresh;
  mapConfigParams["freezeout_thresh"] = freezeoutthresh;
  mapConfigParams["charge_type"] = chargetype;
  mapConfigParams["eccentricity_type"] = eccentricitytype;
  //#CONFIGPARAM
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Copy config file to ICCING output folder for future reference
//##########################################################################################
void IO::OutputConfig(string file_name)
{
  ofstream output;
  output.open(file_name);

  output
    << "trento_input_dir " << trento_input_dir
    << "\noutput_dir " << output_dir
    << "\ninput_type " << input_type
    << "\noutput_type " << output_type
    << "\nseed_ " << seed_
    << "\ntest_ " << test_
    << "\nsub_test " << sub_test
    << "\ndensity_profile_type " << density_profile_type
    << "\ngreens_evolution " << greens_evolution;

  output
    << "\n\nevent_label " << event_label
    << "\nfirst_event " << first_event
    << "\nlast_event " << last_event
    << "\nrepeat_event " << repeat_event
    << "\nt_a " << t_a
    << "\nt_b " << t_b;

  output
    << "\n\nkappa_ " << kappa_
    << "\nrad_ " << rad_
    << "\nqrad_ " << qrad_
    << "\nlambda_ " << lambda_
    << "\nperturbative_regime " << perturbative_regime
    << "\nmax_charge_to_energy " << max_charge_to_energy;

  output
    << "\n\ndipole_model " << dipole_model
    << "\nalpha_s " << alpha_s
    << "\nalpha_min " << alpha_min
    << "\nr_max " << r_max
    << "\nlambda_bym " << lambda_bym
    << "\nup_chem " << up_chem
    << "\ndown_chem " << down_chem
    << "\nstrange_chem " << strange_chem
    << "\ncharm_chem " << charm_chem;

  output
    << "\n\na_trento " << a_trento
    << "\ns_chop " << s_chop
    << "\nup_chop " << up_chop
    << "\ndown_chop " << down_chop
    << "\nstrange_chop " << strange_chop
    << "\ncharm_chop " << charm_chop;

    output
      << "\n\nbackground_attractor_file " << background_attractor_file
      << "\ngreens_functions_file " << greens_functions_file
      << "\nbackground_points " << background_points
      << "\ngreens_functions_points " << greens_functions_points
      << "\ngreens_functions_chuncks " << greens_functions_chuncks
      << "\nc_infinity " << c_infinity
      << "\neta_over_s " << eta_over_s
      << "\nomega_tilde " << omega_tilde
      << "\ntau_hydro " << tau_hydro;

  output
    << "\ngrid_max " << grid_max
    << "\ngrid_step " << grid_step
    << "\ntau_0 " << tau_0
    << "\ne_thresh " << e_thresh
    << "\nfreezeout_thresh " << freezeout_thresh
    << "\neccentricity_type " << eccentricity_type
    << "\ncharge_type " << charge_type;
    //#CONFIGPARAM

    output.close();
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
  for (int i = 0; i < input.size(); i++)
  {
    for (int j = 0; j < input[i].size(); j++)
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
  //  Output file stream
  ofstream output;
  output.open(file_name);

  //******************************************************************************************
  //  Loop through density grids
  //******************************************************************************************
  for (int i = 0; i < density_grid.size(); i++)
  {
    for (int j = 0; j < density_grid[0].size(); j++)
    {

      output << density_grid[i][j];  //  Output value at grid point to file

      //  Test to see if at end of row
      if (j == density_grid[0].size() - 1)
      { output << endl;  }  //  If at end of row, go to next row
      else
      { output << " "; }  //  If not at end of row, add space
    }
  }

  output.close();
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Print Density Grids without filler 0s
//##########################################################################################
void IO::OutputSparseDensityGrids(vector<vector<double>> &density_grid, string file_name)
{
  ofstream output;
  output.open(file_name);

  double x, y, value;

  for (int i = 0; i < density_grid.size(); i++)
  {
    for (int j = 0; j < density_grid[0].size(); j++)
    {
      if (density_grid[i][j] != 0)
      {
        x = -grid_max + i*grid_step;  //  Converts grid point to physical x-value
        y = -grid_max + j*grid_step;  //  Converts grid point to physical y-value
        value = density_grid[i][j];
        output << x << " " << y << " " << value << endl;
      }
    }
  }

  output.close();
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
// Print Density Grids without filler 0s (Overload for output densities)
//##########################################################################################
void IO::OutputSparseDensityGrids(vector<vector<vector<double>>> &density_grid, double tot_energy, string file_name)
{
  ofstream output;
  output.open(file_name);

  output << current_event << " " << grid_step << " " << grid_step << " " << tot_energy << " " << -grid_max << " " << -grid_max << endl;

  double x, y;
  for (int i = 0; i < density_grid[0].size(); i++)
  {
    for (int j = 0; j < density_grid[0][0].size(); j++)
    {
      if (density_grid[0][i][j] != 0)
      {
        x = -grid_max + i*grid_step;  //  Converts grid point to physical x-value
        y = -grid_max + j*grid_step;  //  Converts grid point to physical y-value
        output << x << " " << y << " "
        << density_grid[0][i][j] << " "
        << density_grid[1][i][j] << " "
        << density_grid[2][i][j] << " "
        << density_grid[3][i][j] << endl;
      }
    }
  }

  output.close();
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
    for (int i = 0; i < eccentricities.size(); i++)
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
    for (int i = 0; i < eccentricities.size(); i++)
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
  for (int i = 0; i < density_grid[0].size(); i++)
  {
    for (int j = 0; j < density_grid[0][0].size(); j++)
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

  for (int i = 0; i < density_grid[0].size(); i++)
  {
    for (int j = 0; j < density_grid[0][0].size(); j++)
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
          event_in.valued_points.push_back({{x},{y}});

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
        event_in.valued_points.push_back({{x},{y}});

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

      for (int i = 0; i < event_in.valued_points.size(); i++)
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
