#ifndef IO_H
#define IO_H
//__________________________________________________________________________________________
//##########################################################################################
//  C++ Libraries
//##########################################################################################
#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <vector>
#include <map>
#include <random>
#include <ctime>
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  ICCING Header Files
//##########################################################################################
#include "event.h"
#include "ecc.h"
#include "splitting.h"
#include "functions.h"
#include "correlation.h"
#include "greenfunction.h"
#include "mask.h"
//__________________________________________________________________________________________

using namespace std;
extern mt19937_64 get_random_number;

class IO
{
private:
//__________________________________________________________________________________________
//##########################################################################################
//  Configuration Parameters
//##########################################################################################
//    TO ADD CONFIG PARAMETER SEARCH THIS TAG: #CONFIGPARAM
  enum ConfigParams
  {
    //  Equivalent to a data type with values that can be those inside
    //  ConfigParams is used to identify parameters from config file
    trentoinputdir,
    quarkinputfile,
    eosfile,
    backgroundattractorfile,
    greensfunctionsfile,
    outputdir,
    inputtype,
    outputtype,
    seed,

    test,
    subtest,
    densityprofiletype,
    greensevolution,

    eventlabel,
    firstevent,
    lastevent,
    repeatevent,
    ta,
    tb,

    kappa,
    rad,
    qrad,
    lambda,
    perturbativeregime,
    maxchargetoenergy,

    dipolemodel,
    alphas,
    alphamin,
    rmax,
    lambdabym,
    upchem,
    downchem,
    strangechem,
    charmchem,

    atrento,
    schop,
    upchop,
    downchop,
    strangechop,
    charmchop,

    gridmax,
    gridstep,
    tau0,
    ethresh,
    freezeoutthresh,
    chargetype,
    eccentricitytype,

    backgroundpoints,
    greensfunctionspoints,
    greensfunctionschuncks,
    cinfinity,
    etaovers,
    omegatilde,
    tauhydro
    //#CONFIGPARAM
  };

  //  Maps values of ConfigParams to keyword strings used in config file
  map<string, ConfigParams> mapConfigParams;

  //  File variables
  string trento_input_dir;
  string quark_input_file;
  string eos_file;
  string background_attractor_file;
  string greens_functions_file;
  string output_dir;
  int input_type; //  Type of input: 0 = Full Density Grid, 1 = Sparse Density Grid
  int output_type;  // Type of output: 0 = Full Density Grids, 1 = Sparse Density Grids
  int seed_;

  string test_;
  string sub_test;
  string density_profile_type;
  int greens_evolution;

  //******************************************************************************************
  //  Internal Config parameters
  //******************************************************************************************
  string event_label;
  int first_event;  //  First event to be read i.e. 0
  int last_event; //  Last event to be read
  int repeat_event; // How many times to repeat event
  int t_a; // Is T_a read in
  int t_b; // Is T_b read in

  //******************************************************************************************
  //  Event Config parameters
  //******************************************************************************************
  double kappa_; //  Used for Qs grid
  double rad_;
  double qrad_;
  double lambda_;
  double perturbative_regime;
  double max_charge_to_energy;  //  largest |rho_X|/e (1/GeV) a quark pair may leave in a cell; 0 = no limit

  //******************************************************************************************
  //  Splitter Config parameters
  //******************************************************************************************
  string dipole_model;  //  Future Update
  double alpha_s;
  double alpha_min;
  double r_max;
  double lambda_bym;
  double up_chem;
  double down_chem;
  double strange_chem;
  double charm_chem;

  //******************************************************************************************
  //  EOS Config parameters
  //******************************************************************************************
  double a_trento;
  double s_chop;
  double up_chop;
  double down_chop;
  double strange_chop;
  double charm_chop;
  vector<SplineSet> eos_interped;
  double eos_max_entropy = 0.0;  //  Largest entropy density in the EOS table

  //******************************************************************************************
  //  Greens Functions Config parameters
  //******************************************************************************************
  int background_points;
  int greens_functions_points;
  int greens_functions_chuncks;
  double c_infinity;
  double eta_over_s;
  double omega_tilde;
  double tau_hydro;

  //******************************************************************************************
  //  Multiple Use Config parameters
  //******************************************************************************************
  double grid_max;
  double grid_step;
  double tau_0; //  EOS, Event, Splitting
  double e_thresh; // Splitting and event
  double freezeout_thresh;
  string charge_type; //  Flag for tracking BSQ or UDS charges
  string eccentricity_type;

  int tracked_charge;
  int current_event;  //  Tracks what event is being handled
  int rep_event;  // Tracks which repetition of event the code is on
  int grid_points;  // This is calculated to be 2*(grid_max/grid_step)
  //#CONFIGPARAM
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Internal Functions
//##########################################################################################
  //  Initializes map used to read config file
  void Initialize();

  //  Copy function for IO class, called by operator= and implicit copy functions
	void CopyIO(const IO &e);

  // Convert event input to energy
  void ConvertEvent(vector<vector<double>> &input, double &total);

  //  One point of a sparse grid file, with its position converted to grid indices
  struct SparsePoint
  {
    int x;
    int y;
    double value;
  };

  //  Read a sparse grid file (one header line, then "y x value" per line, as TRENTo's
  //  write_sparse_file writes them); every point must lie on the grid_size x grid_size
  //  ICCING grid
  vector<SparsePoint> ReadSparseGrid(const string &path, const string &what, int grid_size);

  //  Read a full grid file (one header line, then one grid row per line: row i holds the
  //  values at y index i, column j the value at x index j, as TRENTo stores TR_[iy][ix]);
  //  it must fit on the
  //  grid_size x grid_size ICCING grid
  vector<vector<double>> ReadFullGrid(const string &path, const string &what, size_t grid_size);

  //  Definitions of possible output formats
  void OutputConfig(string file_name);  //  Prints copy of config file to output directory for reference
  void OutputFullDensityGrids(vector<vector<double>> &density_grid, string file_name); //  Prints full density grids with 0s
  void OutputSparseDensityGrids(vector<vector<double>> &density_grid, string file_name);  //  Only prints valued points
  void OutputSparseDensityGrids(vector<vector<vector<double>>> &density_grid, double tot_energy, string file_name);  //  Only prints valued points
  void OutputEccentricities(double total_entropy, vector<vector<double>> eccentricities, string density_type, string file_name); //  Prints eccentricities
  void OutputQuarkCounts(double total_entropy, int gluon, int up, int down, int strange, int charm, string file_name); //  Prints quark counts
  void OutputSparseCurrentGrids(vector<vector<vector<vector<double>>>> &current_grid, vector<vector<vector<double>>> &density_grid, double tot_energy, string file_name);  //  Only prints valued points
  void OutputSparseGluonGrids(vector<vector<vector<double>>> density_grid, int num_points, string file_name);  //  Only prints valued points
//__________________________________________________________________________________________

public:

//__________________________________________________________________________________________
//##########################################################################################
//  Basic Class Functions
//##########################################################################################
  IO(string configFile);  //  Class constructor, must specify path to configuration file
  ~IO();  //  Destructor, used to clear all data stored by class

  IO(const IO &original); //  Implicit copy function, newIOObject(oldIOObject)
  IO& operator=(const IO& original);  //  Defines what happens when you use = operator on class
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  IO Specific Functions
//##########################################################################################
  // Initialize the Event Object
  Event InitializeEvent();
  // Initialize the Splitter Object
  Splitter InitializeSplitter();
  // Initialize equation of state
  void InitializeEOS();

  string GetOutputDir() { return output_dir;  }
  string GetTest() { return test_;  }

  //  Read single event
  Event ReadEvent(Event event_in);

  //  Writes single event to file
  void WriteEvent(Event event);

  //  Test for end of event list
  bool LastEvent();
//__________________________________________________________________________________________
};
#endif
