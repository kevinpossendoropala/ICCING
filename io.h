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
#include <variant>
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
//  Every config parameter is one row of ConfigTable() (io.cpp): its name, the older names
//  it is also read under, the member it sets, its default, a description and its allowed
//  values. Defaults, reading, run_parameters<N>.dat and --print-defaults all come from it.
//  To add a parameter: add its member here and one row to the table.
  struct ConfigParam
  {
    string group;             //  heading the parameter is listed under
    string name;              //  name ICCING writes (run_parameters, --print-defaults)
    vector<string> aliases;   //  other names accepted when reading a config
    variant<string IO::*, int IO::*, double IO::*> target;
    string default_value;     //  written like a config value
    string description;
    vector<string> allowed = {};  //  allowed values in a config file; empty: any of the type
    bool unused = false;      //  still read so old configs work, but has no effect
  };
  static const vector<ConfigParam> &ConfigTable();
  static const ConfigParam *FindParam(const string &key);

  //  Sets a parameter from its text value, checking its type and allowed values; where
  //  ("file:line") starts every error message
  void SetParam(const ConfigParam &param, const string &value, const string &where);
  //  A parameter's value written so that it reads back exactly ("" for an empty string)
  string FormatValue(const ConfigParam &param) const;
  //  Reads a config file: one "name value" per line, # starts a comment
  void ReadConfig(const string &file);
  //  Stops the run on values out of range or that do not work together
  void CheckConfig() const;
  //  "file:line" where each parameter was last set, by name; absent: its default
  map<string, string> param_source;

  IO();  //  Every parameter at its default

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

  int tracked_charge = 0;
  int current_event = 0;  //  Tracks what event is being handled
  int rep_event = 0;  // Tracks which repetition of event the code is on
  int grid_points = 0;  // This is calculated to be 2*(grid_max/grid_step)
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Internal Functions
//##########################################################################################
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

  //  Writes every parameter that has an effect, with its default, description and allowed
  //  values, as a config file
  static void PrintDefaults(ostream &out);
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
