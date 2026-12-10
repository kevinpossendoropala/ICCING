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

#include "random.h"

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
    std::string group;             //  heading the parameter is listed under
    std::string name;              //  name ICCING writes (run_parameters, --print-defaults)
    std::vector<std::string> aliases;   //  other names accepted when reading a config
    std::variant<std::string IO::*, int IO::*, double IO::*> target;
    std::string default_value;     //  written like a config value
    std::string description;
    std::vector<std::string> allowed = {};  //  allowed values in a config file; empty: any of the type
    bool unused = false;      //  still read so old configs work, but has no effect
  };
  static const std::vector<ConfigParam> &ConfigTable();
  static const ConfigParam *FindParam(const std::string &key);

  //  Sets a parameter from its text value, checking its type and allowed values; where
  //  ("file:line") starts every error message
  void SetParam(const ConfigParam &param, const std::string &value, const std::string &where);
  //  A parameter's value written so that it reads back exactly ("" for an empty string)
  std::string FormatValue(const ConfigParam &param) const;
  //  Reads a config file: one "name value" per line, # starts a comment
  void ReadConfig(const std::string &file);
  //  Stops the run on values out of range or that do not work together
  void CheckConfig() const;
  //  "file:line" where each parameter was last set, by name; absent: its default
  std::map<std::string, std::string> param_source;

  IO();  //  Every parameter at its default

  //  File variables
  std::string trento_input_dir;
  std::string quark_input_file;
  std::string eos_file;
  std::string background_attractor_file;
  std::string greens_functions_file;
  std::string output_dir;
  int input_type; //  Type of input: 0 = Full Density Grid, 1 = Sparse Density Grid
  int output_type;  // Type of output: 0 = Full Density Grids, 1 = Sparse Density Grids
  int seed_;

  std::string test_;
  std::string sub_test;
  std::string density_profile_type;
  int greens_evolution;

  //******************************************************************************************
  //  Internal Config parameters
  //******************************************************************************************
  std::string event_label;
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
  std::string dipole_model;  //  Future Update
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
  std::vector<SplineSet> eos_interped;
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
  std::string charge_type; //  Flag for tracking BSQ or UDS charges
  std::string eccentricity_type;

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
  void ConvertEvent(std::vector<std::vector<double>> &input, double &total);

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
  std::vector<SparsePoint> ReadSparseGrid(const std::string &path, const std::string &what, int grid_size);

  //  Read a full grid file (one header line, then one grid row per line: row i holds the
  //  values at y index i, column j the value at x index j, as TRENTo stores TR_[iy][ix]);
  //  it must fit on the
  //  grid_size x grid_size ICCING grid
  std::vector<std::vector<double>> ReadFullGrid(const std::string &path, const std::string &what, size_t grid_size);

  //  Definitions of possible output formats
  void OutputConfig(std::string file_name);  //  Prints copy of config file to output directory for reference
  void OutputFullDensityGrids(std::vector<std::vector<double>> &density_grid, std::string file_name); //  Prints full density grids with 0s
  void OutputSparseDensityGrids(std::vector<std::vector<double>> &density_grid, std::string file_name);  //  Only prints valued points
  void OutputSparseDensityGrids(std::vector<std::vector<std::vector<double>>> &density_grid, double tot_energy, std::string file_name);  //  Only prints valued points
  void OutputEccentricities(double total_entropy, std::vector<std::vector<double>> eccentricities, std::string density_type, std::string file_name); //  Prints eccentricities
  void OutputQuarkCounts(double total_entropy, int gluon, int up, int down, int strange, int charm, std::string file_name); //  Prints quark counts
  void OutputSparseCurrentGrids(std::vector<std::vector<std::vector<std::vector<double>>>> &current_grid, std::vector<std::vector<std::vector<double>>> &density_grid, double tot_energy, std::string file_name);  //  Only prints valued points
  void OutputSparseGluonGrids(std::vector<std::vector<std::vector<double>>> density_grid, int num_points, std::string file_name);  //  Only prints valued points
//__________________________________________________________________________________________

public:

//__________________________________________________________________________________________
//##########################################################################################
//  Basic Class Functions
//##########################################################################################
  IO(std::string configFile);  //  Class constructor, must specify path to configuration file

  //  Writes every parameter that has an effect, with its default, description and allowed
  //  values, as a config file
  static void PrintDefaults(std::ostream &out);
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

  std::string GetOutputDir() { return output_dir;  }
  std::string GetTest() { return test_;  }

  //  Read single event
  Event ReadEvent(Event event_in);

  //  Writes single event to file
  void WriteEvent(Event event);

  //  Test for end of event list
  bool LastEvent();
//__________________________________________________________________________________________
};
#endif
