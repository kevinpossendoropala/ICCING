#ifndef Event_H
#define Event_H
//__________________________________________________________________________________________
//##########################################################################################
//  C++ Libraries
//##########################################################################################
#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <vector>
#include <random>
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  ICCING Header Files
//##########################################################################################
#include "global.h"
#include "ecc.h"
#include "greenfunction.h"
#include "mask.h"
//__________________________________________________________________________________________

using namespace std;

//__________________________________________________________________________________________
//##########################################################################################
//  Class Declarations
//##########################################################################################
class IO;
//__________________________________________________________________________________________
#include "random.h"

//  The part of a mask that lies on a grid of cells x cells cells. Mask index (i, j) lands on
//  grid cell (xcenter - radius + i, ycenter - radius + j), and the mask is size = 2*radius + 1
//  wide. Returns {i_min, j_min, i_max, j_max} (max exclusive), clipped so the cells stay on
//  the grid; i_max - i_min < size means the grid edge cuts the mask.
vector<int> IntegrationBounds(int size, double radius, double xcenter, double ycenter, double cells);

class Event
{
private:
  //__________________________________________________________________________________________
  //##########################################################################################
  //  Event Input Parameters
  //##########################################################################################
  double kappa_; //  Used for Qs grid
  double gluon_rad;
  double quark_rad;
  double lambda_;
  double grid_max;
  double grid_step;
  double tau_0;
  double e_thresh;
  int grid_points;
  string test_;
  int greens_evolution;
  double up_chop;
  double down_chop;
  double strange_chop;
  double charm_chop;
  double perturbative_regime;
  double max_charge_to_energy;  //  largest |rho_X|/e (1/GeV) a quark pair may leave in a cell; 0 = no limit
  string output_dir;
  uniform_int_distribution<int> get_grid_point;
  string eccentricity_type;
  //__________________________________________________________________________________________

  //__________________________________________________________________________________________
  //##########################################################################################
  //  Density Grids
  //##########################################################################################
  vector<vector<double>> initial_energy;  //  Input Energy density
  vector<vector<double>> t_a; //  Target Input Energy density
  vector<vector<double>> t_b; //  Projectile Input Energy density
  vector<vector<vector<double>>> density; //  ICCING densities: 0(gluon), 1(baryon), 2(em_charge), 3(strange), 4(charm)
  Mask gluon_dist = Mask("", 0.0, 0.0, 0.0);  //  Sample from initial_energy for ICCING algorithm
  Mask quark_dist = Mask("", 0.0, 0.0, 0.0); //  Projectile Input Energy density
  vector<vector<int>> valued_points;
  vector<vector<double>> initial_eccentricities;
  vector<vector<vector<double>>> eccentricities;
  vector<vector<vector<double>>> estimator_integrals;
  Eccentricity ecc;
  int number_gluon = 0;
  int number_up = 0;
  int number_down = 0;
  int number_strange = 0;
  int number_charm = 0;
  int x_center;
  int y_center;

  double total_initial_energy = 0;  //  Records initial total of initial_energy
  double total_initial_entropy = 0;
  double total_energy = 0;  //  Keeps track of the total of initial_energy as ICCING runs
  double total_entropy = 0;
  Sample out_sample;
  double seed;  //  Records the random seed used in event
  //__________________________________________________________________________________________

  //__________________________________________________________________________________________
  //##########################################################################################
  //  Greens Functions
  //##########################################################################################
  GreensFunctions evolution;
  vector<vector<double>> w_tilde;
  double tau_hydro;
  double eta_over_s;
  double omega_tilde;
  double greens_rad;
  vector<vector<double>> initial_energy_backup;  //  Input Energy density backup for use with greens functions
  vector<vector<double>> final_energy_backup;  //  Final Energy density backup for use with greens functions
  vector<vector<vector<vector<double>>>> momentum; //  Momentum Information form Greens Functions: 0(gluon), 1(baryon), 2(em_charge), 3(strange), 4(charm)
  //__________________________________________________________________________________________

  //__________________________________________________________________________________________
  //##########################################################################################
  //  Internal Functions
  //##########################################################################################
	//  Copy function for Event class, called by operator= and implicit copy functions
  void CopyEvent(const Event &e);

  //  Select energy of gluon
  Sample GetGlue();

  //  Select energy of area
  double GetOriginalEnergy();

  //  Select qs of area
  double GetQs();

  //  Calculate energy of all possible gluons
  vector<vector<vector<double>>> GetAllGlue();
  vector<vector<double>> GetAllQs();
  int GetMaskPoints();

  //  IntegrationBounds (below) on this event's grid
  vector<int> GetIntegrationBounds(int size, double radius, double xcenter, double ycenter);

  //  Subtracts energy from initial_energy and adds it to density[0]
  void UpdateEnergy(double ratio);

  //  What one quark pair adds to one cell of density[0..3]: energy, baryon, strangeness,
  //  electric charge
  struct CellDeposit
  {
    int x;
    int y;
    double amount[4];
  };

  //  Every cell change a quark pair makes to the density grids, in the order they are
  //  applied (with Green's functions: the gluon's energy is taken back first, cell by cell)
  vector<CellDeposit> PairDeposits(Quarks &quark_density, int quark_x, int quark_y,
                                   int antiquark_x, int antiquark_y, const vector<int> &quark_bounds);

  //  Would the pair raise some |rho_X| above max_charge_to_energy times the energy of a cell?
  bool ExceedsChargeToEnergy(const vector<CellDeposit> &deposits, double fraction,
                             const vector<int> &gluon_bounds);
  //__________________________________________________________________________________________

public:

  //__________________________________________________________________________________________
  //##########################################################################################
  //  Basic Class Functions
  //##########################################################################################
  Event();  // Class Constructor
  ~Event(); //  Class Destructor

  Event(const Event &original); //  Implicit copy function, newIOObject(oldIOObject)
  Event& operator=(const Event& original);  //  Defines what happens when you use = operator on class
  //__________________________________________________________________________________________

  //__________________________________________________________________________________________
  //##########################################################################################
  //  Event Specific Functions
  //##########################################################################################
  //  Sample Initial Energy for ICCING algorithm
  Sample SampleEnergy();

  //  Propogates Results of Splitter
  bool UpdateDensity(Quarks quark_density);

  //  Calculate Eccentricities from density grids
  void CalculateEccentricities();

  //  Clears Event variables as a cautionary measure
  void CleanEvent();

  //  Checks Event totals and returns true when initial_total is below a threshold
  bool IsEventDone();
  //__________________________________________________________________________________________

  //__________________________________________________________________________________________
  //##########################################################################################
  //  Friend Classes
  //##########################################################################################
  //  IO class can access private variables of Event class
  friend class IO;
  //__________________________________________________________________________________________
};
#endif
