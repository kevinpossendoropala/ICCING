#ifndef Eccentricity_H
#define Eccentricity_H
//__________________________________________________________________________________________
//##########################################################################################
//  C++ Libraries
//##########################################################################################
#include <iostream>
#include <string>
#include <cmath>
#include <complex>
#include <array>
#include <vector>
//__________________________________________________________________________________________


//##########################################################################################
//  Explaination of calculation and functions provided on group wiki at
//  https://wiki.illinois.edu/wiki/display/NUCLEARTHEORY/Eccentricity+Calculation
//##########################################################################################
class Eccentricity
{
private:

//__________________________________________________________________________________________
//##########################################################################################
//  Internal Parameters
//##########################################################################################
  // center of mass for initial condition, used in calculations
  double x_center_of_mass = 0.0;
  double y_center_of_mass = 0.0;


  //  Sparse density array, includes all densities, sparse array makes calculation faster
  std::vector<std::array<double, 6>> sparse_density;  //  x y e rho_B rho_S rho_Q of each cell with energy

  std::vector<double> charge_x_center_of_mass;
  std::vector<double> charge_y_center_of_mass;
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Internal Functions
//##########################################################################################

  //  Calculate eccentricity
  std::vector<double> StandardCalculation(std::string density_type, int m, int n);

  std::vector<double> EstimatorIntegrals(std::string density_type, int m, int n);

  //  Calculate eccentricities, seperating positive and negative density values
  std::vector<double> NewCalculation(std::string density_type, int m, int n, std::string reference_point);
//__________________________________________________________________________________________

public:

//__________________________________________________________________________________________
//##########################################################################################
//  Basic Class Functions
//##########################################################################################
  Eccentricity();  //  Class constructor

//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Eccentricity Specific Functions
//##########################################################################################
  //  Calculate All eccentricities for given event
  std::vector<std::vector<std::vector<double>>> CalculateEccentricities(int grid_max, double grid_step, std::string reference_point, const std::vector<std::vector<std::vector<double>>> &density);

  std::vector<std::vector<std::vector<double>>> CalculateEstimatorIntegrals(int grid_max, double grid_step, const std::vector<std::vector<std::vector<double>>> &density);

  //  Calculate initial state eccentricities for given event
  std::vector<std::vector<double>> CalculateInitialEccentricities(int grid_max, double grid_step, const std::vector<std::vector<double>> &initial_energy);

//__________________________________________________________________________________________
};
#endif
