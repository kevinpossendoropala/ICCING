#ifndef Correlator_H
#define Correlator_H
//__________________________________________________________________________________________
//##########################################################################################
//  C++ Libraries
//##########################################################################################
#include <iostream>
#include <string>
#include <cmath>
#include <vector>
#include <numeric>
#include <functional>
//__________________________________________________________________________________________


class IO;

class Correlator
{
private:
  //__________________________________________________________________________________________
  //##########################################################################################
  //  Correlator Parameters
  //##########################################################################################
  // Flag for type of correlation function used in quark position and momentum selection
  std::string dipole_model;
  double lambda_bym;
  double alpha_s;

  bool mv_model;  //  true: MVModel, false: GBWModel (any other dipole_model)

  double GeVfm = 1/0.19732687;  // Conversion factor between GeV and fm
  //__________________________________________________________________________________________

  //__________________________________________________________________________________________
  //##########################################################################################
  //  Internal Functions
  //##########################################################################################
  //  Correlation function in GBWModel
  double GBWModel(double r, double alpha, double m, double Qs);

  //  Correlation function in MV Model
  double MVModel(double r, double alpha, double m, double Qs);

  //  The correlation function of the chosen model
  double Corr(double r, double alpha, double m, double Qs)
  { return mv_model ? MVModel(r, alpha, m, Qs) : GBWModel(r, alpha, m, Qs); }
  //__________________________________________________________________________________________

public:
  //__________________________________________________________________________________________
  //##########################################################################################
  //  Basic Class Functions
  //##########################################################################################
  Correlator(std::string model, double lambda, double alpha_s);  // Class Constructor
  //__________________________________________________________________________________________

  //__________________________________________________________________________________________
  //##########################################################################################
  //  Internal Functions
  //##########################################################################################
  //  Find Maximum Probability given quark flavor, random alpha, and Qs
  //  Golden Section Search
  double FindMaximum(double alpha, double m, double Qs, double lower, double upper, double tolerance);

  // Given quark pair data, determine distance and momentum fraction
  double F(double r = 0., double alpha = 0., double m = 0., double Qs = 0.);
  //__________________________________________________________________________________________
};
#endif
