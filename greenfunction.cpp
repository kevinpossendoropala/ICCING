#include "greenfunction.h"
#include "functions.h"
#include "error.h"

//  OpenMP is optional (ICCING_OPENMP): the evaluations below are called from serial code, so
//  each table needs one accelerator per thread only if a caller is ever parallelised
#ifdef _OPENMP
#include <omp.h>
#else
static int omp_get_max_threads() { return 1; }
static int omp_get_thread_num() { return 0; }
#endif

using namespace std;


//__________________________________________________________________________________________
//##########################################################################################
//  Class constructor
//    Create empty GreensFunctions
//##########################################################################################
GreensFunctions::GreensFunctions()
{

}

GreensFunctions::GreensFunctions(string backgroundAttractorFile, string greensfunctionsfile, int backgroundPoints, int greensFunctionsPoints, int greensFunctionsChuncks, double cInfinity, double etaOverS, double tauHydro)
{
  //  Assinging input parameters
  background_attractor_file = backgroundAttractorFile;
  greens_functions_file = greensfunctionsfile;

  background_points = backgroundPoints;
  greens_functions_points = greensFunctionsPoints;
  greens_functions_chuncks = greensFunctionsChuncks;
  c_infinity = cInfinity;
  eta_over_s = etaOverS;
  tau_hydro = tauHydro;

  //  Constructing nuEff for background attractor
  double Nc = 3.0;
  double Nf = 3.0;
  double nuG = 2.0*(Nc*Nc - 1.0);
  double nuQ = 2.0*Nc*Nf;
  nuEff = nuG + 7.0/4.0*nuQ;

  SetupBackgroundAttractor();
  SetupGreensFunctions();
//  cout << "Greens Function setup complete" << endl;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Class deconstructor
//##########################################################################################
GreensFunctions::~GreensFunctions()
{

}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Implicit Copy
//##########################################################################################
GreensFunctions::GreensFunctions(const GreensFunctions &original)
{
  CopyGreensFunctions(original);
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  GreensFunctions Copy Function
//##########################################################################################
void GreensFunctions::CopyGreensFunctions(const GreensFunctions &e)
{
  background_attractor_file = e.background_attractor_file;
  greens_functions_file = e.greens_functions_file;

  background_points = e.background_points;
  greens_functions_points = e.greens_functions_points;
  greens_functions_chuncks = e.greens_functions_chuncks;
  c_infinity = e.c_infinity;
  eta_over_s = e.eta_over_s;
  tau_hydro = e.tau_hydro;
//cout << "c_infinity " << c_infinity << endl;
  nuEff = e.nuEff;

  // EVALUATE BETWEEN dXdTMin,dXdTMax AND wTMin,wTMax //
  dXdTMin = e.dXdTMin;
  dXdTMax = e.dXdTMax;
  wTMin = e.wTMin;
  wTMax = e.wTMax;
  EwTMin = e.EwTMin;
  EwTMax = e.EwTMax;

  // GSL INTERPOLATION OBJECTS //
  FsswTAcc = e.FsswTAcc;
  GsswTAcc = e.GsswTAcc;
  FsvwTAcc = e.FsvwTAcc;
  GsvwTAcc = e.GsvwTAcc;
  FssdXdTAcc = e.FssdXdTAcc;
  GssdXdTAcc = e.GssdXdTAcc;
  FsvdXdTAcc = e.FsvdXdTAcc;
  GsvdXdTAcc = e.GsvdXdTAcc;
  FssInt = e.FssInt;
  GssInt = e.GssInt;
  FsvInt = e.FsvInt;
  GsvInt = e.GsvInt;

  wTValues = e.wTValues;
  dXdTValues = e.dXdTValues;

  FssValues = e.FssValues;
  GssValues = e.GssValues;
  FsvValues = e.FsvValues;
  GsvValues = e.GsvValues;

  // GSL INTERPOLATION OBJECTS //
  EAcc = e.EAcc;
  EInt = e.EInt;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Overide operator=
//##########################################################################################
GreensFunctions& GreensFunctions::operator= (const GreensFunctions& original)
{
	CopyGreensFunctions(original);
	return *this;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Read in data for background attractor and setup relevant variables
//##########################################################################################
void GreensFunctions::SetupBackgroundAttractor()
{
  // SET DATA //
  vector<double> wTildeValues;
  vector<double> EValues;

  //  Each row: wTilde, E(wTilde)
  vector<vector<double>> table = ReadTable(background_attractor_file, "background attractor file", 2);
  if (table.size() < 3)  //  minimum for a GSL cubic spline
  {
    Fatal("background attractor file '" + background_attractor_file + "' needs at least 3 rows");
  }
  for (size_t row = 0; row < table.size(); row++)
  {
      wTildeValues.push_back(table[row][0]);
      EValues.push_back(table[row][1]);
  }

  // SETUP SPLINE //
  int NumberOfOpenMPThreads = omp_get_max_threads();
  EAcc = new gsl_interp_accel*[NumberOfOpenMPThreads];

  #ifdef _OPENMP
  #pragma omp parallel for
  #endif
  for(int i = 0; i < NumberOfOpenMPThreads; i++)
  {
      EAcc[i] = gsl_interp_accel_alloc();
  }

  EInt = gsl_spline_alloc(gsl_interp_cspline, wTildeValues.size());
  gsl_spline_init(EInt, wTildeValues.data(), EValues.data(),  wTildeValues.size());
//  cout << "set up interpolators for background attractor" << endl;

  // SET BOUNDARIES //
  EwTMin = wTildeValues[0];
  EwTMax = wTildeValues[wTildeValues.size() - 1];
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Read in data for greens functions and setup relevant variables
//##########################################################################################
void GreensFunctions::SetupGreensFunctions()
{
//  cout << "Setting up Greens Function" << endl;

  // READ INPUT FILE //
  //  Each row: wT, dX/dT, Fss, Gss, Fsv, Gsv (further columns are not used). The file holds
  //  greens_functions_chuncks blocks of greens_functions_points rows, one block per wT.
  vector<vector<double>> table = ReadTable(greens_functions_file, "Green's functions file", 6);
  if (greens_functions_chuncks < 2 || greens_functions_points < 2
      || table.size() != (size_t)greens_functions_chuncks*greens_functions_points)
  {
    Fatal("Green's functions file '" + greens_functions_file + "' has " + to_string(table.size())
          + " rows, but greens_functions_chuncks x greens_functions_points = "
          + to_string(greens_functions_chuncks) + " x " + to_string(greens_functions_points)
          + " (each must be at least 2)");
  }

  // ALLOCATE //
  wTValues = new double[greens_functions_chuncks];
  dXdTValues = new double[greens_functions_points];

  FssValues = new double[greens_functions_chuncks*greens_functions_points];
  GssValues = new double[greens_functions_chuncks*greens_functions_points];
  FsvValues = new double[greens_functions_chuncks*greens_functions_points];
  GsvValues = new double[greens_functions_chuncks*greens_functions_points];

  // SETUP GSL INTERPOLATION //
  int NumberOfOpenMPThreads = omp_get_max_threads();

  FsswTAcc = new gsl_interp_accel*[NumberOfOpenMPThreads];
  GsswTAcc = new gsl_interp_accel*[NumberOfOpenMPThreads];
  FsvwTAcc = new gsl_interp_accel*[NumberOfOpenMPThreads];
  GsvwTAcc = new gsl_interp_accel*[NumberOfOpenMPThreads];

  FssdXdTAcc = new gsl_interp_accel*[NumberOfOpenMPThreads];
  GssdXdTAcc = new gsl_interp_accel*[NumberOfOpenMPThreads];
  FsvdXdTAcc = new gsl_interp_accel*[NumberOfOpenMPThreads];
  GsvdXdTAcc = new gsl_interp_accel*[NumberOfOpenMPThreads];

  #ifdef _OPENMP
  #pragma omp parallel for
  #endif
  for (int i = 0; i < NumberOfOpenMPThreads; i++)
  {

      FsswTAcc[i] = gsl_interp_accel_alloc();
      GsswTAcc[i] = gsl_interp_accel_alloc();
      FsvwTAcc[i] = gsl_interp_accel_alloc();
      GsvwTAcc[i] = gsl_interp_accel_alloc();

      FssdXdTAcc[i] = gsl_interp_accel_alloc();
      GssdXdTAcc[i] = gsl_interp_accel_alloc();
      FsvdXdTAcc[i] = gsl_interp_accel_alloc();
      GsvdXdTAcc[i] = gsl_interp_accel_alloc();
  }

  FssInt = gsl_spline2d_alloc(gsl_interp2d_bilinear, greens_functions_chuncks, greens_functions_points);
  GssInt = gsl_spline2d_alloc(gsl_interp2d_bilinear, greens_functions_chuncks, greens_functions_points);
  FsvInt = gsl_spline2d_alloc(gsl_interp2d_bilinear, greens_functions_chuncks, greens_functions_points);
  GsvInt = gsl_spline2d_alloc(gsl_interp2d_bilinear, greens_functions_chuncks, greens_functions_points);

  // SET GRID VALUES FOR INTERPOLATION //
  int FIndex = 0;
  for (int wTIndex = 0; wTIndex < greens_functions_chuncks; wTIndex++)
  {

      for (int xIndex = 0; xIndex < greens_functions_points; xIndex++)
      {
          const vector<double> &row = table[FIndex];

          // WRITE EACH TIME-STEP ONCE INTO wTValues AND THE POSITION-STEPS INTO dXdTValues //
          if (xIndex == 0)
          {
              wTValues[wTIndex] = row[0];
          }
          dXdTValues[xIndex] = row[1];

          gsl_spline2d_set(FssInt, FssValues, wTIndex, xIndex, row[2]);
          gsl_spline2d_set(GssInt, GssValues, wTIndex, xIndex, row[3]);
          gsl_spline2d_set(FsvInt, FsvValues, wTIndex, xIndex, row[4]);
          gsl_spline2d_set(GsvInt, GsvValues, wTIndex, xIndex, row[5]);

          FIndex++;

      }

  }

  // SetupInterpolators function
  // SET BOUNDARIES //
  wTMin = wTValues[0];
  wTMax = wTValues[greens_functions_chuncks - 1];
  dXdTMin = dXdTValues[0];
  dXdTMax = dXdTValues[greens_functions_points - 1];

  // INITIALIZE INTERPOLATOR //
  gsl_spline2d_init(FssInt, wTValues, dXdTValues, FssValues, greens_functions_chuncks, greens_functions_points);
  gsl_spline2d_init(GssInt, wTValues, dXdTValues, GssValues, greens_functions_chuncks, greens_functions_points);
  gsl_spline2d_init(FsvInt, wTValues, dXdTValues, FsvValues, greens_functions_chuncks, greens_functions_points);
  gsl_spline2d_init(GsvInt, wTValues, dXdTValues, GsvValues, greens_functions_chuncks, greens_functions_points);

  // CLEAN-UP //
  delete[] wTValues;
  delete[] dXdTValues;

  delete[] FssValues;
  delete[] GssValues;
  delete[] FsvValues;
  delete[] GsvValues;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//
//##########################################################################################
double GreensFunctions::EVALUATE_GSL_INTERPOLATOR_2D(gsl_spline2d* Interpolator, double xValue, double yValue, gsl_interp_accel* xAccelerator, gsl_interp_accel* yAccelerator, double xMinValue, double xMaxValue, [[maybe_unused]] double yMinValue, double yMaxValue)
{
  if (yValue > yMaxValue)
  {
    return 0.0;
  }
  else if (xValue < xMinValue || xValue > xMaxValue)
  {
    if (xValue < xMinValue)
    {
      return gsl_spline2d_eval(Interpolator, xMinValue, yValue, xAccelerator, yAccelerator);
    }
    else
    {
      return gsl_spline2d_eval(Interpolator, xMaxValue, yValue, xAccelerator, yAccelerator);
    }
  }
  else
  {
    return gsl_spline2d_eval(Interpolator, xValue, yValue, xAccelerator, yAccelerator);
  }



/*  if (xValue < xMinValue || xValue > xMaxValue || yValue < yMinValue || yValue > yMaxValue)
  {
    if (yValue >= yMinValue && yValue <= yMaxValue)
    {
      if (xValue < xMinValue)
      {
//        cout << "test 2" << endl;

        return gsl_spline2d_eval(Interpolator,xMinValue,yValue,xAccelerator,yAccelerator);
      }
      else
      {
        return 0.0;
      }
    }
    else if (yValue > yMaxValue)
    {
      if (xValue < xMinValue)
      {
//        cout << "test 3" << endl;

        return gsl_spline2d_eval(Interpolator, xMinValue, yMaxValue, xAccelerator, yAccelerator);
      }
      else
      {
//        cout << "test 4" << endl;

        return gsl_spline2d_eval(Interpolator, xValue, yMaxValue, xAccelerator, yAccelerator);
      }
    }
    else
    {
//      cout << "test 5" << endl;

//      cerr << "#WARNING " << xValue << " " << xMinValue  << " " << xMaxValue << " " << yValue << " " << yMinValue  << " " << yMaxValue  << endl;
      return gsl_spline2d_eval(Interpolator, xValue, yMinValue, xAccelerator, yAccelerator);
    }
  }
  else
  {
//    cout << "test 6" << endl;

    return gsl_spline2d_eval(Interpolator, xValue, yValue, xAccelerator, yAccelerator);
  }
*/
}
//__________________________________________________________________________________________


//__________________________________________________________________________________________
//##########################################################################################
//
//##########################################################################################
double GreensFunctions::FssScalingCurve(double wT, double dXdT)
{
  int tID = omp_get_thread_num();

  if (dXdT < dXdTMin)
  {
    if (wT < wTMin)
    {
      return gsl_spline2d_eval(FssInt, wTMin, dXdTMin, FsswTAcc[tID], FssdXdTAcc[tID]);
    }
    else if (wT > wTMax)
    {
      return gsl_spline2d_eval(FssInt, wTMax, dXdTMin, FsswTAcc[tID], FssdXdTAcc[tID]);
    }
    else
    {
      return gsl_spline2d_eval(FssInt, wT, dXdTMin, FsswTAcc[tID], FssdXdTAcc[tID]);
    }
  }
  else
  {
    return EVALUATE_GSL_INTERPOLATOR_2D(FssInt, wT, dXdT, FsswTAcc[tID], FssdXdTAcc[tID], wTMin, wTMax, dXdTMin, dXdTMax);
  }

/*
  int tID = omp_get_thread_num();
  return EVALUATE_GSL_INTERPOLATOR_2D(FssInt, wT, dXdT, FsswTAcc[tID], FssdXdTAcc[tID], wTMin, wTMax, dXdTMin, dXdTMax);
*/
} // FssScalingCurve

//__________________________________________________________________________________________
//##########################################################################################
//
//##########################################################################################
double GreensFunctions::Fss(double wT, double dXdT)
{
  return FssScalingCurve(wT, dXdT);
} // Fss

//__________________________________________________________________________________________
//##########################################################################################
//
//##########################################################################################
double GreensFunctions::FsvScalingCurve(double wT, double dXdT)
{
    int tID = omp_get_thread_num();

    if (dXdT < dXdTMin)
    {
      return 0.0;
    }
    else
    {
      return EVALUATE_GSL_INTERPOLATOR_2D(FsvInt, wT, dXdT, FsvwTAcc[tID], FsvdXdTAcc[tID], wTMin, wTMax, dXdTMin, dXdTMax);
    }

} // FsvScalingCurve

//__________________________________________________________________________________________
//##########################################################################################
//
//##########################################################################################
double GreensFunctions::Fsv(double wT, double dXdT)
{
  return FsvScalingCurve(wT, dXdT);
} // Fsv

//__________________________________________________________________________________________
//##########################################################################################
//
//##########################################################################################
double GreensFunctions::GssScalingCurve(double wT, double dXdT)
{
  int tID = omp_get_thread_num();

  if (dXdT < dXdTMin)
  {
    if (wT < wTMin)
    {
      return gsl_spline2d_eval(GssInt, wTMin, dXdTMin, GsswTAcc[tID], GssdXdTAcc[tID]);
    }
    else if (wT > wTMax)
    {
      return gsl_spline2d_eval(GssInt, wTMax, dXdTMin, GsswTAcc[tID], GssdXdTAcc[tID]);
    }
    else
    {
      return gsl_spline2d_eval(GssInt, wT, dXdTMin, GsswTAcc[tID], GssdXdTAcc[tID]);
    }
  }
  else
  {
    return EVALUATE_GSL_INTERPOLATOR_2D(GssInt, wT, dXdT, GsswTAcc[tID], GssdXdTAcc[tID], wTMin, wTMax, dXdTMin, dXdTMax);
  }



/*
  int tID = omp_get_thread_num();

  return EVALUATE_GSL_INTERPOLATOR_2D(GssInt, wT, dXdT, GsswTAcc[tID], GssdXdTAcc[tID], wTMin, wTMax, dXdTMin, dXdTMax);
*/
} // GssScalingCurve

//__________________________________________________________________________________________
//##########################################################################################
//
//##########################################################################################
double GreensFunctions::Gss(double wT, double dXdT)
{
//  cout << "Gss " << wT << " " << dXdT << endl;
  return GssScalingCurve(wT, dXdT);
} // Gss

//__________________________________________________________________________________________
//##########################################################################################
//
//##########################################################################################
double GreensFunctions::GsvScalingCurve(double wT, double dXdT)
{
  int tID = omp_get_thread_num();

  if (dXdT < dXdTMin)
  {
    return 0.0;
  }
  else
  {
    return EVALUATE_GSL_INTERPOLATOR_2D(GsvInt, wT, dXdT, GsvwTAcc[tID], GsvdXdTAcc[tID], wTMin, wTMax, dXdTMin, dXdTMax);
  }

} // GsvScalingCurve

//__________________________________________________________________________________________
//##########################################################################################
//
//##########################################################################################
double GreensFunctions::Gsv(double wT, double dXdT)
{
//  cout << "Gss " << wT << " " << dXdT << endl;
  return GsvScalingCurve(wT, dXdT);
} // Gsv

//__________________________________________________________________________________________
//##########################################################################################
//
//##########################################################################################
double GreensFunctions::E(double wT)
{

//  cout << "In e wt " << wT << endl;

  if (wT < EwTMin)
  {
    return 1.0/c_infinity*pow(wT, 4.0/9.0);
  }
  else if (wT > EwTMax)
  {
    return 1.0 - 2.0/(3.0*M_PI*wT);
  }
  else
  {
    int tID = omp_get_thread_num();
    return gsl_spline_eval(EInt, wT, EAcc[tID]);
  }

} // E

//__________________________________________________________________________________________
//##########################################################################################
//
//##########################################################################################
void GreensFunctions::GetValues(double eTau0, double Tau, double etaOverS, double &e, double &wTilde)
{

//cout << "c_infinity " << c_infinity << endl;
  // DETERMINE (e(tau) tau^{4/3})_{infty} //
  double eTau43Infty = pow(4.0*M_PI*etaOverS, 4.0/9.0)*pow(M_PI*M_PI*nuEff/30.0, 1.0/9.0)*c_infinity*pow(eTau0, 8.0/9.0);
//  cout << "etaOverS " << etaOverS << " nuEff " << nuEff << " c_infinity " << c_infinity << " eTau0 " << eTau0 << endl;
//  cout << "eTau43Infty " << eTau43Infty << endl;

  //////////////////////////////////////////////////////////
  // DETERMINE TEMPERATURE SELF-CONSISTENTLY ACCORDING TO //
  // e(T)tau^{4/3} = E(wTilde) (e(tau) tau^{4/3})_{infty} //
  //          wTilde= (T tau)/(4pi eta/s)                 //
  //////////////////////////////////////////////////////////

  double TLow = 0.0;
  double THigh = pow(eTau43Infty/((M_PI*M_PI/30.0)*nuEff*pow(1.0, 4.0)*pow(Tau, 4.0/3.0)), 1.0/4.0);
//  cout << "THigh " << THigh << endl;

  double TMid = (THigh + TLow)/2.0;
  double wTildeMid = (TMid*Tau)/(4.0*M_PI*etaOverS);
//  cout << "wTildeMid " << wTildeMid << endl;


  while (THigh - TLow > 1E-6*TMid)
  {
//    cout << "THigh-TLow " << THigh-TLow << endl;
//    cout << "1E-6*TMid " << 1E-6*TMid << endl;
//    cout << "Output " << TLow << " " << THigh << " " << TMid << " " << wTildeMid << endl;
    if (E(wTildeMid)/pow(TMid, 4) > (M_PI*M_PI/30.0)*nuEff*pow(1.0, 4.0)*pow(Tau, 4.0/3.0)/eTau43Infty)
    {
      TLow = TMid;
    }
    else
    {
      THigh = TMid;
    }

    TMid = (THigh + TLow)/2.0;
    wTildeMid = (TMid*Tau)/(4.0*M_PI*etaOverS);
  }

  // CHECK THAT eEq(T) == E(wTilde) (e(tau) tau^{4/3})_{infty} IS SOLVED //
  //std::cerr << "wT=" << wTilde << " " << "eEq=" << (M_PI*M_PI/30.0)*nuEff*std::pow(TMid,4.0) << " " << "e=" << eTau43Infty*E((TMid*Tau)/(4.0*M_PI*etaOverS))/std::pow(Tau,4.0/3.0) << std::endl;

  // SET FINAL VALUE OF wTilde //
  wTilde = (TMid*Tau)/(4.0*M_PI*etaOverS);
//  cout << "wTilde " << wTilde << endl;

  // SET FINAL VALUES OF T,e IN GeV //
  e = (M_PI*M_PI/30.0)*nuEff*pow(TMid, 4.0);
//  cout << "e " << e << endl;
//  cout << "at end of get values" << endl;


} // GetValues
