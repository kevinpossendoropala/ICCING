//__________________________________________________________________________________________
//##########################################################################################
//	ICCING Code Version 1.0
//	Designed by Matthew Sievert
// 	Implimented and Evolved by Patrick Carzon
// 	Written at Rutgers University and University of Illinois at Urbana-Champaign
//
//	For questions and comments please email:
//	Patrick Carzon @ pcarzon2@illinois.edu
//##########################################################################################
//__________________________________________________________________________________________


//__________________________________________________________________________________________
//##########################################################################################
//  C++ Libraries
//##########################################################################################
#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <vector>
#include <ctime>
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  ICCING Header Files
//##########################################################################################
#include "ecc.h"
#include "event.h"
#include "io.h"
#include "splitting.h"
#include "correlation.h"
#include "greenfunction.h"
#include "error.h"
//__________________________________________________________________________________________

#ifndef ICCING_VERSION
#define ICCING_VERSION "unknown"
#endif

using namespace std;

//__________________________________________________________________________________________
//##########################################################################################
//  Random Number Generators
//##########################################################################################
mt19937_64 get_random_number;
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Command line usage
//##########################################################################################
static void PrintUsage(ostream &out, const char *program)
{
	out << "Usage: " << program << " <config file>\n"
	    << "       " << program << " --print-defaults | --help | --version\n"
	    << "\n"
	    << "Samples quark-antiquark pairs on an initial energy density profile and writes\n"
	    << "baryon, strangeness and electric charge densities. The config file has one\n"
	    << "'name value' pair per line; --print-defaults writes every parameter with its\n"
	    << "default and description. See README.md.\n";
}
//__________________________________________________________________________________________

// 	When running a code from the command line and passing values to it, the information
//	is read in as argc, which is the number of strings passed to the program with the
//	first one being the name of the program by default, and argv, which is an array of
//	the strings passed as arguments to the program
int main (int argc, char *argv[])
{
	if (argc == 2 && (string(argv[1]) == "--help" || string(argv[1]) == "-h"))
	{
		PrintUsage(cout, argv[0]);
		return 0;
	}
	if (argc == 2 && string(argv[1]) == "--print-defaults")
	{
		IO::PrintDefaults(cout);
		return 0;
	}
	if (argc == 2 && string(argv[1]) == "--version")
	{
		cout << "ICCING " << ICCING_VERSION << endl;
		return 0;
	}
	if (argc != 2)
	{
		PrintUsage(cerr, argv[0]);
		return EXIT_FAILURE;
	}

	//	Declare and initialize the input/output object
	//	This gets passed the path to the config file and reads in operating parameters
	IO inOut(argv[1]);

	//******************************************************************************************
  //  Declare relevent variables and objects
  //******************************************************************************************
	Event currentEvent, initializedEvent;
	Splitter machine;

	//******************************************************************************************
  //  Initialize objects
  //******************************************************************************************
	//	Set parameters relevent to the splitter class
	//	Also read in the flavor chemistry file
	machine = inOut.InitializeSplitter();

	//	Set parameters relevent to the event class
	//	Also initialize density profiles for sampling gluons and distributing quarks
	initializedEvent = inOut.InitializeEvent();

	//	Read in and process the equation of state file
	inOut.InitializeEOS();

	//  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	// 	This is a test that records the mass of quark pairs and their relevent Qs
	ofstream quark_output;
	if (inOut.GetTest() == "QuarkRatio"){	quark_output.open(inOut.GetOutputDir() + "quark_ratio_test.dat");	}
	//  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//cout << "1" << endl;
	//******************************************************************************************
  //  Main Event Loop
  //******************************************************************************************
	while (!inOut.LastEvent())
	{
		//	@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
		//	Read next event using initializedEvent as base
		currentEvent = inOut.ReadEvent(initializedEvent);
		//	@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
//		cout << "2" << endl;

			//******************************************************************************************
	  	//  Event Loop, Process event until initial energy density is empty
	  	//******************************************************************************************
			while (!currentEvent.IsEventDone())
			{
				if (inOut.GetTest() == "ConvertEvent")	{	break;	}
//				cout << "test 1" << endl;
				bool successful_density_update;
				//	Declare Sample and Quarks for individual event processing
				Sample currentSample;
				Quarks currentQuarks;
//				cout << "3" << endl;

				//	@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
				//	Get an energy sample from event
				currentSample = currentEvent.SampleEnergy();
				//	@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

				// If initial energy density is less than e_thresh, continue event loop and find new point
				if (currentSample.q_s == -100){	continue;	}

				//	@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
				//	Generate Quarks from event energy sample
				currentQuarks = machine.SplitSample(currentSample);
				//	@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

				//	If there was not enough energy to create 2 quarks of given flavor mass, sample event again
				if (currentQuarks.GetEnergyFraction() == -1)	{	continue;	}

				//  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
				// 	This is a test that records the mass of quark pairs and their relevent Qs
				if (inOut.GetTest() == "QuarkRatio") {	quark_output << currentSample.q_s << " " << currentQuarks.GetCharge()[0] << endl;	}
				//  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//				cout << "4" << endl;

				//	@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
				//	Update Density grids with sampled quarks
				successful_density_update = currentEvent.UpdateDensity(currentQuarks);
				//	@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

				// 	If quarks are out of bounds of grid, sample event again
				if (!successful_density_update) { Fatal("grid is too small: quarks were placed outside the grid (increase grid_max)"); }

			}
//			cout << "test 2" << endl;

		//	@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
		//	Calculate Eccentricities of event
		currentEvent.CalculateEccentricities();
//		cout << "test 3" << endl;
//cout << "5" << endl;

		//	Write event data to files
		inOut.WriteEvent(currentEvent);
		//	@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
//		cout << "test 4" << endl;

	}

	//  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	// 	This is a test that records the mass of quark pairs and their relevent Qs
	if (inOut.GetTest() == "QuarkRatio"){	quark_output.close();	}
	//  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

	return 0;
}
