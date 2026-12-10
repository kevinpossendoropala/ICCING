#ifndef ICCING_RANDOM_H
#define ICCING_RANDOM_H

#include <random>

//__________________________________________________________________________________________
//##########################################################################################
//  The one random engine ICCING draws from. IO seeds it from the config's seed (random.cpp
//  defines it), so a seed fixes every draw of a run.
//##########################################################################################
extern std::mt19937_64 get_random_number;
//__________________________________________________________________________________________

#endif
