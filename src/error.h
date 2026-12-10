#ifndef ICCING_ERROR_H
#define ICCING_ERROR_H

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>

//__________________________________________________________________________________________
//##########################################################################################
//  Error reporting
//    Errors go to stderr and stop the run with a non-zero exit status, so that callers
//    (shell scripts, the simulation chain's subprocess.run(check=True)) see the failure.
//##########################################################################################
[[noreturn]] inline void Fatal(const std::string &message)
{
  std::cerr << "iccing: error: " << message << std::endl;
  std::exit(EXIT_FAILURE);
}

inline void Warn(const std::string &message)
{
  std::cerr << "iccing: warning: " << message << std::endl;
}

//  Open an input file, or stop with an error naming the file and what it is for
inline void OpenInput(std::ifstream &stream, const std::string &path, const std::string &what)
{
  stream.open(path);
  if (!stream.is_open())
  {
    Fatal("cannot open " + what + " '" + path + "'");
  }
}
//__________________________________________________________________________________________

#endif
