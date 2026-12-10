#ifndef ICCING_VERSION_H
#define ICCING_VERSION_H

#include <string>

//  ICCING's version and the git commit it was built from, for example "1.0 (git 0ae2363c1a)";
//  "-dirty" after the commit means the build had uncommitted changes. Defined in a file the
//  build generates (cmake/IccingVersion.cmake).
std::string IccingVersion();

#endif
