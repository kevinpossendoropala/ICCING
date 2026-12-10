#ifndef Functions_H
#define Functions_H

#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <vector>
#include <algorithm>
#include <cmath>


//__________________________________________________________________________________________
//##########################################################################################
//  Data Structure for spline functions on interval x - x+1
//##########################################################################################
struct SplineSet{
    double a;
    double b;
    double c;
    double d;
    double x;

};
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Natural Cubic Spline
//	c++ implimentation: https://bit.ly/3hP8dUd
//	algorithm: https://bit.ly/3gdXZfK
//##########################################################################################
std::vector<SplineSet> CubicSpline(std::vector<double> &x, std::vector<double> &y);

//  Interpolate Value in given SplineSet range
double InterpolateValue(SplineSet range, double value);

//  The piece to evaluate at value: the one starting at the largest knot below value (a value
//  on a knot takes the piece below it), the last piece above the table, and the first piece
//  at or below the first knot. The knots must increase.
const SplineSet &FindRange(const std::vector<SplineSet> &function, double value);

//__________________________________________________________________________________________
//##########################################################################################
//  Read a whitespace-separated table of numbers
//    Skips header_lines lines, then returns one row per non-blank line. Every row must hold
//    at least min_columns numbers; a missing file or a malformed line stops the run with an
//    error naming the file and line. what describes the file in error messages.
//##########################################################################################
std::vector<std::vector<double>> ReadTable(const std::string &path, const std::string &what, size_t min_columns,
                                 int header_lines = 0);

#endif
