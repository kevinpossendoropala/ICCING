#ifndef Functions_H
#define Functions_H

#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <vector>
#include <algorithm>
#include <cmath>

using namespace std;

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

    SplineSet& operator=(const SplineSet& s)
    {
        if (this != &s)  // Prevent self-assignment
        {
            a = s.a;
            b = s.b;
            c = s.c;
            d = s.d;
            x = s.x;
        }
        return *this;  // Return the current object
    }


};
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Natural Cubic Spline
//	c++ implimentation: https://bit.ly/3hP8dUd
//	algorithm: https://bit.ly/3gdXZfK
//##########################################################################################
vector<SplineSet> CubicSpline(vector<double> &x, vector<double> &y);

//  Interpolate Value in given SplineSet range
double InterpolateValue(SplineSet range, double value);

//  Find the range that contains the value
SplineSet FindRange(vector<SplineSet> function, double value);

//__________________________________________________________________________________________
//##########################################################################################
//  Read a whitespace-separated table of numbers
//    Skips header_lines lines, then returns one row per non-blank line. Every row must hold
//    at least min_columns numbers; a missing file or a malformed line stops the run with an
//    error naming the file and line. what describes the file in error messages.
//##########################################################################################
vector<vector<double>> ReadTable(const string &path, const string &what, size_t min_columns,
                                 int header_lines = 0);

#endif
