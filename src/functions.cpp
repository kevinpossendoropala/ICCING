#include "functions.h"
#include "error.h"

#include <sstream>

using namespace std;

//__________________________________________________________________________________________
//##########################################################################################
//  Natural Cubic Spline
//	c++ implimentation: https://bit.ly/3hP8dUd
//	algorithm: https://bit.ly/3gdXZfK
//##########################################################################################
vector<SplineSet> CubicSpline(vector<double> &x, vector<double> &y)
{
    int n = x.size()-1;
    vector<double> a;
    a.insert(a.begin(), y.begin(), y.end());
    vector<double> b(n);
    vector<double> d(n);
    vector<double> h;

    for(int i = 0; i < n; ++i)
        h.push_back(x[i+1]-x[i]);

    vector<double> alpha;
    alpha.push_back(0);
    for(int i = 1; i < n; ++i)
        alpha.push_back( 3*(a[i+1]-a[i])/h[i] - 3*(a[i]-a[i-1])/h[i-1]  );

    vector<double> c(n+1);
    vector<double> l(n+1);
    vector<double> mu(n+1);
    vector<double> z(n+1);
    l[0] = 1;
    mu[0] = 0;
    z[0] = 0;

    for(int i = 1; i < n; ++i)
    {
        l[i] = 2 *(x[i+1]-x[i-1])-h[i-1]*mu[i-1];
        mu[i] = h[i]/l[i];
        z[i] = (alpha[i]-h[i-1]*z[i-1])/l[i];
    }

    l[n] = 1;
    z[n] = 0;
    c[n] = 0;

    for(int j = n-1; j >= 0; --j)
    {
        c[j] = z [j] - mu[j] * c[j+1];
        b[j] = (a[j+1]-a[j])/h[j]-h[j]*(c[j+1]+2*c[j])/3;
        d[j] = (c[j+1]-c[j])/3/h[j];
    }

    vector<SplineSet> output_set(n);
    for(int i = 0; i < n; ++i)
    {
        output_set[i].a = a[i];
        output_set[i].b = b[i];
        output_set[i].c = c[i];
        output_set[i].d = d[i];
        output_set[i].x = x[i];
    }
    return output_set;
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Interpolate Value in given SplineSet range
//##########################################################################################
double InterpolateValue(SplineSet range, double value)
{
  double change_x = value - range.x;
  return (range.a + range.b*change_x + range.c*pow(change_x, 2) + range.d*pow(change_x, 3));
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Find the range that contains the value
//##########################################################################################
const SplineSet &FindRange(const vector<SplineSet> &function, double value)
{
  //  First piece whose knot is at or above value; the one before it is the piece to use.
  //  (The linear search this replaces started from a piece at x = 0 with no coefficients,
  //  which it returned, uninitialised, for values at or below the first positive knot.)
  const auto above = lower_bound(function.begin(), function.end(), value,
                                 [](const SplineSet &piece, double v) { return piece.x < v; });
  return above == function.begin() ? function.front() : *(above - 1);
}
//__________________________________________________________________________________________

//__________________________________________________________________________________________
//##########################################################################################
//  Read a whitespace-separated table of numbers
//##########################################################################################
vector<vector<double>> ReadTable(const string &path, const string &what, size_t min_columns,
                                 int header_lines)
{
  ifstream input;
  OpenInput(input, path, what);

  vector<vector<double>> rows;
  string line;
  int line_number = 0;

  while (getline(input, line))
  {
    line_number++;
    if (line_number <= header_lines) { continue; }

    istringstream fields(line);
    vector<double> row;
    double value;
    while (fields >> value) { row.push_back(value); }

    //  Reading must stop at the end of the line, not at a token that is not a number
    if (!fields.eof())
    {
      Fatal(what + " '" + path + "' line " + to_string(line_number) + ": not a number");
    }
    if (row.empty()) { continue; }  //  Blank line
    if (row.size() < min_columns)
    {
      Fatal(what + " '" + path + "' line " + to_string(line_number) + ": expected at least "
            + to_string(min_columns) + " numbers, found " + to_string(row.size()));
    }
    rows.push_back(row);
  }

  return rows;
}
//__________________________________________________________________________________________
