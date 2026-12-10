//  ReadTable and the cubic splines used for the equation of state and the quark chemistry
#include "functions.h"
#include "test_helpers.h"

#include <cmath>

using testing::ExitedWithCode;

TEST(ReadTable, SkipsHeaderAndBlankLines)
{
  ScratchDir dir;
  WriteFile(dir / "table.dat", "first line is a header\n1 2 3\n\n4 5.5 -6e-3 7\n   \n");

  const std::vector<std::vector<double>> rows = ReadTable(dir / "table.dat", "test table", 3, 1);
  ASSERT_EQ(rows.size(), 2u);
  EXPECT_EQ(rows[0], (std::vector<double>{1, 2, 3}));
  EXPECT_EQ(rows[1], (std::vector<double>{4, 5.5, -6e-3, 7}));
}

TEST(ReadTable, MissingFileStops)
{
  ScratchDir dir;
  EXPECT_EXIT(ReadTable(dir / "missing.dat", "test table", 1), ExitedWithCode(1),
              "iccing: error: cannot open test table '.*missing.dat'");
}

TEST(ReadTable, TextInARowStops)
{
  ScratchDir dir;
  WriteFile(dir / "table.dat", "1 2\n3 x\n");
  EXPECT_EXIT(ReadTable(dir / "table.dat", "test table", 1), ExitedWithCode(1),
              "test table '.*table.dat' line 2: not a number");
}

TEST(ReadTable, ShortRowStops)
{
  ScratchDir dir;
  WriteFile(dir / "table.dat", "1 2 3\n4 5\n");
  EXPECT_EXIT(ReadTable(dir / "table.dat", "test table", 3), ExitedWithCode(1),
              "line 2: expected at least 3 numbers, found 2");
}

TEST(CubicSpline, ReproducesAStraightLine)
{
  std::vector<double> x = {1, 2, 3, 4, 5};
  std::vector<double> y = {3, 5, 7, 9, 11};  //  2x + 1
  const std::vector<SplineSet> spline = CubicSpline(x, y);

  ASSERT_EQ(spline.size(), 4u);  //  one piece per interval
  for (const SplineSet &piece : spline)
  {
    EXPECT_NEAR(piece.b, 2, 1e-12);
    EXPECT_NEAR(piece.c, 0, 1e-12);
    EXPECT_NEAR(piece.d, 0, 1e-12);
  }
  EXPECT_NEAR(InterpolateValue(FindRange(spline, 2.5), 2.5), 6, 1e-12);
}

TEST(CubicSpline, PassesThroughTheKnotsAndIsNatural)
{
  std::vector<double> x, y;
  for (int i = 1; i <= 8; i++)
  {
    x.push_back(0.5*i);
    y.push_back(exp(-x.back())*sin(3*x.back()));
  }
  const std::vector<SplineSet> spline = CubicSpline(x, y);

  for (size_t i = 0; i + 1 < x.size(); i++)
  {
    //  Each piece starts on its knot and ends on the next one
    EXPECT_NEAR(InterpolateValue(spline[i], x[i]), y[i], 1e-12);
    EXPECT_NEAR(InterpolateValue(spline[i], x[i + 1]), y[i + 1], 1e-12);
  }
  EXPECT_EQ(spline.front().c, 0);  //  natural: no curvature at the first knot
  const SplineSet &last = spline.back();
  const double h = x.back() - last.x;
  EXPECT_NEAR(2*last.c + 6*last.d*h, 0, 1e-12);  //  nor at the last one
}

TEST(FindRange, PicksThePieceWhoseKnotIsTheLargestBelowTheValue)
{
  std::vector<double> x = {1, 2, 3, 4};
  std::vector<double> y = {1, 4, 9, 16};
  const std::vector<SplineSet> spline = CubicSpline(x, y);

  EXPECT_EQ(FindRange(spline, 1.5).x, 1);
  EXPECT_EQ(FindRange(spline, 2.5).x, 2);
  EXPECT_EQ(FindRange(spline, 2.0).x, 1);  //  a value on a knot uses the piece below it
  EXPECT_EQ(FindRange(spline, 3.999).x, 3);
  EXPECT_EQ(FindRange(spline, 10).x, 3);   //  above the table: the last piece extrapolates
}

//  Both of ICCING's tables (equation of state, quark chemistry) start at 0
TEST(FindRange, AtOrBelowTheFirstKnotUsesTheFirstPiece)
{
  std::vector<double> x = {0, 1, 2, 3};
  std::vector<double> y = {0, 1, 8, 27};
  const std::vector<SplineSet> spline = CubicSpline(x, y);

  EXPECT_EQ(FindRange(spline, 0.5).x, 0);
  EXPECT_EQ(FindRange(spline, 0).x, 0);
  EXPECT_EQ(FindRange(spline, -1).x, 0);
  EXPECT_NEAR(InterpolateValue(FindRange(spline, 1e-9), 1e-9), 0, 1e-8);
}
