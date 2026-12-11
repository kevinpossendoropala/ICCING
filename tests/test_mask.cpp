//  The spatial profiles a gluon is sampled from and a quark is deposited with
#include "mask.h"

#include <gtest/gtest.h>

namespace
{
const double grid_step = 0.1;  //  fm
const double tau_0 = 0.6;      //  fm/c

//  Sum of the mask over the grid: the mask is a density per unit area and rapidity, so this
//  is what a deposit of 1 puts on the grid
double Integral(Mask &mask)
{
  double total = 0;
  for (int i = 0; i < mask.GetMaskSize(); i++)
  {
    for (int j = 0; j < mask.GetMaskSize(); j++) { total += mask.GetMaskValue(i, j); }
  }
  return total*grid_step*grid_step*tau_0;
}

//  Unchanged by x -> -x and y -> -y
void ExpectMirrorSymmetric(Mask &mask)
{
  const int n = mask.GetMaskSize();
  for (int i = 0; i < n; i++)
  {
    for (int j = 0; j < n; j++)
    {
      EXPECT_EQ(mask.GetMaskValue(i, j), mask.GetMaskValue(n - 1 - i, j)) << i << " " << j;
      EXPECT_EQ(mask.GetMaskValue(i, j), mask.GetMaskValue(i, n - 1 - j)) << i << " " << j;
    }
  }
}

//  Unchanged by swapping x and y
void ExpectSwapSymmetric(Mask &mask)
{
  const int n = mask.GetMaskSize();
  for (int i = 0; i < n; i++)
  {
    for (int j = 0; j < n; j++)
    {
      EXPECT_EQ(mask.GetMaskValue(i, j), mask.GetMaskValue(j, i)) << i << " " << j;
    }
  }
}
}  // namespace

TEST(Mask, IsTwiceTheRadiusPlusOneCellsWide)
{
  for (const char *type : {"Uniform", "Gaussian", "Kernel", "Greens"})
  {
    Mask mask(type, 7, grid_step, tau_0);
    EXPECT_EQ(mask.GetMaskSize(), 15) << type;
  }
}

TEST(Mask, UniformIsADiscOfOnes)
{
  Mask mask("Uniform", 5, grid_step, tau_0);
  EXPECT_EQ(mask.GetMaskValue(5, 5), 1);
  EXPECT_EQ(mask.GetMaskValue(0, 5), 1);  //  the radius is inside
  EXPECT_EQ(mask.GetMaskValue(0, 0), 0);  //  the corner is not
  for (int i = 0; i < 11; i++)
  {
    for (int j = 0; j < 11; j++)
    {
      const double value = mask.GetMaskValue(i, j);
      EXPECT_TRUE(value == 0 || value == 1) << value;
    }
  }
  ExpectMirrorSymmetric(mask);
}

//  Known issue, left as it is because fixing it changes every output: the disc of the Uniform,
//  Gaussian and Greens masks keeps the cells with |j| <= round(sqrt(r^2 - i^2)), which rounds
//  in j only. At r = 5 (0.5 fm on a 0.1 fm grid) it has 89 cells instead of 81, and the
//  extra ones sit at |j| = 5: the disc is longer along the second index (y). A test of the
//  suite KnownIssue runs with the label "quarantine" and does not block; rename the suite
//  with the fix.
TEST(KnownIssue, MaskDiscIsSymmetricUnderSwappingXAndY)
{
  for (const char *type : {"Uniform", "Gaussian", "Greens"})
  {
    Mask mask(type, 5, grid_step, tau_0);
    ExpectSwapSymmetric(mask);
  }
}

//  The profiles a quark's charge is spread with must deposit exactly one unit
TEST(Mask, GaussianAndGreensAreNormalised)
{
  for (const char *type : {"Gaussian", "Greens"})
  {
    for (double radius : {3.0, 10.0, 17.0})
    {
      Mask mask(type, radius, grid_step, tau_0);
      EXPECT_NEAR(Integral(mask), 1, 1e-12) << type << " radius " << radius;
      ExpectMirrorSymmetric(mask);
    }
  }
}

//  The Kernel profile is normalised analytically, so on the grid only up to the cell size
TEST(Mask, KernelIsNormalisedUpToTheGrid)
{
  Mask coarse("Kernel", 5, grid_step, tau_0);
  Mask fine("Kernel", 20, grid_step, tau_0);
  EXPECT_NEAR(Integral(coarse), 1, 2e-2);
  EXPECT_NEAR(Integral(fine), 1, 2e-3);
  EXPECT_LT(fabs(Integral(fine) - 1), fabs(Integral(coarse) - 1));
  ExpectMirrorSymmetric(fine);
  ExpectSwapSymmetric(fine);
  EXPECT_EQ(fine.GetMaskValue(0, 20), 0);  //  zero from the radius on
}
