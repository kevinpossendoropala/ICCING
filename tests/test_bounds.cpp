//  IntegrationBounds: the part of a mask that lies on the grid
#include "event.h"

#include <gtest/gtest.h>

namespace
{
const int cells = 61;   //  grid cells per side
const int radius = 5;   //  mask radius in cells
const int mask_size = 2*radius + 1;
}  // namespace

TEST(IntegrationBounds, WholeMaskInsideTheGrid)
{
  EXPECT_EQ(IntegrationBounds(mask_size, radius, 30, 30, cells), (std::vector<int>{0, 0, mask_size, mask_size}));
  //  Touching the first and the last cell is still inside
  EXPECT_EQ(IntegrationBounds(mask_size, radius, 5, 55, cells), (std::vector<int>{0, 0, mask_size, mask_size}));
}

TEST(IntegrationBounds, ClipsAtTheLowerEdge)
{
  //  Mask cells 0..2 would land on grid cells -3..-1
  EXPECT_EQ(IntegrationBounds(mask_size, radius, 2, 30, cells), (std::vector<int>{3, 0, mask_size, mask_size}));
  EXPECT_EQ(IntegrationBounds(mask_size, radius, 30, 0, cells), (std::vector<int>{0, 5, mask_size, mask_size}));
}

TEST(IntegrationBounds, ClipsAtTheUpperEdge)
{
  //  Mask cell 7 lands on grid cell 58 - 5 + 7 = 60, the last one
  EXPECT_EQ(IntegrationBounds(mask_size, radius, 58, 30, cells), (std::vector<int>{0, 0, 8, mask_size}));
  EXPECT_EQ(IntegrationBounds(mask_size, radius, 30, 60, cells), (std::vector<int>{0, 0, mask_size, 6}));
}

TEST(IntegrationBounds, ClipsBothEdgesOfASmallGrid)
{
  EXPECT_EQ(IntegrationBounds(mask_size, radius, 3, 4, 8), (std::vector<int>{2, 1, 10, 9}));
}

//  For every centre on and around the grid, the bounds keep exactly the mask cells that land
//  on the grid
TEST(IntegrationBounds, KeepsExactlyTheCellsOnTheGrid)
{
  for (int center = -radius - 3; center < cells + radius + 3; center++)
  {
    const std::vector<int> bounds = IntegrationBounds(mask_size, radius, center, center, cells);
    for (int axis : {0, 1})
    {
      const int low = bounds[axis];
      const int high = bounds[axis + 2];
      for (int i = 0; i < mask_size; i++)
      {
        const int cell = center - radius + i;
        const bool on_grid = cell >= 0 && cell < cells;
        EXPECT_EQ(i >= low && i < high, on_grid)
            << "centre " << center << " mask cell " << i << " bounds " << low << " " << high;
      }
    }
  }
}
