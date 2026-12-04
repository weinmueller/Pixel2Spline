#pragma once

#include "image.h"

namespace p2s
{

/// Number of set 8-neighbours of (x,y).
int countNeighbours(const BinaryImage & img, int x, int y);

/// Reduces a thick stroke to a clean 1-pixel, 8-connected centreline:
/// largest component, hole filling, Zhang–Suen thinning, staircase removal, spur pruning.
void skeletonize(BinaryImage & img, int maxSpurLength);

} // namespace p2s
