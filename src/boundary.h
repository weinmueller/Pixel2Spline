#pragma once

#include "trace.h"

#include <vector>

namespace p2s
{

/// How the region is drawn in the image.
enum class RegionInput { Auto, Fill, Outline };

struct Boundary
{
    Polyline   loop;                     ///< closed, counter-clockwise, pixel centres, y up
    RegionInput mode = RegionInput::Fill; ///< detected (or forced) input mode
};

/// Extracts the closed boundary of the single region in the image.
/// Fill: outer contour of the largest black component. Outline: centreline of a closed stroke.
/// Auto: outline if the largest component encloses a large white area.
/// Throws if the region is ambiguous or the outline is not closed.
Boundary extractBoundary(const BinaryImage & img, RegionInput mode, int maxSpurLength);

/// Indices of corners on a closed loop: turning angle over +-window points above angleDeg,
/// local maxima at least window points apart. Sorted ascending.
std::vector<int> detectCorners(const Polyline & loop, double angleDeg, int window);

/// Splits a closed loop into open pieces from corner i to corner i+1 (both included).
std::vector<Polyline> splitAtCorners(const Polyline & loop, const std::vector<int> & corners);

} // namespace p2s
