#pragma once

#include "image.h"

#include <array>
#include <vector>

namespace p2s
{

struct Polyline
{
    std::vector<std::array<double, 2>> pts; ///< pixel centres, y up
    bool closed = false;                    ///< last point connects to first
};

/// Orders the pixels of a clean 1-pixel skeleton into a polyline.
/// Throws if the skeleton is empty or branches.
Polyline traceSkeleton(const BinaryImage & skel);

} // namespace p2s
