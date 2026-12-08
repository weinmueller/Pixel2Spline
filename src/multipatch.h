#pragma once

#include "fit.h"
#include "quadlayout.h"

#include <gismo.h>

#include <vector>

namespace p2s
{

struct PatchOptions
{
    FitOptions fit;
    bool       barrier = false; ///< optimize the interior with gsBarrierPatch
};

struct PatchResult
{
    gismo::gsMultiPatch<> mp;
    std::vector<double>   sideMaxErr; ///< max fit error per boundary side (single patch: south, east, north, west)
    double                minDetJ = 0; ///< min Jacobian determinant on a sample grid
    bool                  barrierApplied = false;
};

/// One Coons patch from four consecutive, counter-clockwise boundary pieces
/// (as returned by splitAtCorners). Opposite sides share a knot vector. Throws if sides.size() != 4.
PatchResult buildSinglePatch(const std::vector<Polyline> & sides, const PatchOptions & opt);

/// One Coons patch per quad of the layout; boundary edges are fitted to the loop, interior edges
/// are straight. Edges opposite in a quad share one symmetric knot vector, so patches conform.
PatchResult buildMultiPatch(const Polyline & loop, const QuadLayout & layout, const PatchOptions & opt);

/// Minimum Jacobian determinant of a planar patch on an n x n grid of [0,1]^2.
double minJacobianDet(const gismo::gsGeometry<> & g, int n = 10);

} // namespace p2s
