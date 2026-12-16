#pragma once

#include "fit.h"
#include "quadlayout.h"

#include <gismo.h>

#include <map>
#include <vector>

namespace p2s
{

struct PatchOptions
{
    FitOptions fit;
    bool       barrier = false; ///< optimize the interior with gsBarrierPatch
    std::map<std::pair<int, int>, double> trim; ///< (loop, loop index) -> arc length of boundary data dropped next to it (corner rounding)
};

struct PatchResult
{
    gismo::gsMultiPatch<> mp;
    std::vector<double>   sideMaxErr; ///< max fit error per boundary side (single patch: south, east, north, west)
    double                minDetJ = 0; ///< min Jacobian determinant on a sample grid
    double                trimDev = 0; ///< max distance of the trimmed (dropped) boundary data to the curves
    bool                  barrierApplied = false;
    double                patchSize = 0;  ///< layout patch size used (buildRepairedMultiPatch may choose one)
};

/// One Coons patch from four consecutive, counter-clockwise boundary pieces
/// (as returned by splitAtCorners). Opposite sides share a knot vector. Throws if sides.size() != 4.
PatchResult buildSinglePatch(const std::vector<Polyline> & sides, const PatchOptions & opt);

/// Single patch from a loop (loop 0 in opt.trim) with 4 corners; sides are trimmed next to the corners by opt.trim.
PatchResult buildSinglePatch(const Polyline & loop, const std::vector<int> & corners, const PatchOptions & opt);

/// One Coons patch per quad of the layout; boundary edges are fitted to the piece of their loop
/// (loops as passed to buildQuadLayout), interior edges are straight. Edges opposite in a quad share
/// one symmetric knot vector, so patches conform.
PatchResult buildMultiPatch(const std::vector<Polyline> & loops, const QuadLayout & layout, const PatchOptions & opt);

/// One Coons patch per block of the base complex (buildBlocks with corners: loop indices per loop);
/// block sides are fitted like the edges of buildMultiPatch, interior sides to their chain of layout
/// vertices. A folded block is cut along its middle chord and the patches rebuilt, at most maxRounds times.
PatchResult buildBlockMultiPatch(const std::vector<Polyline> & loops, const QuadLayout & layout,
                                 const std::vector<std::vector<int>> & corners, const PatchOptions & opt,
                                 int maxRounds = 5);

/// Layout and multipatch; folded patches (det J <= 0) are repaired by splitting their boundary
/// edges (with at least 8 loop points) and rebuilding, at most maxRounds times. In a region with holes
/// and lopt.patchSize 0, the layout is also rebuilt with the largest hole diameter as patch size if
/// patches stay folded or the layout is coarsened. With Coarsen::Blocks, the repaired layout then gets
/// block patches (buildBlockMultiPatch) if they are valid and within the tolerance. Returns the valid
/// result with the fewest patches, else the one with the largest min det J; layout receives its layout.
PatchResult buildRepairedMultiPatch(const std::vector<Polyline> & loops, const std::vector<std::vector<int>> & corners,
                                    const LayoutOptions & lopt, const PatchOptions & popt, QuadLayout & layout,
                                    int maxRounds = 5);

/// Multipatch of a simply connected region.
PatchResult buildMultiPatch(const Polyline & loop, const QuadLayout & layout, const PatchOptions & opt);

/// Minimum Jacobian determinant of a planar patch on an n x n grid of [0,1]^2.
double minJacobianDet(const gismo::gsGeometry<> & g, int n = 10);

} // namespace p2s
