#pragma once

#include "trace.h"

#include <vector>

namespace p2s
{

/// How the region is drawn in the image.
enum class RegionInput { Auto, Fill, Outline };

struct Boundary
{
    Polyline              loop;  ///< outer loop: closed, counter-clockwise, pixel centres, y up
    std::vector<Polyline> holes; ///< hole loops (fill mode only): closed, clockwise, y up
    RegionInput mode = RegionInput::Fill; ///< detected (or forced) input mode
};

/// Figures of the single black region of an image that tell how it is drawn (plan 013).
struct StrokeFigures
{
    int black    = 0; ///< black pixels
    int enclosed = 0; ///< largest white area (4-connected) enclosed by the region
    int skeleton = 0; ///< pixels of its centreline after skeletonize; 0 if not measured

    /// Mean stroke width in pixels: black / skeleton.
    double width() const { return skeleton > 0 ? static_cast<double>(black) / skeleton : 0; }
};

/// Measures the largest black region; throws like extractBoundary if there is none or several of similar size.
StrokeFigures measureStroke(const BinaryImage & img, int maxSpurLength);

/// Outline rule (plan 006): the region encloses a white area of at least 20 % of its own and its
/// mean stroke width is below 0.15 times the square root of that area.
bool isOutline(const StrokeFigures & f);

/// Extracts the closed boundary loops of the single region in the image; the region lies left of
/// every loop. Fill: outer contour of the largest black component plus the inner contour of every
/// enclosed white component (4-connected) of at least minHoleArea pixels (negative: 0.5 % of the
/// black area, at least 10). Outline: centreline of a closed stroke, no holes.
/// Auto: outline if isOutline holds.
/// Throws if several regions are of similar size or the outline is not closed.
Boundary extractBoundary(const BinaryImage & img, RegionInput mode, int maxSpurLength,
                         int minHoleArea = -1);

/// Indices of corners on a closed loop: turning angle over +-window points above angleDeg,
/// local maxima more than 2 window points apart. Sorted ascending.
std::vector<int> detectCorners(const Polyline & loop, double angleDeg, int window);

struct Corner
{
    int    index  = 0; ///< loop point nearest to the curvature maximum
    double radius = 0; ///< 1 / max curvature of the fitted spline there (pixels)
    double turn   = 0; ///< signed turning over the scale (degrees; > 0 convex)
    double trim   = 0; ///< arc length of the fit's rounding (curvature > max/4) on either side, <= L/2
};

struct CornerOptions
{
    double angleDeg = 30;  ///< min |turning| over the scale
    double scale    = 32;  ///< L: arc length (pixels) of the turning window and min corner spacing (plan 008)
    double fitTol   = 2;   ///< tolerance of the closed smoothing fit
};

/// Corners from a smooth closed B-spline fit of the loop: turning (integrated curvature) over arc
/// length L above angleDeg, at most one per L, placed at the curvature maximum. Sorted by index.
std::vector<Corner> detectCornersOnSpline(const Polyline & loop, const CornerOptions & opt);

/// Replaces the interior points within arc length trimStart of the first (trimEnd of the last) point
/// by points on the chord from that end point to the first kept point, so a fit runs straight into
/// the end. End points are kept; pieces too short to keep any interior point are returned unchanged.
Polyline trimmedPiece(const Polyline & piece, double trimStart, double trimEnd);

/// Loop indices of the corners.
std::vector<int> cornerIndices(const std::vector<Corner> & corners);

/// Corner window scaled with the loop size: max(8, round(points / 130)).
int autoCornerWindow(const Polyline & loop);

/// Splits a closed loop into open pieces from corner i to corner i+1 (both included).
std::vector<Polyline> splitAtCorners(const Polyline & loop, const std::vector<int> & corners);

} // namespace p2s
