#pragma once

#include "boundary.h"
#include "image.h"

namespace p2s
{

/// What the black region of an image shows.
enum class Shape
{
    OpenCurve,   ///< thin stroke with two ends
    ClosedCurve, ///< thin closed stroke around a white area (isOutline)
    Region       ///< filled region, possibly with holes
};

struct ShapeInfo
{
    Shape         shape = Shape::Region;
    StrokeFigures figures;
    bool          openPath = false; ///< centreline is one open, non-branching path (checked for thin strokes only)
};

/// Max mean stroke width over centreline length of an open curve; thicker shapes are regions.
constexpr double kMaxOpenStrokeRatio = 0.15;

/// Classifies the largest black region (plan 013): an outline (isOutline) is a closed curve; a stroke
/// whose mean width is below kMaxOpenStrokeRatio times its centreline length and whose centreline is one
/// open path (traceSkeleton) is an open curve; anything else (also rings, nets, branches) is a region.
/// Throws like measureStroke.
ShapeInfo classifyShape(const BinaryImage & img, int maxSpurLength);

/// "open_curve", "closed_curve" or "region".
const char * shapeName(Shape s);

} // namespace p2s
