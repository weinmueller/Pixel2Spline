#pragma once

#include "trace.h"

#include <gismo.h>

namespace p2s
{

struct FitOptions
{
    int    degree    = 3;
    double tol       = 1.0; ///< max point distance, same unit as the points
    int    maxCtrl   = 200;
    int    initSpans = 4;
    int    paramIter = 3;   ///< parameter-correction rounds per refinement step
};

struct FitResult
{
    gismo::gsBSpline<> curve;
    double maxErr  = 0;
    double meanErr = 0;
    int    refinements = 0;
    bool   converged = false;
};

/// Adaptive least-squares B-spline fit; closed polylines give a closed, C^(p-1) curve.
FitResult fitCurve(const Polyline & line, const FitOptions & opt);

} // namespace p2s
