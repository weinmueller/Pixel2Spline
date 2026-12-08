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
    bool   fixEnds   = false; ///< open curves: interpolate first and last point exactly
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

/// Least-squares fit of an open polyline with a prescribed open knot vector on [0,1] (no refinement).
FitResult fitCurveWithKnots(const Polyline & line, const gismo::gsKnotVector<> & kv, const FitOptions & opt);

/// Open knot vector on [0,1] holding the breakpoints of both (degree of a); near-equal ones are merged.
gismo::gsKnotVector<> mergeKnots(const gismo::gsKnotVector<> & a, const gismo::gsKnotVector<> & b);

} // namespace p2s
