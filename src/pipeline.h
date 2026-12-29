#pragma once

#include "boundary.h"
#include "fit.h"
#include "image.h"
#include "multipatch.h"
#include "quadlayout.h"
#include "trace.h"

#include <gismo.h>

#include <string>

namespace p2s
{

/// Options of both pipelines (the CLI options; defaults as there). The threshold is applied by the
/// caller when loading the image.
struct RunOptions
{
    FitOptions fit;
    double smooth    = 0;     ///< smoothBinaryImage sigma
    int    spur      = 10;    ///< max skeleton side branch length
    bool   normalize = false; ///< scale coordinates by 1/max(width, height)

    // Patch pipeline
    RegionInput   region = RegionInput::Auto;
    int           minHole = -1;
    CornerOptions corners;
    int           cornerWindow = 0; ///< 0: autoCornerWindow
    bool          barrier = false;
    LayoutOptions layout;           ///< angleWindow is set from cornerWindow
};

struct CurveRun
{
    FitResult fit;    ///< curve already scaled
    Polyline  line;   ///< traced centreline (pixels)
};

struct PatchRun
{
    PatchResult result;          ///< multipatch already scaled
    Boundary    boundary;
    size_t      corners = 0;     ///< detected corners on all loops
    bool        hasLayout = false; ///< false: single Coons patch from 4 corners
    QuadLayout  layout;
    double      maxErr = 0;      ///< max boundary fit error (pixels)
};

/// Smoothing, skeleton, trace and adaptive fit of the single curve in the image.
CurveRun runCurve(BinaryImage img, const RunOptions & opt);

/// Smoothing, boundary, corners and a single patch (4 corners, no patch size) or a repaired multipatch.
PatchRun runPatch(BinaryImage img, const RunOptions & opt);

/// Option names as in the CLI; throw std::invalid_argument for unknown names.
RegionInput parseRegionInput(const std::string & s); ///< auto, fill, outline
Pairing     parsePairing(const std::string & s);     ///< matching, greedy
Coarsen     parseCoarsen(const std::string & s);     ///< blocks, chords, none

/// G+Smo XML document of a geometry or multipatch, as gsWrite writes it (without the comment).
std::string toXml(const gismo::gsGeometry<> & g);
std::string toXml(const gismo::gsMultiPatch<> & mp);

} // namespace p2s
