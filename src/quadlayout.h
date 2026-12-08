#pragma once

#include "trace.h"
#include "triangulate.h"

#include <array>
#include <vector>

namespace p2s
{

struct LayoutOptions
{
    double patchSize  = 0;   ///< target edge length in pixels; 0: corners only, no Steiner points
    double maxSagitta = 0.2; ///< split a boundary piece deviating more than this times its chord
    int    smoothIter = 10;  ///< Laplacian smoothing rounds for interior vertices
};

struct LayoutVertex
{
    Point2 p;
    int    loopIndex = -1; ///< index into the boundary loop, -1 for interior vertices
};

/// Conforming quadrilateral layout of a region.
struct QuadLayout
{
    std::vector<LayoutVertex>       verts;
    std::vector<std::array<int, 4>> quads;    ///< counter-clockwise
    std::vector<int>                boundary; ///< boundary vertex ids in loop order
    int triangles = 0, paired = 0;            ///< statistics of the triangulation step

    /// True if a-b is a boundary edge (consecutive boundary vertices).
    bool isBoundaryEdge(int a, int b) const;
};

/// Triangulates the region (corners, side subdivisions, Steiner points), pairs triangles into
/// quads, splits the remaining triangles into 3 quads (and neighbouring quads conformingly)
/// and smooths interior vertices. Needs at least 3 corners.
QuadLayout buildQuadLayout(const Polyline & loop, const std::vector<int> & corners, const LayoutOptions & opt);

/// Open piece of the closed loop from index i forward to index j (both included).
Polyline loopPiece(const Polyline & loop, int i, int j);

} // namespace p2s
