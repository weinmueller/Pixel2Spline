#pragma once

#include "trace.h"
#include "triangulate.h"

#include <array>
#include <vector>

namespace p2s
{

/// How the quad layout is coarsened after it is built.
enum class Coarsen
{
    Blocks, ///< Chords, then one patch per block of the base complex (buildRepairedMultiPatch)
    Chords, ///< collapse quad strips (chords) while quality and boundary rules allow it
    None    ///< keep the layout
};

/// How triangles are paired into quads.
enum class Pairing
{
    Matching, ///< maximum-cardinality matching of maximum quality (Blossom-Quad)
    Greedy    ///< best quality first
};

struct LayoutOptions
{
    double patchSize  = 0;   ///< target edge length in pixels; 0: corners only, no Steiner points
    double maxSagitta = 0.2; ///< split a boundary piece deviating more than this times its chord
    double maxEdgeTurn = 90; ///< split a boundary piece whose end tangents differ more (degrees)
    int    smoothIter = 10;  ///< Laplacian smoothing rounds for interior vertices
    double maxBoundaryAngle = 150; ///< non-corner boundary vertices with a larger interior angle (degrees) need >= 2 quads
    int    angleWindow = 8;  ///< loop points on each side for the boundary angle
    Pairing pairing = Pairing::Matching;
    int    refineRounds = 6; ///< matching: rounds of splitting boundary edges of unpaired triangles
    Coarsen coarsen = Coarsen::Blocks;
    double minCollapseQuality = 0.3; ///< chord collapse: quads below this quality must not get worse or more
};

struct LayoutVertex
{
    Point2 p;
    int    loop      = -1; ///< boundary loop (0: outer, 1..: holes), -1 for interior vertices
    int    loopIndex = -1; ///< index into that loop, -1 for interior vertices
};

/// Conforming quadrilateral layout of a region.
struct QuadLayout
{
    std::vector<LayoutVertex>       verts;
    std::vector<std::array<int, 4>> quads;    ///< counter-clockwise
    std::vector<std::vector<int>>   boundary; ///< per loop: boundary vertex ids in loop order
    int triangles = 0, paired = 0;            ///< statistics of the triangulation step

    /// True if b follows a on the boundary of their common loop.
    bool isForwardBoundaryEdge(int a, int b) const;
    /// True if a-b is a boundary edge (consecutive boundary vertices of one loop).
    bool isBoundaryEdge(int a, int b) const;
};

/// Triangulates the region (corners, side subdivisions, Steiner points), pairs triangles into
/// quads (opt.pairing; Matching keeps the triangle count even with one more boundary vertex if needed
/// and splits boundary edges of unpaired triangles for up to opt.refineRounds rematches), turns each
/// remaining triangle into 1 quad (one split edge) or 3 quads, splits quads conformingly along the
/// chords of the split edges and smooths interior vertices. loops[0] is the outer loop, the others are holes; the region lies
/// left of every loop. corners[l]: sorted corner indices of loop l; a loop with fewer than 3 corners
/// starts from 3 points equally spaced by arc length (keeping its corners). Every boundary vertex
/// with an interior angle above opt.maxBoundaryAngle (corners: above max(opt.maxBoundaryAngle, 180))
/// is covered by at least two quads; throws if that fails.
/// extra[l] (optional): additional boundary vertex indices of loop l; like corners, a chord collapse
/// (opt.coarsen) never removes them.
QuadLayout buildQuadLayout(const std::vector<Polyline> & loops, const std::vector<std::vector<int>> & corners,
                           const LayoutOptions & opt, const std::vector<std::vector<int>> & extra = {});

/// Layout of a simply connected region.
QuadLayout buildQuadLayout(const Polyline & loop, const std::vector<int> & corners, const LayoutOptions & opt);

/// Interior angle (degrees) of the loop at index i (region on the left), from the chords to the points
/// window steps before and after: about 180 on smooth parts, < 180 at convex, > 180 at concave corners.
double boundaryAngle(const Polyline & loop, int i, int window);

/// Open piece of the closed loop from index i forward to index j (both included).
Polyline loopPiece(const Polyline & loop, int i, int j);

} // namespace p2s
