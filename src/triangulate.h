#pragma once

#include <array>
#include <vector>

namespace p2s
{

using Point2 = std::array<double, 2>;

struct TriMesh
{
    std::vector<Point2>             pts;  ///< outer vertices, hole vertices (in order), then Steiner points
    std::vector<std::array<int, 3>> tris; ///< counter-clockwise
};

/// Constrained Delaunay triangulation (CDT library) of the region inside the simple outer loop and
/// outside the simple hole loops, with interior Steiner points. Triangles outside the region are
/// removed. Throws if loops intersect (naming the hole) or vertices coincide.
TriMesh triangulateRegion(const std::vector<Point2> & outer, const std::vector<std::vector<Point2>> & holes,
                          const std::vector<Point2> & steiner);

/// triangulateRegion without holes.
TriMesh triangulatePolygon(const std::vector<Point2> & polygon, const std::vector<Point2> & steiner);

} // namespace p2s
