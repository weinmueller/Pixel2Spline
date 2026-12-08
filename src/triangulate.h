#pragma once

#include <array>
#include <vector>

namespace p2s
{

using Point2 = std::array<double, 2>;

struct TriMesh
{
    std::vector<Point2>             pts;  ///< polygon vertices first, then Steiner points
    std::vector<std::array<int, 3>> tris; ///< counter-clockwise
};

/// Constrained Delaunay triangulation of a simple counter-clockwise polygon with interior
/// Steiner points (CDT library). Triangles outside the polygon are removed.
TriMesh triangulatePolygon(const std::vector<Point2> & polygon, const std::vector<Point2> & steiner);

} // namespace p2s
