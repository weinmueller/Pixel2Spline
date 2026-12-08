#include "triangulate.h"

#include <CDT.h>

#include <stdexcept>
#include <utility>

namespace p2s
{

TriMesh triangulatePolygon(const std::vector<Point2> & polygon, const std::vector<Point2> & steiner)
{
    const int n = static_cast<int>(polygon.size());
    if (n < 3)
        throw std::runtime_error("polygon needs at least 3 vertices");

    TriMesh mesh;
    mesh.pts = polygon;
    mesh.pts.insert(mesh.pts.end(), steiner.begin(), steiner.end());

    std::vector<CDT::V2d<double>> verts;
    verts.reserve(mesh.pts.size());
    for (const Point2 & p : mesh.pts)
        verts.emplace_back(p[0], p[1]);
    std::vector<CDT::Edge> edges;
    for (int i = 0; i < n; ++i)
        edges.emplace_back(CDT::VertInd(i), CDT::VertInd((i + 1) % n));

    CDT::Triangulation<double> cdt;
    cdt.insertVertices(verts);
    cdt.insertEdges(edges);
    cdt.eraseOuterTriangles();
    if (cdt.vertices.size() != mesh.pts.size())
        throw std::runtime_error("triangulation changed the vertex set (duplicate or intersecting input)");

    for (const CDT::Triangle & t : cdt.triangles)
    {
        std::array<int, 3> tri = {int(t.vertices[0]), int(t.vertices[1]), int(t.vertices[2])};
        const Point2 & a = mesh.pts[tri[0]];
        const Point2 & b = mesh.pts[tri[1]];
        const Point2 & c = mesh.pts[tri[2]];
        if ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) < 0)
            std::swap(tri[1], tri[2]);
        mesh.tris.push_back(tri);
    }
    return mesh;
}

} // namespace p2s
