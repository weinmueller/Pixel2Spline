#include "triangulate.h"

#include <CDT.h>

#include <stdexcept>
#include <string>
#include <utility>

namespace p2s
{

namespace
{

// Closed-loop constraint edges for the vertices first .. first + n - 1.
std::vector<CDT::Edge> loopEdges(int first, int n)
{
    std::vector<CDT::Edge> edges;
    for (int i = 0; i < n; ++i)
        edges.emplace_back(CDT::VertInd(first + i), CDT::VertInd(first + (i + 1) % n));
    return edges;
}

} // namespace

TriMesh triangulateRegion(const std::vector<Point2> & outer, const std::vector<std::vector<Point2>> & holes,
                          const std::vector<Point2> & steiner)
{
    if (outer.size() < 3)
        throw std::runtime_error("polygon needs at least 3 vertices");
    for (size_t h = 0; h < holes.size(); ++h)
        if (holes[h].size() < 3)
            throw std::runtime_error("hole " + std::to_string(h) + " needs at least 3 vertices");

    TriMesh mesh;
    mesh.pts = outer;
    for (const std::vector<Point2> & h : holes)
        mesh.pts.insert(mesh.pts.end(), h.begin(), h.end());
    mesh.pts.insert(mesh.pts.end(), steiner.begin(), steiner.end());

    std::vector<CDT::V2d<double>> verts;
    verts.reserve(mesh.pts.size());
    for (const Point2 & p : mesh.pts)
        verts.emplace_back(p[0], p[1]);

    CDT::Triangulation<double> cdt;
    cdt.insertVertices(verts);
    cdt.insertEdges(loopEdges(0, static_cast<int>(outer.size())));
    int first = static_cast<int>(outer.size());
    for (size_t h = 0; h < holes.size(); ++h)
    {
        try
        {
            cdt.insertEdges(loopEdges(first, static_cast<int>(holes[h].size())));
        }
        catch (const CDT::Error &)
        {
            throw std::runtime_error("hole " + std::to_string(h) + " intersects the outer loop or another hole");
        }
        first += static_cast<int>(holes[h].size());
    }
    cdt.eraseOuterTrianglesAndHoles();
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

TriMesh triangulatePolygon(const std::vector<Point2> & polygon, const std::vector<Point2> & steiner)
{
    return triangulateRegion(polygon, {}, steiner);
}

} // namespace p2s
