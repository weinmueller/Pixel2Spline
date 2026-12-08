#include "check.h"
#include "triangulate.h"

#include <vector>

namespace
{

double area(const p2s::TriMesh & m, const std::array<int, 3> & t)
{
    const auto & a = m.pts[t[0]], & b = m.pts[t[1]], & c = m.pts[t[2]];
    return 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
}

double totalArea(const p2s::TriMesh & m)
{
    double s = 0;
    for (const auto & t : m.tris)
    {
        CHECK(area(m, t) > 0); // counter-clockwise, not degenerate
        s += area(m, t);
    }
    return s;
}

} // namespace

int main()
{
    // Square with one Steiner point in the centre: 4 triangles, vertices kept in order.
    const std::vector<p2s::Point2> square = {{{0, 0}}, {{10, 0}}, {{10, 10}}, {{0, 10}}};
    const p2s::TriMesh ms = p2s::triangulatePolygon(square, {{{5, 5}}});
    CHECK(ms.pts.size() == 5);
    CHECK(ms.pts[2] == square[2]);
    CHECK(ms.pts[4][0] == 5);
    CHECK(ms.tris.size() == 4);
    CHECK_NEAR(totalArea(ms), 100.0, 1e-9);

    // Non-convex L-shape: no triangle outside the polygon.
    const std::vector<p2s::Point2> l = {{{0, 0}}, {{20, 0}}, {{20, 10}}, {{10, 10}}, {{10, 20}}, {{0, 20}}};
    const p2s::TriMesh ml = p2s::triangulatePolygon(l, {});
    CHECK(ml.tris.size() == 4);
    CHECK_NEAR(totalArea(ml), 300.0, 1e-9);

    CHECK_THROWS(p2s::triangulatePolygon({{{0, 0}}, {{1, 0}}}, {}));
    return TEST_RESULT();
}
