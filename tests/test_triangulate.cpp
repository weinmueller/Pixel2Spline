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

    // Square 30 x 30 with a square hole (clockwise) and a triangular hole (counter-clockwise; the
    // orientation of hole loops does not matter): area = outer - holes, no triangle inside a hole.
    {
        const std::vector<p2s::Point2> outer = {{{0, 0}}, {{30, 0}}, {{30, 30}}, {{0, 30}}};
        const std::vector<std::vector<p2s::Point2>> holes = {
            {{{5, 5}}, {{5, 15}}, {{15, 15}}, {{15, 5}}},
            {{{20, 20}}, {{26, 20}}, {{20, 26}}}};
        const p2s::TriMesh mh = p2s::triangulateRegion(outer, holes, {{{22, 8}}, {{8, 24}}});
        CHECK(mh.pts.size() == 13);
        CHECK(mh.pts[4] == holes[0][0] && mh.pts[8] == holes[1][0] && mh.pts[11][0] == 22);
        CHECK_NEAR(totalArea(mh), 900.0 - 100.0 - 18.0, 1e-9);
        for (const auto & t : mh.tris)
        {
            const auto & a = mh.pts[t[0]], & b = mh.pts[t[1]], & c = mh.pts[t[2]];
            const double cx = (a[0] + b[0] + c[0]) / 3, cy = (a[1] + b[1] + c[1]) / 3;
            CHECK(!(cx > 5 && cx < 15 && cy > 5 && cy < 15));
            CHECK(!(cx > 20 && cy > 20 && cx + cy < 46));
        }

        // Hole crossing the outer loop or another hole.
        CHECK_THROWS(p2s::triangulateRegion(outer, {{{{25, 10}}, {{35, 10}}, {{35, 15}}}}, {}));
        CHECK_THROWS(p2s::triangulateRegion(outer, {holes[0], {{{10, 10}}, {{20, 10}}, {{20, 12}}}}, {}));
        CHECK_THROWS(p2s::triangulateRegion(outer, {{{{10, 10}}, {{12, 10}}}}, {}));
    }

    CHECK_THROWS(p2s::triangulatePolygon({{{0, 0}}, {{1, 0}}}, {}));
    return TEST_RESULT();
}
