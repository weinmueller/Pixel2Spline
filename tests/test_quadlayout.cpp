#include "check.h"
#include "quadlayout.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

namespace
{

// Closed loop through the polygon vertices, sampled at about 1 unit; corner indices returned.
p2s::Polyline samplePolygon(const std::vector<p2s::Point2> & poly, std::vector<int> & corners)
{
    p2s::Polyline loop;
    loop.closed = true;
    for (size_t i = 0; i < poly.size(); ++i)
    {
        const auto & a = poly[i];
        const auto & b = poly[(i + 1) % poly.size()];
        const int n = static_cast<int>(std::ceil(std::hypot(b[0] - a[0], b[1] - a[1])));
        corners.push_back(static_cast<int>(loop.pts.size()));
        for (int k = 0; k < n; ++k)
            loop.pts.push_back({a[0] + (b[0] - a[0]) * k / n, a[1] + (b[1] - a[1]) * k / n});
    }
    return loop;
}

// Conforming: every edge in one or two quads; edges in one quad are exactly the boundary edges.
void checkLayout(const p2s::QuadLayout & L)
{
    std::map<std::pair<int, int>, int> uses;
    for (const auto & q : L.quads)
    {
        double a = 0;
        for (int i = 0; i < 4; ++i)
        {
            const auto & p = L.verts[q[i]].p, & r = L.verts[q[(i + 1) % 4]].p;
            a += p[0] * r[1] - r[0] * p[1];
            ++uses[{std::min(q[i], q[(i + 1) % 4]), std::max(q[i], q[(i + 1) % 4])}];
        }
        CHECK(a > 0);
    }
    int nBoundary = 0;
    for (const auto & [e, n] : uses)
    {
        CHECK(n == 1 || n == 2);
        CHECK((n == 1) == L.isBoundaryEdge(e.first, e.second));
        nBoundary += n == 1;
    }
    CHECK(nBoundary == static_cast<int>(L.boundary.size()));
}

} // namespace

int main()
{
    p2s::LayoutOptions opt;

    // L-shape: 4 triangles pair into 2 quads.
    std::vector<int> cl;
    const p2s::Polyline l = samplePolygon({{{0, 0}}, {{200, 0}}, {{200, 100}}, {{100, 100}}, {{100, 200}}, {{0, 200}}}, cl);
    const p2s::QuadLayout ll = p2s::buildQuadLayout(l, cl, opt);
    CHECK(ll.triangles == 4);
    CHECK(ll.quads.size() == 2);
    checkLayout(ll);

    // Pentagon: 3 triangles, one pair; the leftover triangle gives 3 quads, the pair is split in 2.
    std::vector<p2s::Point2> pent;
    for (int k = 0; k < 5; ++k)
        pent.push_back({100 * std::sin(2 * M_PI * k / 5), 100 * std::cos(2 * M_PI * k / 5)});
    std::reverse(pent.begin(), pent.end()); // counter-clockwise
    std::vector<int> cp;
    const p2s::Polyline pl = samplePolygon(pent, cp);
    const p2s::QuadLayout lp = p2s::buildQuadLayout(pl, cp, opt);
    CHECK(lp.triangles == 3);
    CHECK(lp.paired == 1);
    CHECK(lp.quads.size() == 5);
    checkLayout(lp);

    // With a patch size: Steiner points, still conforming.
    opt.patchSize = 60;
    const p2s::QuadLayout lz = p2s::buildQuadLayout(pl, cp, opt);
    CHECK(lz.triangles > 3);
    checkLayout(lz);

    // loopPiece wraps around the end of the loop.
    const p2s::Polyline piece = p2s::loopPiece(pl, static_cast<int>(pl.pts.size()) - 2, 1);
    CHECK(piece.pts.size() == 4);

    CHECK_THROWS(p2s::buildQuadLayout(pl, {0, 50}, opt));
    return TEST_RESULT();
}
