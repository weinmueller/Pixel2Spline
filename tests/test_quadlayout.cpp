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

// Boundary vertices with an interior angle above the threshold that lie in fewer than two quads.
int steepSingles(const p2s::Polyline & loop, const p2s::QuadLayout & L, const p2s::LayoutOptions & opt)
{
    std::map<int, int> count;
    for (const auto & q : L.quads)
        for (int v : q) ++count[v];
    int n = 0;
    for (int v : L.boundary)
        n += count[v] < 2 && p2s::boundaryAngle(loop, L.verts[v].loopIndex, opt.angleWindow) > opt.maxBoundaryAngle;
    return n;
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

    // Boundary angle: 90 at convex corners, 270 at the reflex corner, 180 on straight sides.
    CHECK_NEAR(p2s::boundaryAngle(l, cl[1], 8), 90.0, 1e-9);
    CHECK_NEAR(p2s::boundaryAngle(l, cl[3], 8), 270.0, 1e-9);
    CHECK_NEAR(p2s::boundaryAngle(l, cl[0] + 50, 8), 180.0, 1e-9);

    // Triangles with circular-arc sides: arc subdivision vertices (angle about 180) must lie in at
    // least two quads, otherwise their patch corner degenerates. Without the rule, the first case
    // is a single quad with a smooth vertex as fourth corner, the second has two such vertices.
    struct Side { p2s::Point2 a, b; double bulge; }; // bulge > 0: outward (right of a -> b)
    const auto arcLoop = [](const std::vector<Side> & sides, std::vector<int> & corners) {
        p2s::Polyline loop;
        loop.closed = true;
        for (const Side & s : sides)
        {
            corners.push_back(static_cast<int>(loop.pts.size()));
            const double dx = s.b[0] - s.a[0], dy = s.b[1] - s.a[1], len = std::hypot(dx, dy);
            for (int k = 0; k < 300; ++k)
            {
                const double t = k / 300.0, h = s.bulge * std::sin(M_PI * t);
                loop.pts.push_back({s.a[0] + t * dx + h * dy / len, s.a[1] + t * dy - h * dx / len});
            }
        }
        return loop;
    };
    for (const auto & [sides, z] : std::vector<std::pair<std::vector<Side>, double>>{
             {{{{0, 0}, {300, 0}, 0}, {{300, 0}, {150, 200}, 0}, {{150, 200}, {0, 0}, 60}}, 0},
             {{{{0, 0}, {300, 0}, 50}, {{300, 0}, {150, 200}, 0}, {{150, 200}, {0, 0}, -30}}, 80}})
    {
        std::vector<int> ca;
        const p2s::Polyline al = arcLoop(sides, ca);
        p2s::LayoutOptions ao;
        ao.patchSize = z;
        const p2s::QuadLayout la = p2s::buildQuadLayout(al, ca, ao);
        CHECK(steepSingles(al, la, ao) == 0);
        checkLayout(la);
    }

    // A detected corner below 180 degrees may stay a single-quad corner, even above the threshold:
    // V (155 degrees, between short edges) ends in one quad, the same layout as without the rule.
    {
        const double dx = 20 * std::cos(12.5 * M_PI / 180), dy = 20 * std::sin(12.5 * M_PI / 180);
        std::vector<int> cc;
        const p2s::Polyline cl7 = samplePolygon(
            {{{0, 0}}, {{100, 0}}, {{100, 110}}, {{50 + dx, 150 - dy}}, {{50, 150}}, {{50 - dx, 150 - dy}}, {{0, 110}}}, cc);
        CHECK(p2s::boundaryAngle(cl7, cc[4], 8) > 150);
        p2s::LayoutOptions off;
        off.maxBoundaryAngle = 1e9;
        const p2s::QuadLayout on7 = p2s::buildQuadLayout(cl7, cc, p2s::LayoutOptions());
        const p2s::QuadLayout off7 = p2s::buildQuadLayout(cl7, cc, off);
        int atV = 0;
        for (const auto & q : on7.quads)
            for (int v : q) atV += on7.verts[v].loopIndex == cc[4];
        CHECK(atV == 1);
        CHECK(on7.quads.size() == off7.quads.size());
        CHECK(on7.verts.size() == off7.verts.size());
        checkLayout(on7);
    }

    // Long side ending in a tight hook (radius 3, 120 degrees): the sagitta rule misses it, the edge
    // turn rule adds a boundary vertex near the hook.
    {
        p2s::Polyline hl;
        hl.closed = true;
        std::vector<int> ch = {0};
        for (int k = 0; k < 100; ++k) hl.pts.push_back({double(k), 0});
        for (int k = 0; k <= 6; ++k)
        {
            const double t = -M_PI / 2 + k * (2 * M_PI / 3) / 6;
            hl.pts.push_back({100 + 3 * std::cos(t), 3 + 3 * std::sin(t)});
        }
        const p2s::Point2 h = hl.pts.back();
        for (int k = 1; k <= 4; ++k) hl.pts.push_back({h[0] - 0.5 * k, h[1] + 0.866 * k});
        ch.push_back(static_cast<int>(hl.pts.size()) - 1);
        const p2s::Point2 e = hl.pts.back();
        const int n1 = static_cast<int>(std::ceil(std::hypot(e[0], 60 - e[1])));
        for (int k = 1; k <= n1; ++k) hl.pts.push_back({e[0] * (1 - double(k) / n1), e[1] + (60 - e[1]) * k / n1});
        ch.push_back(static_cast<int>(hl.pts.size()) - 1);
        for (int k = 1; k < 60; ++k) hl.pts.push_back({0, 60.0 - k});

        const auto nearHook = [&](const p2s::QuadLayout & L) {
            int n = 0;
            for (int v : L.boundary)
            {
                const int i = L.verts[v].loopIndex;
                n += i > 60 && i < ch[1];
            }
            return n;
        };
        p2s::LayoutOptions ho;
        p2s::LayoutOptions hoff;
        hoff.maxEdgeTurn = 1e9;
        const p2s::QuadLayout lh = p2s::buildQuadLayout(hl, ch, ho);
        CHECK(nearHook(p2s::buildQuadLayout(hl, ch, hoff)) == 0);
        CHECK(nearHook(lh) > 0);
        checkLayout(lh);
    }

    // loopPiece wraps around the end of the loop.
    const p2s::Polyline piece = p2s::loopPiece(pl, static_cast<int>(pl.pts.size()) - 2, 1);
    CHECK(piece.pts.size() == 4);

    CHECK_THROWS(p2s::buildQuadLayout(pl, {0, 50}, opt));
    return TEST_RESULT();
}
