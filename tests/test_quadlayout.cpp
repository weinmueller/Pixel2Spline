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
            const auto & p = L.verts[q[i]].p, & r = L.verts[q[(i + 1) % 4]].p, & o = L.verts[q[(i + 3) % 4]].p;
            CHECK((p[0] - o[0]) * (r[1] - o[1]) - (p[1] - o[1]) * (r[0] - o[0]) > 0); // strictly convex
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
    size_t nLoopVerts = 0;
    for (const std::vector<int> & bl : L.boundary)
    {
        nLoopVerts += bl.size();
        for (size_t k = 0; k < bl.size(); ++k) // consecutive loop vertices bound exactly one quad
        {
            const int a = bl[k], b = bl[(k + 1) % bl.size()];
            CHECK(L.isForwardBoundaryEdge(a, b) && !L.isForwardBoundaryEdge(b, a));
            CHECK((uses[{std::min(a, b), std::max(a, b)}] == 1));
        }
    }
    CHECK(nBoundary == static_cast<int>(nLoopVerts));
}

// Sum of the quad areas.
double layoutArea(const p2s::QuadLayout & L)
{
    double s = 0;
    for (const auto & q : L.quads)
        for (int i = 0; i < 4; ++i)
        {
            const auto & p = L.verts[q[i]].p, & r = L.verts[q[(i + 1) % 4]].p;
            s += 0.5 * (p[0] * r[1] - r[0] * p[1]);
        }
    return s;
}

// Circle of radius r around (cx, cy), sampled at about 1 unit; clockwise if cw.
p2s::Polyline circle(double cx, double cy, double r, bool cw)
{
    p2s::Polyline c;
    c.closed = true;
    const int n = static_cast<int>(std::ceil(2 * M_PI * r));
    for (int k = 0; k < n; ++k)
    {
        const double t = (cw ? -1 : 1) * 2 * M_PI * k / n;
        c.pts.push_back({cx + r * std::cos(t), cy + r * std::sin(t)});
    }
    return c;
}

// Boundary vertices with an interior angle above the threshold that lie in fewer than two quads.
int steepSingles(const p2s::Polyline & loop, const p2s::QuadLayout & L, const p2s::LayoutOptions & opt)
{
    std::map<int, int> count;
    for (const auto & q : L.quads)
        for (int v : q) ++count[v];
    int n = 0;
    for (int v : L.boundary[0])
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

    // Pentagon, greedy: 3 triangles, one pair; the leftover triangle becomes one quad by splitting its
    // edge to the pair, which is split in 2 along that chord. Matching: a sixth boundary vertex makes the triangle count even, 2 pairs give 2 quads.
    std::vector<p2s::Point2> pent;
    for (int k = 0; k < 5; ++k)
        pent.push_back({100 * std::sin(2 * M_PI * k / 5), 100 * std::cos(2 * M_PI * k / 5)});
    std::reverse(pent.begin(), pent.end()); // counter-clockwise
    std::vector<int> cp;
    const p2s::Polyline pl = samplePolygon(pent, cp);
    p2s::LayoutOptions greedy;
    greedy.pairing = p2s::Pairing::Greedy;
    const p2s::QuadLayout lg = p2s::buildQuadLayout(pl, cp, greedy);
    CHECK(lg.triangles == 3);
    CHECK(lg.paired == 1);
    CHECK(lg.quads.size() == 3);
    checkLayout(lg);
    const p2s::QuadLayout lp = p2s::buildQuadLayout(pl, cp, opt);
    CHECK(lp.triangles == 4);
    CHECK(lp.paired == 2);
    CHECK(lp.quads.size() == 2);
    CHECK(lp.boundary[0].size() == 6);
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
            for (int v : L.boundary[0])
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

    // Fewer than 3 corners: start vertices are added (circle without corners, pentagon with 2).
    {
        const p2s::Polyline c = circle(0, 0, 100, false);
        const p2s::QuadLayout lc = p2s::buildQuadLayout(c, {}, p2s::LayoutOptions());
        CHECK(lc.boundary[0].size() >= 3);
        checkLayout(lc);
        checkLayout(p2s::buildQuadLayout(pl, {0, 50}, p2s::LayoutOptions()));
    }

    // Holes: square 300 x 300 with a clockwise square hole (corners) and a round hole (none).
    {
        std::vector<int> co, ch;
        const p2s::Polyline outer = samplePolygon({{{0, 0}}, {{300, 0}}, {{300, 300}}, {{0, 300}}}, co);
        const p2s::Polyline square = samplePolygon({{{40, 40}}, {{40, 120}}, {{120, 120}}, {{120, 40}}}, ch);
        const p2s::Polyline round = circle(200, 200, 50, true);
        for (double z : {0.0, 40.0})
            for (p2s::Coarsen cm : {p2s::Coarsen::None, p2s::Coarsen::Chords})
        {
            p2s::LayoutOptions ho;
            ho.patchSize = z;
            ho.coarsen = cm;
            const p2s::QuadLayout L = p2s::buildQuadLayout({outer, square, round}, {co, ch, {}}, ho);
            checkLayout(L);
            CHECK(L.boundary.size() == 3);
            CHECK(L.boundary[1].size() >= 4 && L.boundary[2].size() >= 3);
            for (int c : ch) // hole corners are layout vertices
                CHECK(std::count_if(L.boundary[1].begin(), L.boundary[1].end(),
                                    [&](int v) { return L.verts[v].loopIndex == c; }) == 1);
            // Quads cover exactly the region bounded by the boundary polygons (holes clockwise).
            double polyArea = 0;
            for (const std::vector<int> & bl : L.boundary)
                for (size_t k = 0; k < bl.size(); ++k)
                {
                    const auto & a = L.verts[bl[k]].p, & b = L.verts[bl[(k + 1) % bl.size()]].p;
                    polyArea += 0.5 * (a[0] * b[1] - b[0] * a[1]);
                }
            CHECK_NEAR(layoutArea(L), polyArea, 1e-6 * polyArea);
            if (cm == p2s::Coarsen::None) // collapsed layouts have coarser boundary polygons
                CHECK_NEAR(polyArea, 90000.0 - 6400.0 - M_PI * 2500.0, 0.15 * M_PI * 2500.0);
            for (const auto & v : L.verts) // no vertex inside a hole
                CHECK(!(v.p[0] > 41 && v.p[0] < 119 && v.p[1] > 41 && v.p[1] < 119) &&
                      std::hypot(v.p[0] - 200, v.p[1] - 200) > 49);
            int steep = 0; // round hole: every vertex is reflex and must lie in >= 2 quads
            std::map<int, int> count;
            for (const auto & q : L.quads)
                for (int v : q) ++count[v];
            for (int v : L.boundary[2]) steep += count[v] < 2;
            CHECK(steep == 0);
        }
        CHECK_THROWS(p2s::buildQuadLayout({outer, square}, {co}, p2s::LayoutOptions()));
    }

    // Matching against greedy pairing (without coarsening): never more quads (greedy is a candidate),
    // still conforming and convex. The ring at patch size 80 pairs perfectly with matching, greedy
    // leaves triangles.
    {
        std::vector<int> co, ch;
        const p2s::Polyline outer = samplePolygon({{{0, 0}}, {{300, 0}}, {{300, 300}}, {{0, 300}}}, co);
        const p2s::Polyline square = samplePolygon({{{40, 40}}, {{40, 120}}, {{120, 120}}, {{120, 40}}}, ch);
        const p2s::Polyline round = circle(200, 200, 50, true);
        struct Case { std::vector<p2s::Polyline> loops; std::vector<std::vector<int>> corners; double z; };
        const std::vector<Case> cases = {{{pl}, {cp}, 60},
                                         {{l}, {cl}, 40},
                                         {{outer, square, round}, {co, ch, {}}, 40},
                                         {{circle(0, 0, 120, false), circle(0, 0, 60, true)}, {{}, {}}, 40}};
        for (const Case & c : cases)
        {
            p2s::LayoutOptions m, g;
            m.patchSize = g.patchSize = c.z;
            m.coarsen = g.coarsen = p2s::Coarsen::None;
            g.pairing = p2s::Pairing::Greedy;
            const p2s::QuadLayout lm = p2s::buildQuadLayout(c.loops, c.corners, m);
            const p2s::QuadLayout lgr = p2s::buildQuadLayout(c.loops, c.corners, g);
            checkLayout(lm);
            checkLayout(lgr);
            CHECK(lm.quads.size() <= lgr.quads.size());
        }
        p2s::LayoutOptions m, g;
        m.patchSize = g.patchSize = 80;
        m.coarsen = g.coarsen = p2s::Coarsen::None;
        g.pairing = p2s::Pairing::Greedy;
        const p2s::QuadLayout ring = p2s::buildQuadLayout(cases[3].loops, cases[3].corners, m);
        checkLayout(ring);
        CHECK(ring.triangles == 2 * ring.paired);
        CHECK(ring.quads.size() == static_cast<size_t>(ring.paired));
        CHECK(ring.quads.size() < p2s::buildQuadLayout(cases[3].loops, cases[3].corners, g).quads.size());
    }
    // Chord collapse: a square with a patch size collapses to 1 quad; an L-shape keeps its 6 corners
    // (3 quads); extra vertices stay; every collapsed layout is conforming and convex.
    {
        std::vector<int> cs;
        const p2s::Polyline sq = samplePolygon({{{0, 0}}, {{200, 0}}, {{200, 200}}, {{0, 200}}}, cs);
        p2s::LayoutOptions o;
        o.patchSize = 40;
        o.coarsen = p2s::Coarsen::None;
        const p2s::QuadLayout fine = p2s::buildQuadLayout(sq, cs, o);
        o.coarsen = p2s::Coarsen::Chords;
        const p2s::QuadLayout coarse = p2s::buildQuadLayout(sq, cs, o);
        CHECK(fine.quads.size() >= 16);
        CHECK(coarse.quads.size() == 1);
        checkLayout(coarse);

        const p2s::QuadLayout lc = p2s::buildQuadLayout(l, cl, o);
        CHECK(lc.quads.size() == 3);
        for (int c : cl)
            CHECK(std::count_if(lc.boundary[0].begin(), lc.boundary[0].end(),
                                [&](int v) { return lc.verts[v].loopIndex == c; }) == 1);
        checkLayout(lc);

        const std::vector<int> extra = {cs[0] + 50, cs[1] + 100};
        const p2s::QuadLayout le = p2s::buildQuadLayout({sq}, {cs}, o, {extra});
        for (int x : extra)
            CHECK(std::count_if(le.boundary[0].begin(), le.boundary[0].end(),
                                [&](int v) { return le.verts[v].loopIndex == x; }) == 1);
        CHECK(le.quads.size() < fine.quads.size());
        checkLayout(le);
    }
    return TEST_RESULT();
}
