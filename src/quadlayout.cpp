#include "quadlayout.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

namespace p2s
{

namespace
{

using EdgeKey = std::pair<int, int>;

EdgeKey key(int a, int b) { return {std::min(a, b), std::max(a, b)}; }

double cross(const Point2 & o, const Point2 & a, const Point2 & b)
{
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
}

double dist(const Point2 & a, const Point2 & b) { return std::hypot(a[0] - b[0], a[1] - b[1]); }

// Arc length along the closed loop.
struct ArcLength
{
    std::vector<double> s; // s[i]: length from point 0 to point i; s[n]: total
    explicit ArcLength(const Polyline & loop)
    {
        const size_t n = loop.pts.size();
        s.assign(n + 1, 0);
        for (size_t i = 1; i <= n; ++i)
            s[i] = s[i - 1] + dist(loop.pts[i - 1], loop.pts[i % n]);
    }
    int n() const { return static_cast<int>(s.size()) - 1; }
    double forward(int i, int j) const { return j > i ? s[j] - s[i] : s[n()] - s[i] + s[j]; }
    // Loop index at forward arc length len from i (nearest point).
    int advance(int i, double len) const
    {
        int k = i;
        while (forward(i, (k + 1) % n()) < len && (k + 1) % n() != i) k = (k + 1) % n();
        const int k1 = (k + 1) % n();
        return std::abs(forward(i, k1) - len) < std::abs(forward(i, k) - len) ? k1 : k;
    }
};

double segmentDistance(const Point2 & p, const Point2 & a, const Point2 & b)
{
    const double dx = b[0] - a[0], dy = b[1] - a[1], l2 = dx * dx + dy * dy;
    double t = l2 > 0 ? ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2 : 0;
    t = std::min(1.0, std::max(0.0, t));
    return std::hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy);
}

// Angle (degrees) between the tangents at the ends of the loop piece a -> b, each a chord over at most
// window points into the piece (fewer on short pieces).
double edgeTurn(const Polyline & loop, int a, int b, int window)
{
    const int n = static_cast<int>(loop.pts.size());
    const int len = ((b - a) % n + n) % n;
    const int w = std::min(window, len / 2);
    if (w < 1)
        return 0;
    const Point2 & a1 = loop.pts[(a + w) % n], & b1 = loop.pts[((b - w) % n + n) % n];
    const Point2 & pa = loop.pts[a], & pb = loop.pts[b];
    const double ux = a1[0] - pa[0], uy = a1[1] - pa[1], vx = pb[0] - b1[0], vy = pb[1] - b1[1];
    return std::abs(std::atan2(ux * vy - uy * vx, ux * vx + uy * vy)) * 180.0 / M_PI;
}

// Boundary vertex loop indices: corners, uniform side subdivision, sagitta refinement.
std::vector<int> boundaryIndices(const Polyline & loop, const ArcLength & arc, const std::vector<int> & corners,
                                 const LayoutOptions & opt)
{
    std::vector<int> out;
    std::function<void(int, int)> refine = [&](int a, int b) {
        const double chord = dist(loop.pts[a], loop.pts[b]);
        double dev = 0;
        for (int i = (a + 1) % arc.n(); i != b; i = (i + 1) % arc.n())
            dev = std::max(dev, segmentDistance(loop.pts[i], loop.pts[a], loop.pts[b]));
        const int m = arc.advance(a, 0.5 * arc.forward(a, b));
        if ((dev > opt.maxSagitta * chord || edgeTurn(loop, a, b, opt.angleWindow) > opt.maxEdgeTurn) && m != a && m != b)
        {
            refine(a, m);
            refine(m, b);
        }
        else
            out.push_back(a);
    };

    const int nc = static_cast<int>(corners.size());
    for (int c = 0; c < nc; ++c)
    {
        const int a = corners[c], b = corners[(c + 1) % nc];
        const double len = arc.forward(a, b);
        const int k = opt.patchSize > 0 ? std::max(1, static_cast<int>(std::lround(len / opt.patchSize))) : 1;
        std::vector<int> pts = {a};
        for (int j = 1; j < k; ++j) pts.push_back(arc.advance(a, len * j / k));
        pts.push_back(b);
        for (size_t j = 0; j + 1 < pts.size(); ++j)
            if (pts[j] != pts[j + 1]) refine(pts[j], pts[j + 1]);
    }
    return out;
}

bool insidePolygon(const std::vector<Point2> & poly, const Point2 & p)
{
    bool in = false;
    const size_t n = poly.size();
    for (size_t i = 0, j = n - 1; i < n; j = i++)
    {
        const Point2 & a = poly[i];
        const Point2 & b = poly[j];
        if ((a[1] > p[1]) != (b[1] > p[1]) && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0])
            in = !in;
    }
    return in;
}

bool insideLoop(const Polyline & loop, const Point2 & p) { return insidePolygon(loop.pts, p); }

std::vector<Point2> steinerPoints(const Polyline & loop, double h)
{
    std::vector<Point2> out;
    if (h <= 0)
        return out;
    double x0 = 1e300, y0 = 1e300, x1 = -1e300, y1 = -1e300;
    for (const Point2 & p : loop.pts)
    {
        x0 = std::min(x0, p[0]); x1 = std::max(x1, p[0]);
        y0 = std::min(y0, p[1]); y1 = std::max(y1, p[1]);
    }
    for (double y = y0 + 0.5 * h; y < y1; y += h)
        for (double x = x0 + 0.5 * h; x < x1; x += h)
        {
            const Point2 p = {x, y};
            if (!insideLoop(loop, p))
                continue;
            double d = 1e300;
            for (const Point2 & q : loop.pts) d = std::min(d, dist(p, q));
            if (d >= 0.6 * h) out.push_back(p);
        }
    return out;
}

// Quality of a quad in [0,1]: worst corner angle deviation from 90 degrees; <= 0 if not convex.
double quadQuality(const std::array<Point2, 4> & q)
{
    double worst = 1;
    for (int i = 0; i < 4; ++i)
    {
        const Point2 & p = q[(i + 3) % 4], & c = q[i], & n = q[(i + 1) % 4];
        if (cross(p, c, n) <= 0)
            return 0;
        const double ux = p[0] - c[0], uy = p[1] - c[1], vx = n[0] - c[0], vy = n[1] - c[1];
        const double ang = std::acos(std::max(-1.0, std::min(1.0, (ux * vx + uy * vy) /
                                                                   (std::hypot(ux, uy) * std::hypot(vx, vy)))));
        worst = std::min(worst, 1 - std::abs(ang - M_PI / 2) / (M_PI / 2));
    }
    return worst;
}

// One point inward from every forced boundary vertex (loop index) that is convex in the polygon,
// so that the vertex gets an interior edge (no ear tip). The point must lie inside both the loop and
// the boundary polygon, away from them and from the other inward points; otherwise it is skipped
// (the caller then reports the vertex). Grid points too close to an inward point are dropped.
void addInwardPoints(const Polyline & loop, const std::vector<int> & bidx, const std::set<int> & forced,
                     int window, std::vector<Point2> & steiner)
{
    const int nb = static_cast<int>(bidx.size()), nl = static_cast<int>(loop.pts.size());
    std::vector<Point2> polygon;
    for (int i : bidx) polygon.push_back(loop.pts[i]);
    std::vector<Point2> inward;
    std::vector<double> radius;
    for (int k = 0; k < nb; ++k)
    {
        const int i = bidx[k];
        if (!forced.count(i))
            continue;
        const Point2 & p = loop.pts[i];
        const Point2 & prev = polygon[(k + nb - 1) % nb], & next = polygon[(k + 1) % nb];
        if (cross(prev, p, next) <= 0)
            continue; // reflex in the polygon: cannot be an ear tip
        // Tangent over the smoothed window (pixel staircases make direct neighbours unreliable).
        const Point2 & a = loop.pts[((i - window) % nl + nl) % nl], & c = loop.pts[(i + window) % nl];
        const double tl = dist(a, c);
        if (tl <= 0)
            continue;
        const double d = 0.5 * std::min(dist(p, prev), dist(p, next));
        const Point2 q = {p[0] - d * (c[1] - a[1]) / tl, p[1] + d * (c[0] - a[0]) / tl}; // left of the tangent
        double dl = 1e300, dc = 1e300, dq = 1e300;
        for (const Point2 & r : loop.pts) dl = std::min(dl, dist(q, r));
        for (int j = 0; j < nb; ++j) dc = std::min(dc, segmentDistance(q, polygon[j], polygon[(j + 1) % nb]));
        for (size_t j = 0; j < inward.size(); ++j) dq = std::min(dq, dist(q, inward[j]) / std::min(d, radius[j]));
        if (!insideLoop(loop, q) || !insidePolygon(polygon, q) || dl < 0.5 * d || dc < 0.25 * d || dq < 0.5)
            continue;
        inward.push_back(q);
        radius.push_back(d);
    }
    std::vector<Point2> kept;
    for (const Point2 & g : steiner)
    {
        bool near = false;
        for (size_t j = 0; j < inward.size() && !near; ++j) near = dist(g, inward[j]) < radius[j];
        if (!near) kept.push_back(g);
    }
    kept.insert(kept.end(), inward.begin(), inward.end());
    steiner = std::move(kept);
}

double signedArea(const QuadLayout & L, const std::array<int, 4> & q)
{
    double a = 0;
    for (int i = 0; i < 4; ++i)
    {
        const Point2 & p = L.verts[q[i]].p, & r = L.verts[q[(i + 1) % 4]].p;
        a += p[0] * r[1] - r[0] * p[1];
    }
    return 0.5 * a;
}

void sortBoundary(QuadLayout & L)
{
    L.boundary.clear();
    for (int v = 0; v < static_cast<int>(L.verts.size()); ++v)
        if (L.verts[v].loopIndex >= 0) L.boundary.push_back(v);
    std::sort(L.boundary.begin(), L.boundary.end(),
              [&](int a, int b) { return L.verts[a].loopIndex < L.verts[b].loopIndex; });
}

void smooth(QuadLayout & L, int iterations)
{
    std::vector<std::set<int>> nb(L.verts.size());
    for (const auto & q : L.quads)
        for (int i = 0; i < 4; ++i)
        {
            nb[q[i]].insert(q[(i + 1) % 4]);
            nb[q[(i + 1) % 4]].insert(q[i]);
        }
    for (int it = 0; it < iterations; ++it)
    {
        const std::vector<LayoutVertex> old = L.verts;
        for (size_t v = 0; v < L.verts.size(); ++v)
        {
            if (L.verts[v].loopIndex >= 0 || nb[v].empty())
                continue;
            Point2 m = {0, 0};
            for (int w : nb[v]) { m[0] += old[w].p[0]; m[1] += old[w].p[1]; }
            L.verts[v].p = {m[0] / nb[v].size(), m[1] / nb[v].size()};
        }
        for (const auto & q : L.quads)
            if (signedArea(L, q) <= 0)
            {
                L.verts = old; // smoothing would fold a quad
                return;
            }
    }
}

} // namespace

bool QuadLayout::isBoundaryEdge(int a, int b) const
{
    const int n = static_cast<int>(boundary.size());
    const auto ia = std::find(boundary.begin(), boundary.end(), a);
    const auto ib = std::find(boundary.begin(), boundary.end(), b);
    if (ia == boundary.end() || ib == boundary.end())
        return false;
    const int i = static_cast<int>(ia - boundary.begin()), j = static_cast<int>(ib - boundary.begin());
    return j == (i + 1) % n || i == (j + 1) % n;
}

double boundaryAngle(const Polyline & loop, int i, int window)
{
    const int n = static_cast<int>(loop.pts.size());
    const Point2 & a = loop.pts[((i - window) % n + n) % n], & p = loop.pts[i], & c = loop.pts[(i + window) % n];
    const double ux = p[0] - a[0], uy = p[1] - a[1], vx = c[0] - p[0], vy = c[1] - p[1];
    const double turn = std::atan2(ux * vy - uy * vx, ux * vx + uy * vy); // > 0: left turn (convex)
    return 180.0 - turn * 180.0 / M_PI;
}

Polyline loopPiece(const Polyline & loop, int i, int j)
{
    const int n = static_cast<int>(loop.pts.size());
    Polyline piece;
    for (int k = i;; k = (k + 1) % n)
    {
        piece.pts.push_back(loop.pts[k]);
        if (k == j) break;
    }
    return piece;
}

namespace
{

// One layout attempt; inward points at the forced boundary vertices. Returns in failed the loop
// indices of steep boundary vertices that ended up in a single quad.
QuadLayout layoutAttempt(const Polyline & loop, const ArcLength & arc, const std::vector<int> & bidx,
                         const std::set<int> & corners, const LayoutOptions & opt, const std::set<int> & forced,
                         std::vector<int> & failed)
{
    // 1. Triangulate the boundary polygon with Steiner points.
    std::vector<Point2> polygon;
    for (int i : bidx) polygon.push_back(loop.pts[i]);
    std::vector<Point2> steiner = steinerPoints(loop, opt.patchSize);
    addInwardPoints(loop, bidx, forced, opt.angleWindow, steiner);
    const TriMesh mesh = triangulatePolygon(polygon, steiner);

    QuadLayout L;
    for (size_t v = 0; v < mesh.pts.size(); ++v)
        L.verts.push_back({mesh.pts[v], v < bidx.size() ? bidx[v] : -1});
    sortBoundary(L);
    L.triangles = static_cast<int>(mesh.tris.size());
    // Boundary vertices that must not be the corner between two boundary edges of one quad. Detected
    // corners only from 180 degrees on: below that, a single quad there is valid by choice of the corner.
    const auto steep = [&](int v) {
        const int i = L.verts[v].loopIndex;
        if (i < 0)
            return false;
        const double limit = corners.count(i) ? std::max(opt.maxBoundaryAngle, 180.0) : opt.maxBoundaryAngle;
        return boundaryAngle(loop, i, opt.angleWindow) > limit;
    };

    // 2. Greedy pairing of adjacent triangles by quad quality.
    std::map<EdgeKey, std::vector<int>> edgeTris;
    for (int t = 0; t < L.triangles; ++t)
        for (int i = 0; i < 3; ++i)
            edgeTris[key(mesh.tris[t][i], mesh.tris[t][(i + 1) % 3])].push_back(t);

    struct Pair { double quality; int t1, t2; std::array<int, 4> quad; };
    std::vector<Pair> pairs;
    for (const auto & [e, ts] : edgeTris)
    {
        if (ts.size() != 2)
            continue;
        const auto & t1 = mesh.tris[ts[0]];
        const auto & t2 = mesh.tris[ts[1]];
        // t1 runs u -> v -> w1, t2 runs v -> u -> w2; quad u, w2, v, w1.
        int r = 0;
        while (key(t1[r], t1[(r + 1) % 3]) != e) ++r;
        const int u = t1[r], v = t1[(r + 1) % 3], w1 = t1[(r + 2) % 3];
        int w2 = -1;
        for (int x : t2) if (x != u && x != v) w2 = x;
        const std::array<int, 4> q = {u, w2, v, w1};
        const double quality = quadQuality({L.verts[q[0]].p, L.verts[q[1]].p, L.verts[q[2]].p, L.verts[q[3]].p});
        bool flat = false; // two boundary edges of the quad meet at a steep boundary vertex
        for (int i = 0; i < 4; ++i)
            flat = flat || (steep(q[i]) && L.isBoundaryEdge(q[(i + 3) % 4], q[i]) && L.isBoundaryEdge(q[i], q[(i + 1) % 4]));
        if (quality > 0 && !flat)
            pairs.push_back({quality, ts[0], ts[1], q});
    }
    std::stable_sort(pairs.begin(), pairs.end(), [](const Pair & a, const Pair & b) { return a.quality > b.quality; });
    std::vector<char> used(L.triangles, 0);
    std::vector<std::array<int, 4>> quads;
    for (const Pair & p : pairs)
        if (!used[p.t1] && !used[p.t2])
        {
            used[p.t1] = used[p.t2] = 1;
            quads.push_back(p.quad);
        }
    L.paired = static_cast<int>(quads.size());

    // 3. Mark edges to split: all edges of unpaired triangles, propagated to opposite quad edges.
    std::set<EdgeKey> marked;
    std::vector<std::array<int, 3>> tris;
    for (int t = 0; t < L.triangles; ++t)
        if (!used[t])
        {
            tris.push_back(mesh.tris[t]);
            for (int i = 0; i < 3; ++i) marked.insert(key(mesh.tris[t][i], mesh.tris[t][(i + 1) % 3]));
        }
    for (bool changed = true; changed;)
    {
        changed = false;
        for (const auto & q : quads)
            for (int i = 0; i < 4; ++i)
                if (marked.count(key(q[i], q[(i + 1) % 4])) &&
                    marked.insert(key(q[(i + 2) % 4], q[(i + 3) % 4])).second)
                    changed = true;
    }

    // 4. Split marked edges at their midpoint (on the loop for boundary edges).
    std::map<EdgeKey, int> mid;
    for (const EdgeKey & e : marked)
    {
        LayoutVertex m;
        if (L.isBoundaryEdge(e.first, e.second))
        {
            int a = L.verts[e.first].loopIndex, b = L.verts[e.second].loopIndex;
            const int na = static_cast<int>(L.boundary.size());
            const int ia = static_cast<int>(std::find(L.boundary.begin(), L.boundary.end(), e.first) - L.boundary.begin());
            if (L.boundary[(ia + 1) % na] != e.second) std::swap(a, b); // walk forward from a to b
            m.loopIndex = arc.advance(a, 0.5 * arc.forward(a, b));
            m.p = loop.pts[m.loopIndex];
        }
        else
        {
            const Point2 & a = L.verts[e.first].p, & b = L.verts[e.second].p;
            m.p = {0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])};
        }
        mid[e] = static_cast<int>(L.verts.size());
        L.verts.push_back(m);
    }
    const auto M = [&](int a, int b) { return mid.at(key(a, b)); };
    const auto addCentre = [&](const std::vector<int> & vs) {
        Point2 c = {0, 0};
        for (int v : vs) { c[0] += L.verts[v].p[0] / vs.size(); c[1] += L.verts[v].p[1] / vs.size(); }
        L.verts.push_back({c, -1});
        return static_cast<int>(L.verts.size()) - 1;
    };

    for (const auto & t : tris)
    {
        const int a = t[0], b = t[1], c = t[2];
        const int g = addCentre({a, b, c});
        L.quads.push_back({a, M(a, b), g, M(c, a)});
        L.quads.push_back({b, M(b, c), g, M(a, b)});
        L.quads.push_back({c, M(c, a), g, M(b, c)});
    }
    for (const auto & q : quads)
    {
        const bool s02 = marked.count(key(q[0], q[1])) > 0, s13 = marked.count(key(q[1], q[2])) > 0;
        if (s02 && s13)
        {
            const int m0 = M(q[0], q[1]), m1 = M(q[1], q[2]), m2 = M(q[2], q[3]), m3 = M(q[3], q[0]);
            const int c = addCentre({q[0], q[1], q[2], q[3]});
            L.quads.push_back({q[0], m0, c, m3});
            L.quads.push_back({m0, q[1], m1, c});
            L.quads.push_back({c, m1, q[2], m2});
            L.quads.push_back({m3, c, m2, q[3]});
        }
        else if (s02)
        {
            const int m0 = M(q[0], q[1]), m2 = M(q[2], q[3]);
            L.quads.push_back({q[0], m0, m2, q[3]});
            L.quads.push_back({m0, q[1], q[2], m2});
        }
        else if (s13)
        {
            const int m1 = M(q[1], q[2]), m3 = M(q[3], q[0]);
            L.quads.push_back({q[0], q[1], m1, m3});
            L.quads.push_back({m3, m1, q[2], q[3]});
        }
        else
            L.quads.push_back(q);
    }
    sortBoundary(L);

    // 5. Smooth interior vertices.
    smooth(L, opt.smoothIter);

    // 6. Steep boundary vertices need two quads, otherwise the patch corner there is degenerate.
    std::vector<int> count(L.verts.size(), 0);
    for (const auto & q : L.quads)
        for (int v : q) ++count[v];
    failed.clear();
    for (int v : L.boundary)
        if (count[v] < 2 && steep(v))
            failed.push_back(L.verts[v].loopIndex);
    return L;
}

} // namespace

QuadLayout buildQuadLayout(const Polyline & loop, const std::vector<int> & corners, const LayoutOptions & opt)
{
    if (corners.size() < 3)
        throw std::runtime_error("a multipatch layout needs at least 3 corners, found " +
                                 std::to_string(corners.size()));
    const ArcLength arc(loop);
    const std::vector<int> bidx = boundaryIndices(loop, arc, corners, opt);
    const std::set<int> cornerSet(corners.begin(), corners.end());

    // Add inward points only where a steep boundary vertex ended up in a single quad, then retry.
    std::set<int> forced;
    std::vector<int> failed;
    for (;;)
    {
        QuadLayout L = layoutAttempt(loop, arc, bidx, cornerSet, opt, forced, failed);
        const size_t before = forced.size();
        forced.insert(failed.begin(), failed.end());
        if (failed.empty())
            return L;
        if (forced.size() == before)
        {
            const Point2 & p = loop.pts[failed.front()];
            throw std::runtime_error("degenerate patch corner at boundary point (" + std::to_string(p[0]) + ", " +
                                     std::to_string(p[1]) + "); try a larger --max-boundary-angle or another --patch-size");
        }
    }
}

} // namespace p2s
