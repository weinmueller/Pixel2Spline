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

// Corners, completed to at least 3 start vertices equally spaced by arc length; sorted.
std::vector<int> startVertices(const ArcLength & arc, std::vector<int> corners)
{
    if (corners.size() == 2)
    {
        const int a = corners[0], b = corners[1];
        corners.push_back(arc.forward(a, b) >= arc.forward(b, a) ? arc.advance(a, 0.5 * arc.forward(a, b))
                                                                 : arc.advance(b, 0.5 * arc.forward(b, a)));
    }
    else if (corners.size() < 2)
    {
        const int c = corners.empty() ? 0 : corners[0];
        const double len = arc.s.back();
        corners = {c, arc.advance(c, len / 3), arc.advance(c, 2 * len / 3)};
    }
    std::sort(corners.begin(), corners.end());
    corners.erase(std::unique(corners.begin(), corners.end()), corners.end());
    if (corners.size() < 3)
        throw std::runtime_error("boundary loop too short for a layout");
    return corners;
}

// Boundary vertex loop indices: start vertices, uniform side subdivision, sagitta refinement.
std::vector<int> boundaryIndices(const Polyline & loop, const ArcLength & arc, const std::vector<int> & starts,
                                 const LayoutOptions & opt)
{
    const std::vector<int> & corners = starts;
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

// Inside the first polygon and outside all others.
bool insideRegion(const std::vector<std::vector<Point2>> & polys, const Point2 & p)
{
    if (!insidePolygon(polys[0], p))
        return false;
    for (size_t h = 1; h < polys.size(); ++h)
        if (insidePolygon(polys[h], p)) return false;
    return true;
}

// The region: its loops and, per loop, the boundary vertices of the layout.
struct Region
{
    std::vector<Polyline>            loops;    ///< 0: outer, then holes
    std::vector<ArcLength>           arc;
    std::vector<std::set<int>>       corners;  ///< detected corners per loop
    std::vector<std::vector<int>>    bidx;     ///< boundary vertex loop indices per loop
    std::vector<std::vector<Point2>> pts;      ///< loop points per loop
    std::vector<std::vector<Point2>> polygons; ///< boundary polygon per loop

    double minDistToLoops(const Point2 & p) const
    {
        double d = 1e300;
        for (const auto & l : pts)
            for (const Point2 & q : l) d = std::min(d, dist(p, q));
        return d;
    }
    double minDistToPolygons(const Point2 & p) const
    {
        double d = 1e300;
        for (const auto & poly : polygons)
            for (size_t j = 0; j < poly.size(); ++j)
                d = std::min(d, segmentDistance(p, poly[j], poly[(j + 1) % poly.size()]));
        return d;
    }
};

std::vector<Point2> steinerPoints(const Region & R, double h)
{
    std::vector<Point2> out;
    if (h <= 0)
        return out;
    double x0 = 1e300, y0 = 1e300, x1 = -1e300, y1 = -1e300;
    for (const Point2 & p : R.pts[0])
    {
        x0 = std::min(x0, p[0]); x1 = std::max(x1, p[0]);
        y0 = std::min(y0, p[1]); y1 = std::max(y1, p[1]);
    }
    for (double y = y0 + 0.5 * h; y < y1; y += h)
        for (double x = x0 + 0.5 * h; x < x1; x += h)
        {
            const Point2 p = {x, y};
            if (insideRegion(R.pts, p) && R.minDistToLoops(p) >= 0.6 * h)
                out.push_back(p);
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

// One point inward from every forced boundary vertex (loop, loop index) that is convex in its
// boundary polygon, so that the vertex gets an interior edge (no ear tip). The point must lie inside
// both the region and its boundary polygons, away from them and from the other inward points;
// otherwise it is skipped (the caller then reports the vertex). Grid points too close to an inward
// point are dropped.
void addInwardPoints(const Region & R, const std::set<std::pair<int, int>> & forced, int window,
                     std::vector<Point2> & steiner)
{
    std::vector<Point2> inward;
    std::vector<double> radius;
    for (size_t l = 0; l < R.loops.size(); ++l)
    {
        const Polyline & loop = R.loops[l];
        const std::vector<Point2> & polygon = R.polygons[l];
        const int nb = static_cast<int>(polygon.size()), nl = static_cast<int>(loop.pts.size());
        for (int k = 0; k < nb; ++k)
        {
            const int i = R.bidx[l][k];
            if (!forced.count({static_cast<int>(l), i}))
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
            double dq = 1e300;
            for (size_t j = 0; j < inward.size(); ++j) dq = std::min(dq, dist(q, inward[j]) / std::min(d, radius[j]));
            if (!insideRegion(R.pts, q) || !insideRegion(R.polygons, q) || R.minDistToLoops(q) < 0.5 * d ||
                R.minDistToPolygons(q) < 0.25 * d || dq < 0.5)
                continue;
            inward.push_back(q);
            radius.push_back(d);
        }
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

bool convex(const QuadLayout & L, const std::array<int, 4> & q)
{
    for (int i = 0; i < 4; ++i)
        if (cross(L.verts[q[(i + 3) % 4]].p, L.verts[q[i]].p, L.verts[q[(i + 1) % 4]].p) <= 0)
            return false;
    return true;
}

void sortBoundary(QuadLayout & L, size_t loops)
{
    L.boundary.assign(loops, {});
    for (int v = 0; v < static_cast<int>(L.verts.size()); ++v)
        if (L.verts[v].loop >= 0) L.boundary[L.verts[v].loop].push_back(v);
    for (std::vector<int> & b : L.boundary)
        std::sort(b.begin(), b.end(), [&](int x, int y) { return L.verts[x].loopIndex < L.verts[y].loopIndex; });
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
            if (L.verts[v].loop >= 0 || nb[v].empty())
                continue;
            Point2 m = {0, 0};
            for (int w : nb[v]) { m[0] += old[w].p[0]; m[1] += old[w].p[1]; }
            L.verts[v].p = {m[0] / nb[v].size(), m[1] / nb[v].size()};
        }
        for (const auto & q : L.quads)
            if (!convex(L, q))
            {
                L.verts = old; // smoothing would make a quad non-convex
                return;
            }
    }
}

} // namespace

bool QuadLayout::isForwardBoundaryEdge(int a, int b) const
{
    const int l = verts[a].loop;
    if (l < 0 || verts[b].loop != l)
        return false;
    const std::vector<int> & bl = boundary[l];
    const int n = static_cast<int>(bl.size());
    const int i = static_cast<int>(std::find(bl.begin(), bl.end(), a) - bl.begin());
    return i < n && bl[(i + 1) % n] == b;
}

bool QuadLayout::isBoundaryEdge(int a, int b) const
{
    return isForwardBoundaryEdge(a, b) || isForwardBoundaryEdge(b, a);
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

// One layout attempt; inward points at the forced boundary vertices. Returns in failed the
// (loop, loop index) of steep boundary vertices that ended up in a single quad.
QuadLayout layoutAttempt(const Region & R, const LayoutOptions & opt, const std::set<std::pair<int, int>> & forced,
                         std::vector<std::pair<int, int>> & failed)
{
    // 1. Triangulate the boundary polygons with Steiner points.
    std::vector<Point2> steiner = steinerPoints(R, opt.patchSize);
    addInwardPoints(R, forced, opt.angleWindow, steiner);
    const std::vector<std::vector<Point2>> holes(R.polygons.begin() + 1, R.polygons.end());
    const TriMesh mesh = triangulateRegion(R.polygons[0], holes, steiner);

    QuadLayout L;
    for (size_t l = 0; l < R.loops.size(); ++l)
        for (int i : R.bidx[l])
            L.verts.push_back({mesh.pts[L.verts.size()], static_cast<int>(l), i});
    while (L.verts.size() < mesh.pts.size())
        L.verts.push_back({mesh.pts[L.verts.size()], -1, -1});
    sortBoundary(L, R.loops.size());
    L.triangles = static_cast<int>(mesh.tris.size());
    // Boundary vertices that must not be the corner between two boundary edges of one quad. Detected
    // corners only from 180 degrees on: below that, a single quad there is valid by choice of the corner.
    const auto steep = [&](int v) {
        const int l = L.verts[v].loop, i = L.verts[v].loopIndex;
        if (l < 0)
            return false;
        const double limit = R.corners[l].count(i) ? std::max(opt.maxBoundaryAngle, 180.0) : opt.maxBoundaryAngle;
        return boundaryAngle(R.loops[l], i, opt.angleWindow) > limit;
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
            const int l = L.verts[e.first].loop;
            int a = L.verts[e.first].loopIndex, b = L.verts[e.second].loopIndex;
            if (!L.isForwardBoundaryEdge(e.first, e.second)) std::swap(a, b); // walk forward from a to b
            m.loop = l;
            m.loopIndex = R.arc[l].advance(a, 0.5 * R.arc[l].forward(a, b));
            m.p = R.loops[l].pts[m.loopIndex];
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
        L.verts.push_back({c, -1, -1});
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
    sortBoundary(L, R.loops.size());

    // 5. Smooth interior vertices.
    smooth(L, opt.smoothIter);

    // 6. Steep boundary vertices need two quads, otherwise the patch corner there is degenerate.
    std::vector<int> count(L.verts.size(), 0);
    for (const auto & q : L.quads)
        for (int v : q) ++count[v];
    failed.clear();
    for (const std::vector<int> & bl : L.boundary)
        for (int v : bl)
            if (count[v] < 2 && steep(v))
                failed.emplace_back(L.verts[v].loop, L.verts[v].loopIndex);
    return L;
}

} // namespace

QuadLayout buildQuadLayout(const std::vector<Polyline> & loops, const std::vector<std::vector<int>> & corners,
                           const LayoutOptions & opt, const std::vector<std::vector<int>> & extra)
{
    if (loops.empty() || corners.size() != loops.size())
        throw std::runtime_error("layout needs one corner list per boundary loop");
    Region R;
    R.loops = loops;
    for (size_t l = 0; l < loops.size(); ++l)
    {
        R.arc.emplace_back(loops[l]);
        R.corners.emplace_back(corners[l].begin(), corners[l].end());
        R.bidx.push_back(boundaryIndices(loops[l], R.arc[l], startVertices(R.arc[l], corners[l]), opt));
        if (l < extra.size() && !extra[l].empty())
        {
            std::vector<int> & b = R.bidx[l];
            const int first = b.front();
            b.insert(b.end(), extra[l].begin(), extra[l].end());
            std::sort(b.begin(), b.end());
            b.erase(std::unique(b.begin(), b.end()), b.end());
            std::rotate(b.begin(), std::find(b.begin(), b.end(), first), b.end()); // keep the loop order's start
        }
        R.pts.push_back(loops[l].pts);
        R.polygons.emplace_back();
        for (int i : R.bidx[l]) R.polygons[l].push_back(loops[l].pts[i]);
    }

    // Add inward points only where a steep boundary vertex ended up in a single quad, then retry.
    std::set<std::pair<int, int>> forced;
    std::vector<std::pair<int, int>> failed;
    for (;;)
    {
        QuadLayout L = layoutAttempt(R, opt, forced, failed);
        const size_t before = forced.size();
        forced.insert(failed.begin(), failed.end());
        if (failed.empty())
            return L;
        if (forced.size() == before)
        {
            const Point2 & p = loops[failed.front().first].pts[failed.front().second];
            throw std::runtime_error("degenerate patch corner at boundary point (" + std::to_string(p[0]) + ", " +
                                     std::to_string(p[1]) + "); try a larger --max-boundary-angle or another --patch-size");
        }
    }
}

QuadLayout buildQuadLayout(const Polyline & loop, const std::vector<int> & corners, const LayoutOptions & opt)
{
    return buildQuadLayout(std::vector<Polyline>{loop}, std::vector<std::vector<int>>{corners}, opt);
}

} // namespace p2s
