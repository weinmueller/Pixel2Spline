#include "quadlayout.h"

#include "matching.h"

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

// The loop piece a -> b deviates from its chord by more than opt.maxSagitta times its length, or turns
// by more than opt.maxEdgeTurn.
bool tooCurved(const Polyline & loop, int a, int b, const LayoutOptions & opt)
{
    const int n = static_cast<int>(loop.pts.size());
    const double chord = dist(loop.pts[a], loop.pts[b]);
    double dev = 0;
    for (int i = (a + 1) % n; i != b; i = (i + 1) % n)
        dev = std::max(dev, segmentDistance(loop.pts[i], loop.pts[a], loop.pts[b]));
    return dev > opt.maxSagitta * chord || edgeTurn(loop, a, b, opt.angleWindow) > opt.maxEdgeTurn;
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
        const int m = arc.advance(a, 0.5 * arc.forward(a, b));
        if (tooCurved(loop, a, b, opt) && m != a && m != b)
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
    std::vector<std::set<int>>       pinned;   ///< corners and extra vertices per loop (never collapsed)
    std::vector<std::vector<int>>    bidx;     ///< boundary vertex loop indices per loop
    std::vector<std::vector<Point2>> pts;      ///< loop points per loop
    std::vector<std::vector<Point2>> polygons; ///< boundary polygon per loop

    /// Adds a boundary vertex at the arc-length middle of the edge from bidx[l][k] to the next one.
    void splitEdge(size_t l, size_t k)
    {
        std::vector<int> & b = bidx[l];
        const int a = b[k], c = b[(k + 1) % b.size()], m = arc[l].advance(a, 0.5 * arc[l].forward(a, c));
        if (m == a || m == c)
            return;
        b.insert(b.begin() + k + 1, m);
        polygons[l].insert(polygons[l].begin() + k + 1, loops[l].pts[m]);
    }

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

// Boundary vertex that must not be the corner between two boundary edges of one quad. Detected corners
// only from 180 degrees on: below that, a single quad there is valid by choice of the corner.
bool steepVertex(const Region & R, const LayoutOptions & opt, const LayoutVertex & v)
{
    if (v.loop < 0)
        return false;
    const double limit = R.corners[v.loop].count(v.loopIndex) ? std::max(opt.maxBoundaryAngle, 180.0) : opt.maxBoundaryAngle;
    return boundaryAngle(R.loops[v.loop], v.loopIndex, opt.angleWindow) > limit;
}

// One layout attempt; inward points at the forced boundary vertices. Returns in failed the
// (loop, loop index) of steep boundary vertices that ended up in a single quad, in splits the
// (loop, loop index of the start) of the boundary edges of unpaired triangles.
QuadLayout layoutAttempt(const Region & R, const LayoutOptions & opt, const std::set<std::pair<int, int>> & forced,
                         std::vector<std::pair<int, int>> & failed, std::vector<std::pair<int, int>> & splits)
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
    const auto steep = [&](int v) { return steepVertex(R, opt, L.verts[v]); };

    // 2. Pair adjacent triangles into quads (matching or greedy by quad quality).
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
    std::vector<char> used(L.triangles, 0);
    std::vector<std::array<int, 4>> quads;
    const auto take = [&](const Pair & p) {
        used[p.t1] = used[p.t2] = 1;
        quads.push_back(p.quad);
    };
    if (opt.pairing == Pairing::Matching)
    {
        // Max-cardinality matching on the dual graph; integer weights keep the blossom duals exact.
        std::vector<WeightedEdge> dual;
        std::map<EdgeKey, size_t> pairOf;
        for (size_t k = 0; k < pairs.size(); ++k)
        {
            dual.push_back({pairs[k].t1, pairs[k].t2, 1 + std::llround(1e6 * pairs[k].quality)});
            pairOf[key(pairs[k].t1, pairs[k].t2)] = k;
        }
        const std::vector<int> mate = maxWeightMatching(L.triangles, dual, true);
        for (int t = 0; t < L.triangles; ++t)
            if (mate[t] > t) take(pairs[pairOf.at(key(t, mate[t]))]);
    }
    else
    {
        std::stable_sort(pairs.begin(), pairs.end(), [](const Pair & a, const Pair & b) { return a.quality > b.quality; });
        for (const Pair & p : pairs)
            if (!used[p.t1] && !used[p.t2]) take(p);
    }
    L.paired = static_cast<int>(quads.size());
    splits.clear();
    const auto loopStep = [&](int v, int dir) { // neighbour of boundary vertex v along its loop
        const std::vector<int> & bl = L.boundary[L.verts[v].loop];
        const int n = static_cast<int>(bl.size());
        const int k = static_cast<int>(std::find(bl.begin(), bl.end(), v) - bl.begin());
        return bl[((k + dir) % n + n) % n];
    };
    for (int t = 0; t < L.triangles; ++t)
        for (int i = 0; i < 3 && !used[t]; ++i)
        {
            int a = mesh.tris[t][i], b = mesh.tris[t][(i + 1) % 3];
            const int c = mesh.tris[t][(i + 2) % 3];
            if (!L.isBoundaryEdge(a, b))
                continue;
            if (steep(c) && !L.isBoundaryEdge(a, c) && !L.isBoundaryEdge(b, c))
            {
                // Apex on a boundary too: that side is too coarse; split its edge nearer to a-b.
                const Point2 m = {0.5 * (L.verts[a].p[0] + L.verts[b].p[0]), 0.5 * (L.verts[a].p[1] + L.verts[b].p[1])};
                const int cp = loopStep(c, -1), cn = loopStep(c, 1);
                if (dist(L.verts[cp].p, m) < dist(L.verts[cn].p, m)) { a = cp; b = c; }
                else { a = c; b = cn; }
            }
            const int s = L.isForwardBoundaryEdge(a, b) ? a : b;
            splits.emplace_back(L.verts[s].loop, L.verts[s].loopIndex);
        }

    // 3. Mark edges to split. A triangle with one split (interior) edge becomes one quad, with three
    // it becomes three quads; splits propagate to the opposite edges of quads (chords). Each unpaired
    // triangle starts one chord, ending in another unpaired triangle or at the boundary.
    std::set<EdgeKey> marked;
    std::vector<std::array<int, 3>> tris;
    std::map<EdgeKey, int> triOfEdge; // edge -> index into tris
    for (int t = 0; t < L.triangles; ++t)
        if (!used[t])
        {
            for (int i = 0; i < 3; ++i) triOfEdge[key(mesh.tris[t][i], mesh.tris[t][(i + 1) % 3])] = static_cast<int>(tris.size());
            tris.push_back(mesh.tris[t]);
        }
    std::map<EdgeKey, std::vector<int>> edgeQuads;
    for (int k = 0; k < static_cast<int>(quads.size()); ++k)
        for (int i = 0; i < 4; ++i) edgeQuads[key(quads[k][i], quads[k][(i + 1) % 4])].push_back(k);
    // Chord from edge e of triangle i: (length in quads, end triangle or -1 at the boundary, its edge).
    struct Chord { int len, i; EdgeKey e; int j; EdgeKey ej; };
    std::vector<Chord> chords;
    for (int i = 0; i < static_cast<int>(tris.size()); ++i)
        for (int r = 0; r < 3; ++r)
        {
            const EdgeKey e = key(tris[i][r], tris[i][(r + 1) % 3]);
            if (L.isBoundaryEdge(e.first, e.second))
                continue;
            EdgeKey cur = e;
            int prev = -1, len = 0;
            for (;;)
            {
                const auto t = triOfEdge.find(cur);
                if (len > 0 && t != triOfEdge.end())
                {
                    if (t->second != i) chords.push_back({len, i, e, t->second, cur});
                    break;
                }
                const auto qs = edgeQuads.find(cur);
                int q = -1;
                if (qs != edgeQuads.end())
                    for (int k : qs->second) if (k != prev) q = k;
                if (q < 0)
                {
                    if (len > 0) chords.push_back({len, i, e, -1, cur}); // reached the boundary
                    break;
                }
                if (++len > static_cast<int>(quads.size()))
                    break; // closed chord
                int s = 0;
                while (key(quads[q][s], quads[q][(s + 1) % 4]) != cur) ++s;
                cur = key(quads[q][(s + 2) % 4], quads[q][(s + 3) % 4]);
                prev = q;
            }
        }
    // Each triangle splits one chosen interior edge (-1: all three); the splits propagate through the
    // quads, and a triangle left with two split edges gets the third as well. Returns the quad count.
    const auto resolve = [&](const std::vector<int> & choice) {
        marked.clear();
        std::vector<EdgeKey> work;
        const auto mark = [&](const EdgeKey & e) { if (marked.insert(e).second) work.push_back(e); };
        for (size_t i = 0; i < tris.size(); ++i)
            for (int r = 0; r < 3; ++r)
                if (choice[i] < 0 || choice[i] == r) mark(key(tris[i][r], tris[i][(r + 1) % 3]));
        for (bool changed = true; changed;)
        {
            while (!work.empty())
            {
                const EdgeKey e = work.back();
                work.pop_back();
                const auto qs = edgeQuads.find(e);
                if (qs == edgeQuads.end())
                    continue;
                for (int k : qs->second)
                {
                    const auto & q = quads[k];
                    int s = 0;
                    while (key(q[s], q[(s + 1) % 4]) != e) ++s;
                    mark(key(q[(s + 2) % 4], q[(s + 3) % 4]));
                }
            }
            changed = false;
            for (const auto & t : tris)
                if (marked.count(key(t[0], t[1])) + marked.count(key(t[1], t[2])) + marked.count(key(t[2], t[0])) == 2)
                {
                    for (int r = 0; r < 3; ++r) mark(key(t[r], t[(r + 1) % 3]));
                    changed = true;
                }
        }
        size_t n = 0;
        for (const auto & q : quads)
            n += size_t(1) << (marked.count(key(q[0], q[1])) + marked.count(key(q[1], q[2])));
        for (const auto & t : tris)
            n += marked.count(key(t[0], t[1])) + marked.count(key(t[1], t[2])) + marked.count(key(t[2], t[0]));
        return n;
    };
    const auto edgeIndex = [&](int i, const EdgeKey & e) {
        int r = 0;
        while (key(tris[i][r], tris[i][(r + 1) % 3]) != e) ++r;
        return r;
    };
    // Start: greedy over the chords (between triangles first, or by split quads per triangle; the better
    // of both), then change single choices while the quad count drops.
    const auto greedy = [&](std::vector<Chord> order, bool byCost) {
        std::stable_sort(order.begin(), order.end(), [byCost](const Chord & a, const Chord & b) {
            if (byCost)
                return (a.j < 0 ? 2 : 1) * a.len < (b.j < 0 ? 2 : 1) * b.len;
            return (a.j < 0) != (b.j < 0) ? a.j >= 0 : a.len < b.len;
        });
        std::vector<int> choice(tris.size(), -1);
        for (const Chord & c : order)
            if (choice[c.i] < 0 && (c.j < 0 || choice[c.j] < 0))
            {
                choice[c.i] = edgeIndex(c.i, c.e);
                if (c.j >= 0) choice[c.j] = edgeIndex(c.j, c.ej);
            }
        return choice;
    };
    std::vector<std::vector<int>> options(tris.size());
    for (const Chord & c : chords)
    {
        const int r = edgeIndex(c.i, c.e);
        if (std::find(options[c.i].begin(), options[c.i].end(), r) == options[c.i].end()) options[c.i].push_back(r);
    }
    std::vector<int> choice = greedy(chords, false);
    size_t best = resolve(choice);
    {
        const std::vector<int> other = greedy(chords, true);
        const size_t n = resolve(other);
        if (n < best) { best = n; choice = other; }
    }
    for (bool improved = true; improved;)
    {
        improved = false;
        for (size_t i = 0; i < tris.size(); ++i)
            for (int r : options[i])
            {
                if (r == choice[i])
                    continue;
                const int old = choice[i];
                choice[i] = r;
                const size_t n = resolve(choice);
                if (n < best) { best = n; improved = true; }
                else choice[i] = old;
            }
    }
    resolve(choice);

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
        int r = 0;
        while (r < 3 && !marked.count(key(t[r], t[(r + 1) % 3]))) ++r;
        if (r < 3 && !marked.count(key(t[(r + 1) % 3], t[(r + 2) % 3])))
        {
            // One split edge: quad a, m, b, c (straight at m until smoothing moves m away from b).
            const int a = t[r], b = t[(r + 1) % 3], c = t[(r + 2) % 3];
            L.quads.push_back({a, M(a, b), b, c});
            continue;
        }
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

// Quad strip: quads connected through opposite edges, and the crossed edges (rungs).
struct Strip
{
    std::vector<int>     quads;
    std::vector<EdgeKey> rungs;
    bool                 simple = true; ///< false if the strip crosses itself
};

std::vector<Strip> strips(const QuadLayout & L)
{
    const int nq = static_cast<int>(L.quads.size());
    std::map<EdgeKey, std::vector<int>> edgeQuads;
    for (int k = 0; k < nq; ++k)
        for (int i = 0; i < 4; ++i) edgeQuads[key(L.quads[k][i], L.quads[k][(i + 1) % 4])].push_back(k);
    const auto edge = [&](int k, int s) { return key(L.quads[k][s % 4], L.quads[k][(s + 1) % 4]); };
    std::vector<std::array<char, 2>> seen(nq, {0, 0});
    std::vector<Strip> out;
    for (int k0 = 0; k0 < nq; ++k0)
        for (int d = 0; d < 2; ++d)
        {
            if (seen[k0][d])
                continue;
            Strip S;
            std::set<int> in = {k0};
            seen[k0][d] = 1;
            // Walks from k0 out through edge s0; returns true if the strip closes at k0.
            const auto walk = [&](int s0, std::vector<int> & qs, std::vector<EdgeKey> & rs) {
                for (int cur = k0, s = s0;;)
                {
                    const EdgeKey e = edge(cur, s);
                    rs.push_back(e);
                    int next = -1;
                    for (int m : edgeQuads.at(e)) if (m != cur) next = m;
                    if (next < 0)
                        return false;
                    int t = 0;
                    while (edge(next, t) != e) ++t;
                    if (next == k0 && t % 2 == d)
                        return true;
                    if (in.count(next) || static_cast<int>(qs.size()) > nq)
                    {
                        S.simple = false;
                        return false;
                    }
                    in.insert(next);
                    seen[next][t % 2] = 1;
                    qs.push_back(next);
                    cur = next;
                    s = t + 2;
                }
            };
            std::vector<int> fwd, bwd;
            std::vector<EdgeKey> rf, rb;
            const bool closed = walk(d + 2, fwd, rf);
            if (!closed && S.simple)
                walk(d, bwd, rb);
            S.quads.assign(bwd.rbegin(), bwd.rend());
            S.quads.push_back(k0);
            S.quads.insert(S.quads.end(), fwd.begin(), fwd.end());
            S.rungs.assign(rb.rbegin(), rb.rend());
            S.rungs.insert(S.rungs.end(), rf.begin(), rf.end());
            out.push_back(std::move(S));
        }
    return out;
}

// Quads below the quality threshold and the worst quality.
std::pair<int, double> lowQuality(const QuadLayout & L, double threshold)
{
    int low = 0;
    double worst = 1;
    for (const auto & q : L.quads)
    {
        const double v = quadQuality({L.verts[q[0]].p, L.verts[q[1]].p, L.verts[q[2]].p, L.verts[q[3]].p});
        low += v < threshold;
        worst = std::min(worst, v);
    }
    return {low, worst};
}

// Collapses the strip: the ends of every rung merge, its quads vanish. False (and N unspecified) if
// that is not admissible: the region would be pinched, a pinned vertex merged with another boundary
// vertex, a merged boundary edge too curved, a quad non-convex or worse than before, or a steep
// boundary vertex left in a single quad.
bool collapseStrip(const Region & R, const LayoutOptions & opt, const QuadLayout & L, const Strip & S, QuadLayout & N)
{
    if (!S.simple)
        return false;
    const int nv = static_cast<int>(L.verts.size());
    std::vector<int> parent(nv);
    for (int v = 0; v < nv; ++v) parent[v] = v;
    std::function<int(int)> find = [&](int v) { return parent[v] == v ? v : parent[v] = find(parent[v]); };
    for (const EdgeKey & e : S.rungs) parent[find(e.first)] = find(e.second);
    const std::set<EdgeKey> rungs(S.rungs.begin(), S.rungs.end());
    std::map<int, std::vector<int>> members;
    for (int v = 0; v < nv; ++v) members[find(v)].push_back(v);

    const auto pinned = [&](int v) { return L.verts[v].loop >= 0 && R.pinned[L.verts[v].loop].count(L.verts[v].loopIndex) > 0; };
    const auto arcLen = [&](int a, int b) { // forward along the loop of boundary vertices a, b
        const int l = L.verts[a].loop;
        return R.arc[l].forward(L.verts[a].loopIndex, L.verts[b].loopIndex);
    };
    const auto loopStep = [&](int v, int dir) {
        const std::vector<int> & bl = L.boundary[L.verts[v].loop];
        const int n = static_cast<int>(bl.size());
        const int k = static_cast<int>(std::find(bl.begin(), bl.end(), v) - bl.begin());
        return bl[((k + dir) % n + n) % n];
    };
    std::vector<int> rep(nv, -1);
    std::vector<Point2> pos(nv);
    for (const auto & [root, vs] : members)
    {
        std::vector<int> bnd;
        for (int v : vs) if (L.verts[v].loop >= 0) bnd.push_back(v);
        int r = vs.front();
        Point2 p = L.verts[r].p;
        if (bnd.size() > 2)
            return false;
        if (bnd.size() == 2)
        {
            int a = bnd[0], b = bnd[1];
            if (!rungs.count(key(a, b)) || !L.isBoundaryEdge(a, b) || (pinned(a) && pinned(b)))
                return false; // pinches the region or removes a pinned vertex
            if (!L.isForwardBoundaryEdge(a, b)) std::swap(a, b);
            if (L.boundary[L.verts[a].loop].size() <= 3)
                return false;
            // Keep the pinned one, else the one that leaves the more even boundary edges.
            const int pa = loopStep(a, -1), nb = loopStep(b, 1);
            const bool keepA = pinned(a) || (!pinned(b) && std::max(arcLen(pa, a), arcLen(a, nb)) <= std::max(arcLen(pa, b), arcLen(b, nb)));
            r = keepA ? a : b;
            p = L.verts[r].p;
        }
        else if (bnd.size() == 1)
        {
            r = bnd[0];
            p = L.verts[r].p;
        }
        else if (vs.size() > 1)
        {
            p = {0, 0};
            for (int v : vs) { p[0] += L.verts[v].p[0] / vs.size(); p[1] += L.verts[v].p[1] / vs.size(); }
        }
        for (int v : vs) rep[v] = r;
        pos[r] = p;
    }

    // New vertices and quads.
    std::vector<int> index(nv, -1);
    N = QuadLayout();
    N.triangles = L.triangles;
    N.paired = L.paired;
    for (int v = 0; v < nv; ++v)
        if (rep[v] == v)
        {
            index[v] = static_cast<int>(N.verts.size());
            N.verts.push_back({pos[v], L.verts[v].loop, L.verts[v].loopIndex});
        }
    std::vector<char> removed(L.quads.size(), 0);
    for (int k : S.quads) removed[k] = 1;
    std::vector<int> count(N.verts.size(), 0);
    std::map<std::pair<int, int>, int> directed;
    for (size_t k = 0; k < L.quads.size(); ++k)
    {
        if (removed[k])
            continue;
        std::array<int, 4> q;
        for (int i = 0; i < 4; ++i) q[i] = index[rep[L.quads[k][i]]];
        for (int i = 0; i < 4; ++i)
        {
            if (q[i] == q[(i + 1) % 4] || q[i] == q[(i + 2) % 4])
                return false;
            if (++directed[{q[i], q[(i + 1) % 4]}] > 1)
                return false; // two quads on the same side of an edge
            ++count[q[i]];
        }
        N.quads.push_back(q);
    }
    if (std::find(count.begin(), count.end(), 0) != count.end())
        return false;
    sortBoundary(N, R.loops.size());

    // Edges in one quad are exactly the boundary edges, run forward; changed ones obey the boundary rules.
    std::set<std::pair<int, int>> before; // (loop index a, loop index b) of the old boundary edges
    for (const std::vector<int> & bl : L.boundary)
        for (size_t k = 0; k < bl.size(); ++k)
            before.insert({L.verts[bl[k]].loopIndex, L.verts[bl[(k + 1) % bl.size()]].loopIndex});
    size_t single = 0, nb = 0;
    for (const auto & [e, n] : directed)
        single += !directed.count({e.second, e.first});
    for (size_t l = 0; l < N.boundary.size(); ++l)
    {
        const std::vector<int> & bl = N.boundary[l];
        if (bl.size() < 3)
            return false;
        nb += bl.size();
        for (size_t k = 0; k < bl.size(); ++k)
        {
            const int a = bl[k], b = bl[(k + 1) % bl.size()];
            if (!directed.count({a, b}) || directed.count({b, a}))
                return false;
            const int ia = N.verts[a].loopIndex, ib = N.verts[b].loopIndex;
            if (!before.count({ia, ib}) && tooCurved(R.loops[l], ia, ib, opt))
                return false;
        }
    }
    if (single != nb)
        return false;

    // Smoothing, convexity, quality, steep boundary vertices.
    smooth(N, opt.smoothIter);
    for (const auto & q : N.quads)
        if (!convex(N, q))
            return false;
    for (size_t v = 0; v < N.verts.size(); ++v)
        if (count[v] < 2 && steepVertex(R, opt, N.verts[v]))
            return false;
    const auto [lowL, worstL] = lowQuality(L, opt.minCollapseQuality);
    const auto [lowN, worstN] = lowQuality(N, opt.minCollapseQuality);
    return lowN <= lowL && worstN >= std::min(worstL, opt.minCollapseQuality);
}

// Collapses admissible strips, longest first, until none is left.
QuadLayout collapseChords(const Region & R, const LayoutOptions & opt, QuadLayout L)
{
    for (bool changed = true; changed;)
    {
        changed = false;
        std::vector<Strip> all = strips(L);
        std::stable_sort(all.begin(), all.end(), [](const Strip & a, const Strip & b) { return a.quads.size() > b.quads.size(); });
        QuadLayout N;
        for (const Strip & S : all)
            if (collapseStrip(R, opt, L, S, N))
            {
                L = std::move(N);
                changed = true;
                break;
            }
    }
    return L;
}

QuadLayout coarsen(const Region & R, const LayoutOptions & opt, QuadLayout L)
{
    return opt.coarsen == Coarsen::Chords ? collapseChords(R, opt, std::move(L)) : L;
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
        R.pinned.push_back(R.corners[l]);
        if (l < extra.size()) R.pinned[l].insert(extra[l].begin(), extra[l].end());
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

    // Matching: an odd triangle count (= boundary vertices + 2 interior vertices + 2 holes - 2) leaves
    // one triangle unpaired; then one more boundary vertex at the middle of the longest boundary edge.
    const auto makeEven = [&]() {
        size_t nb = 0, bl = 0, bk = 0;
        double best = -1;
        for (size_t l = 0; l < R.bidx.size(); ++l)
        {
            nb += R.bidx[l].size();
            for (size_t k = 0; k < R.bidx[l].size(); ++k)
            {
                const double len = R.arc[l].forward(R.bidx[l][k], R.bidx[l][(k + 1) % R.bidx[l].size()]);
                if (len > best) { best = len; bl = l; bk = k; }
            }
        }
        if (nb % 2 == 1) R.splitEdge(bl, bk);
    };

    // Add inward points where a steep boundary vertex ended up in a single quad, then retry; throws
    // if that does not help.
    std::set<std::pair<int, int>> forced;
    const auto attempt = [&](const LayoutOptions & o, std::vector<std::pair<int, int>> & splits) {
        std::vector<std::pair<int, int>> failed;
        for (;;)
        {
            QuadLayout L = layoutAttempt(R, o, forced, failed, splits);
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
    };

    std::vector<std::pair<int, int>> splits;
    if (opt.pairing == Pairing::Greedy)
        return coarsen(R, opt, attempt(opt, splits));

    // Matching: split the boundary edges of unpaired triangles and match again (a boundary that is
    // subdivided too coarsely for a perfect matching, e.g. a ring with fewer vertices inside than
    // outside). Keep the layout with the fewest quads; the greedy layout is a candidate as well.
    QuadLayout best;
    bool found = false;
    std::string error;
    const auto consider = [&](const LayoutOptions & o) {
        try
        {
            QuadLayout L = attempt(o, splits);
            const bool better = !found || L.quads.size() < best.quads.size();
            if (better)
                best = std::move(L);
            found = true;
            return better;
        }
        catch (const std::runtime_error & e)
        {
            error = e.what();
            splits.clear();
            return false;
        }
    };
    LayoutOptions greedy = opt;
    greedy.pairing = Pairing::Greedy;
    consider(greedy);
    for (int round = 0, stall = 0; round <= opt.refineRounds; ++round)
    {
        makeEven();
        if (!consider(opt) && ++stall >= 2)
            break;
        if (splits.empty())
            break;
        std::sort(splits.begin(), splits.end());
        splits.erase(std::unique(splits.begin(), splits.end()), splits.end());
        for (const auto & [l, a] : splits)
        {
            const auto & b = R.bidx[l];
            R.splitEdge(l, std::find(b.begin(), b.end(), a) - b.begin());
        }
    }
    if (!found)
        throw std::runtime_error(error);
    return coarsen(R, opt, std::move(best));
}

QuadLayout buildQuadLayout(const Polyline & loop, const std::vector<int> & corners, const LayoutOptions & opt)
{
    return buildQuadLayout(std::vector<Polyline>{loop}, std::vector<std::vector<int>>{corners}, opt);
}

} // namespace p2s
