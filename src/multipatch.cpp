#include "multipatch.h"

#include "blocks.h"
#include "boundary.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

using namespace gismo;

namespace p2s
{

namespace
{

Polyline reversed(Polyline line)
{
    std::reverse(line.pts.begin(), line.pts.end());
    return line;
}

// Max distance of the points to the curve (dense sampling).
double maxDistance(const gsBSpline<> & c, const Polyline & line)
{
    const index_t m = 1000;
    gsMatrix<> u(1, m), x;
    for (index_t j = 0; j < m; ++j) u(0, j) = j / real_t(m - 1);
    c.eval_into(u, x);
    double worst = 0;
    for (const auto & p : line.pts)
    {
        double d = std::numeric_limits<double>::max();
        for (index_t j = 0; j < m; ++j) d = std::min<double>(d, std::hypot(x(0, j) - p[0], x(1, j) - p[1]));
        worst = std::max(worst, d);
    }
    return worst;
}

double trimOf(const PatchOptions & opt, int loop, int loopIndex)
{
    const auto it = opt.trim.find({loop, loopIndex});
    return it == opt.trim.end() ? 0 : it->second;
}

// Fits both sides adaptively, then refits them on the merged knot vector.
void fitOppositePair(const Polyline & a, const Polyline & b, const FitOptions & opt,
                     FitResult & ra, FitResult & rb)
{
    ra = fitCurve(a, opt);
    rb = fitCurve(b, opt);
    const gsKnotVector<> kv = mergeKnots(ra.curve.knots(), rb.curve.knots());
    ra = fitCurveWithKnots(a, kv, opt);
    rb = fitCurveWithKnots(b, kv, opt);
}

gsKnotVector<> mirrored(const gsKnotVector<> & kv)
{
    std::vector<real_t> k(kv.begin(), kv.end());
    std::reverse(k.begin(), k.end());
    for (real_t & t : k) t = 1 - t;
    return gsKnotVector<>(k, kv.degree());
}

// Mirrors the breakpoints of the lower half, so reversing a curve keeps its knot vector.
gsKnotVector<> symmetricKnots(const gsKnotVector<> & kv)
{
    const std::vector<real_t> u = mergeKnots(kv, mirrored(kv)).unique();
    std::vector<real_t> br;
    for (real_t t : u) if (t < 0.5 - 1e-3) br.push_back(t);
    const size_t nLow = br.size();
    if (std::any_of(u.begin(), u.end(), [](real_t t) { return std::abs(t - 0.5) <= 1e-3; }))
        br.push_back(0.5);
    for (size_t i = nLow; i-- > 0;) br.push_back(1 - br[i]);
    std::vector<real_t> k(kv.degree(), 0);
    k.insert(k.end(), br.begin(), br.end());
    k.insert(k.end(), kv.degree(), 1);
    return gsKnotVector<>(k, kv.degree());
}

// Reversed curve on the same (symmetric) knot vector.
gsBSpline<> reversedOnSameKnots(const gsBSpline<> & c)
{
    gsMatrix<> coefs = c.coefs().colwise().reverse();
    return gsBSpline<>(c.basis(), give(coefs));
}

// Straight line a -> b; B-splines reproduce linear functions at the Greville abscissae.
gsBSpline<> straightLine(const Point2 & a, const Point2 & b, const gsKnotVector<> & kv)
{
    const gsBSplineBasis<> basis(kv);
    const gsMatrix<> g = basis.anchors();
    gsMatrix<> coefs(basis.size(), 2);
    for (index_t i = 0; i < basis.size(); ++i)
        coefs.row(i) << a[0] + g(0, i) * (b[0] - a[0]), a[1] + g(0, i) * (b[1] - a[1]);
    return gsBSpline<>(basis, give(coefs));
}

// Topology, optional barrier optimization, quality measure.
void finish(PatchResult & res, const PatchOptions & opt)
{
    res.mp.computeTopology(); // the barrier step keeps boundary control points fixed
    if (opt.barrier)
    {
        try
        {
            // Patch-wise: interfaces stay fixed. The global mode (false) mismatches interfaces
            // between differently oriented sides (e.g. east-south) in G+Smo and diverges.
            gsBarrierPatch<2> bp(res.mp, true);
            bp.compute();
            res.mp = bp.result();
            res.mp.computeTopology();
            res.barrierApplied = true;
        }
        catch (const std::exception & e)
        {
            gsWarn << "Barrier optimization failed (" << e.what() << "); keeping the Coons patches.\n";
        }
    }
    res.minDetJ = std::numeric_limits<double>::max();
    for (size_t k = 0; k < res.mp.nPatches(); ++k)
        res.minDetJ = std::min(res.minDetJ, minJacobianDet(res.mp.patch(k)));
}

// full: untrimmed sides for the trim deviation (empty: no trimming).
PatchResult singlePatch(const std::vector<Polyline> & sides, const std::vector<Polyline> & full, const PatchOptions & opt)
{
    if (sides.size() != 4)
        throw std::runtime_error("a single patch needs exactly 4 corners, found " +
                                 std::to_string(sides.size()));

    // Corners c0..c3 counter-clockwise; sides[i] runs from c_i to c_{i+1}.
    // Parametric orientation: south c0->c1, east c1->c2, north c3->c2, west c0->c3.
    FitOptions fo = opt.fit;
    fo.fixEnds = true;
    FitResult south, north, west, east;
    fitOppositePair(sides[0], reversed(sides[2]), fo, south, north);
    fitOppositePair(reversed(sides[3]), sides[1], fo, west, east);

    gsMultiPatch<> bnd; // order expected by gsCoonsPatch: west, east, south, north
    bnd.addPatch(west.curve);
    bnd.addPatch(east.curve);
    bnd.addPatch(south.curve);
    bnd.addPatch(north.curve);
    gsCoonsPatch<real_t> coons(bnd);
    coons.compute();

    PatchResult res;
    res.sideMaxErr = {south.maxErr, east.maxErr, north.maxErr, west.maxErr};
    if (!full.empty())
    {
        const gsBSpline<> * curves[4] = {&south.curve, &east.curve, &north.curve, &west.curve};
        for (int i = 0; i < 4; ++i)
            res.trimDev = std::max(res.trimDev, maxDistance(*curves[i], full[i]));
    }
    res.mp.addPatch(coons.result().clone());
    finish(res, opt);
    return res;
}

} // namespace

PatchResult buildSinglePatch(const std::vector<Polyline> & sides, const PatchOptions & opt)
{
    return singlePatch(sides, {}, opt);
}

PatchResult buildSinglePatch(const Polyline & loop, const std::vector<int> & corners, const PatchOptions & opt)
{
    const std::vector<Polyline> full = splitAtCorners(loop, corners);
    std::vector<Polyline> sides;
    for (size_t i = 0; i < full.size(); ++i)
        sides.push_back(trimmedPiece(full[i], trimOf(opt, 0, corners[i]), trimOf(opt, 0, corners[(i + 1) % corners.size()])));
    return singlePatch(sides, full, opt);
}

PatchResult buildMultiPatch(const Polyline & loop, const QuadLayout & L, const PatchOptions & opt)
{
    return buildMultiPatch(std::vector<Polyline>{loop}, L, opt);
}

namespace
{

// Polyline through the vertices, n points per edge.
Polyline chainLine(const QuadLayout & L, const std::vector<int> & chain, int n = 8)
{
    Polyline line;
    for (size_t t = 0; t + 1 < chain.size(); ++t)
    {
        const Point2 & a = L.verts[chain[t]].p, & b = L.verts[chain[t + 1]].p;
        for (int k = 0; k < n; ++k)
            line.pts.push_back({a[0] + (b[0] - a[0]) * k / n, a[1] + (b[1] - a[1]) * k / n});
    }
    line.pts.push_back(L.verts[chain.back()].p);
    return line;
}

// One Coons patch per block. Block sides (vertex chains) on the boundary are fitted to their loop piece,
// interior ones to the chain of layout vertices (straight for a single edge). Opposite block sides
// share one symmetric knot vector, so patches conform.
PatchResult blockPatches(const std::vector<Polyline> & loops, const QuadLayout & L, const std::vector<Block> & blocks,
                         const PatchOptions & opt)
{
    const auto trimAt = [&](int v) { return trimOf(opt, L.verts[v].loop, L.verts[v].loopIndex); };
    FitOptions fo = opt.fit;
    fo.fixEnds = true;
    const int p = fo.degree;

    // Sides in canonical direction (lower end vertex first); opposite block sides form classes.
    std::map<std::vector<int>, int> sideId;
    std::vector<std::vector<int>> chains;
    const auto id = [&](std::vector<int> c) {
        std::vector<int> r(c.rbegin(), c.rend());
        if (c.front() > c.back() || (c.front() == c.back() && r < c))
            c.swap(r);
        const auto it = sideId.find(c);
        if (it != sideId.end()) return it->second;
        chains.push_back(c);
        return sideId[c] = static_cast<int>(chains.size()) - 1;
    };
    std::vector<std::array<int, 4>> blockSides;
    for (const Block & b : blocks)
        blockSides.push_back({id(b.side(0)), id(b.side(1)), id(b.side(2)), id(b.side(3))});
    const int ns = static_cast<int>(chains.size());
    std::vector<int> parent(ns);
    for (int e = 0; e < ns; ++e) parent[e] = e;
    std::function<int(int)> find = [&](int e) { return parent[e] == e ? e : parent[e] = find(parent[e]); };
    for (const auto & bs : blockSides)
    {
        parent[find(bs[0])] = find(bs[2]);
        parent[find(bs[1])] = find(bs[3]);
    }

    // Data of the sides, in canonical direction.
    std::vector<Polyline> data(ns), full(ns);
    std::vector<char> onBoundary(ns, 0);
    for (int e = 0; e < ns; ++e)
    {
        const std::vector<int> & c = chains[e];
        const int a = c.front(), b = c.back();
        if (!L.isBoundaryEdge(c[0], c[1]))
        {
            data[e] = chainLine(L, c);
            continue;
        }
        onBoundary[e] = 1;
        const Polyline & loop = loops.at(L.verts[a].loop);
        const int la = L.verts[a].loopIndex, lb = L.verts[b].loopIndex;
        full[e] = L.isForwardBoundaryEdge(c[0], c[1]) ? loopPiece(loop, la, lb) : reversed(loopPiece(loop, lb, la));
        data[e] = trimmedPiece(full[e], trimAt(a), trimAt(b));
    }

    // One symmetric knot vector per class, from the adaptive fits of its sides (boundary sides and
    // interior chains). Merging and symmetrizing can miss the tolerance; then the class is fitted
    // again with a tighter one.
    std::map<int, double> classTol;
    std::map<int, gsKnotVector<>> classKv;
    PatchResult res;
    std::vector<gsBSpline<>> curve(ns);
    for (int round = 0;; ++round)
    {
        classKv.clear();
        for (int e = 0; e < ns; ++e)
        {
            auto it = classKv.find(find(e));
            if (it == classKv.end())
                it = classKv.emplace(find(e), gsKnotVector<>(0, 1, 0, p + 1)).first;
            if (onBoundary[e] || chains[e].size() > 2)
            {
                FitOptions fc = fo;
                if (onBoundary[e] && classTol.count(find(e))) fc.tol = classTol[find(e)];
                it->second = mergeKnots(it->second, fitCurve(data[e], fc).curve.knots());
            }
        }
        for (auto & [c, kv] : classKv)
            kv = symmetricKnots(kv);

        // Final side curves.
        res = PatchResult();
        std::set<int> missed;
        for (int e = 0; e < ns; ++e)
        {
            const gsKnotVector<> & kv = classKv.at(find(e));
            const std::vector<int> & c = chains[e];
            if (onBoundary[e])
            {
                const FitResult r = fitCurveWithKnots(data[e], kv, fo);
                curve[e] = r.curve;
                res.sideMaxErr.push_back(r.maxErr);
                if (trimAt(c.front()) > 0 || trimAt(c.back()) > 0)
                    res.trimDev = std::max(res.trimDev, maxDistance(r.curve, full[e]));
                if (r.maxErr > fo.tol)
                    missed.insert(find(e));
            }
            else if (c.size() > 2)
                curve[e] = fitCurveWithKnots(data[e], kv, fo).curve;
            else
                curve[e] = straightLine(L.verts[c.front()].p, L.verts[c.back()].p, kv);
        }
        if (missed.empty() || round == 5)
            break;
        for (int c : missed)
            classTol[c] = 0.7 * (classTol.count(c) ? classTol[c] : fo.tol);
    }
    const auto oriented = [&](const std::vector<int> & c) { // curve along the chain c
        const int e = sideId.count(c) ? sideId.at(c) : sideId.at(std::vector<int>(c.rbegin(), c.rend()));
        return chains[e] == c ? curve[e] : reversedOnSameKnots(curve[e]);
    };

    for (const Block & b : blocks)
    {
        gsMultiPatch<> bnd; // west, east, south, north
        bnd.addPatch(oriented(b.side(3)));
        bnd.addPatch(oriented(b.side(1)));
        bnd.addPatch(oriented(b.side(0)));
        bnd.addPatch(oriented(b.side(2)));
        gsCoonsPatch<real_t> coons(bnd);
        coons.compute();
        res.mp.addPatch(coons.result().clone());
    }
    finish(res, opt);
    return res;
}

} // namespace

PatchResult buildMultiPatch(const std::vector<Polyline> & loops, const QuadLayout & L, const PatchOptions & opt)
{
    std::vector<Block> blocks;
    for (size_t k = 0; k < L.quads.size(); ++k)
    {
        const auto & q = L.quads[k];
        blocks.push_back({{{q[0], q[3]}, {q[1], q[2]}}, {static_cast<int>(k)}});
    }
    return blockPatches(loops, L, blocks, opt);
}

PatchResult buildBlockMultiPatch(const std::vector<Polyline> & loops, const QuadLayout & L,
                                 const std::vector<std::vector<int>> & corners, const PatchOptions & opt,
                                 int maxRounds)
{
    std::vector<std::pair<int, int>> seeds;
    for (int round = 0;; ++round)
    {
        const std::vector<Block> blocks = buildBlocks(L, corners, seeds);
        PatchResult res = blockPatches(loops, L, blocks, opt);
        if (res.minDetJ > 0 || round == maxRounds)
            return res;
        bool split = false;
        for (size_t k = 0; k < blocks.size(); ++k)
        {
            std::pair<int, int> e;
            if (minJacobianDet(res.mp.patch(k)) <= 0 && middleChord(blocks[k], e))
            {
                seeds.push_back(e);
                split = true;
            }
        }
        if (!split)
            return res;
    }
}

namespace
{

PatchResult repairRounds(const std::vector<Polyline> & loops, const std::vector<std::vector<int>> & corners,
                         const LayoutOptions & lopt, const PatchOptions & popt, QuadLayout & L, int maxRounds)
{
    std::vector<std::vector<int>> extra(loops.size());
    PatchResult best;
    for (int round = 0;; ++round)
    {
        QuadLayout cur = buildQuadLayout(loops, corners, lopt, extra);
        PatchResult res = buildMultiPatch(loops, cur, popt);
        if (round == 0 || res.minDetJ > best.minDetJ)
        {
            best = res;
            L = cur;
        }
        if (res.minDetJ > 0 || round == maxRounds)
            return best;
        bool split = false;
        for (size_t k = 0; k < cur.quads.size(); ++k)
        {
            if (minJacobianDet(res.mp.patch(k)) > 0)
                continue;
            const auto & q = cur.quads[k];
            for (int i = 0; i < 4; ++i)
            {
                int a = q[i], b = q[(i + 1) % 4];
                if (!cur.isBoundaryEdge(a, b))
                    continue;
                if (!cur.isForwardBoundaryEdge(a, b)) std::swap(a, b);
                const int l = cur.verts[a].loop;
                const Polyline piece = loopPiece(loops[l], cur.verts[a].loopIndex, cur.verts[b].loopIndex);
                if (piece.pts.size() < 8)
                    continue;
                double len = 0;
                std::vector<double> s(piece.pts.size(), 0);
                for (size_t j = 1; j < piece.pts.size(); ++j)
                    s[j] = len += std::hypot(piece.pts[j][0] - piece.pts[j - 1][0], piece.pts[j][1] - piece.pts[j - 1][1]);
                const size_t m = std::lower_bound(s.begin(), s.end(), 0.5 * len) - s.begin();
                const int n = static_cast<int>(loops[l].pts.size());
                extra[l].push_back((cur.verts[a].loopIndex + static_cast<int>(m)) % n);
                split = true;
            }
        }
        if (!split)
            return best;
    }
}

double maxError(const PatchResult & r)
{
    return r.sideMaxErr.empty() ? 0 : *std::max_element(r.sideMaxErr.begin(), r.sideMaxErr.end());
}

// Fold repair on the quads; with Coarsen::Blocks, then block patches if they are valid and as accurate.
PatchResult quadsOrBlocks(const std::vector<Polyline> & loops, const std::vector<std::vector<int>> & corners,
                          const LayoutOptions & lopt, const PatchOptions & popt, QuadLayout & L, int maxRounds)
{
    PatchResult quads = repairRounds(loops, corners, lopt, popt, L, maxRounds);
    if (lopt.coarsen != Coarsen::Blocks || quads.minDetJ <= 0)
        return quads;
    PatchResult blocks = buildBlockMultiPatch(loops, L, corners, popt);
    return blocks.minDetJ > 0 && maxError(blocks) <= std::max(popt.fit.tol, maxError(quads)) ? blocks : quads;
}

// Diameter of the circle with the polygon's area.
double equivalentDiameter(const Polyline & loop)
{
    double a = 0;
    const size_t n = loop.pts.size();
    for (size_t i = 0; i < n; ++i)
        a += loop.pts[i][0] * loop.pts[(i + 1) % n][1] - loop.pts[(i + 1) % n][0] * loop.pts[i][1];
    return 2 * std::sqrt(0.5 * std::abs(a) / M_PI);
}

} // namespace

PatchResult buildRepairedMultiPatch(const std::vector<Polyline> & loops, const std::vector<std::vector<int>> & corners,
                                    const LayoutOptions & lopt, const PatchOptions & popt, QuadLayout & L, int maxRounds)
{
    PatchResult res = quadsOrBlocks(loops, corners, lopt, popt, L, maxRounds);
    res.patchSize = lopt.patchSize;
    if (lopt.patchSize > 0 || loops.size() < 2 || (res.minDetJ > 0 && lopt.coarsen == Coarsen::None))
        return res;
    LayoutOptions auto_ = lopt;
    for (size_t l = 1; l < loops.size(); ++l)
        auto_.patchSize = std::max(auto_.patchSize, equivalentDiameter(loops[l]));
    QuadLayout L2;
    PatchResult res2 = quadsOrBlocks(loops, corners, auto_, popt, L2, maxRounds);
    res2.patchSize = auto_.patchSize;
    // Coarsened: a valid layout from the hole diameter may also have fewer patches.
    const bool better = res.minDetJ > 0 ? res2.minDetJ > 0 && res2.mp.nPatches() < res.mp.nPatches()
                                        : res2.minDetJ > res.minDetJ;
    if (!better)
        return res;
    L = L2;
    return res2;
}

double minJacobianDet(const gsGeometry<> & g, int n)
{
    gsVector<> a(2), b(2);
    a.setZero();
    b.setOnes();
    gsVector<unsigned> np(2);
    np.setConstant(static_cast<unsigned>(n));
    const gsMatrix<> pts = gsPointGrid(a, b, np);
    gsMatrix<> d;
    g.deriv_into(pts, d); // per point: dx/du, dx/dv, dy/du, dy/dv
    double m = std::numeric_limits<double>::max();
    for (index_t j = 0; j < d.cols(); ++j)
        m = std::min<double>(m, d(0, j) * d(3, j) - d(1, j) * d(2, j));
    return m;
}

} // namespace p2s
