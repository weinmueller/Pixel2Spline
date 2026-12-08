#include "multipatch.h"

#include <algorithm>
#include <functional>
#include <map>
#include <limits>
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

} // namespace

PatchResult buildSinglePatch(const std::vector<Polyline> & sides, const PatchOptions & opt)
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
    res.mp.addPatch(coons.result().clone());
    finish(res, opt);
    return res;
}

PatchResult buildMultiPatch(const Polyline & loop, const QuadLayout & L, const PatchOptions & opt)
{
    FitOptions fo = opt.fit;
    fo.fixEnds = true;
    const int p = fo.degree;

    // Edges in canonical direction (lower vertex id first); opposite quad edges form classes.
    std::map<std::pair<int, int>, int> edgeId;
    std::vector<std::pair<int, int>> edges;
    const auto id = [&](int a, int b) {
        const auto k = std::make_pair(std::min(a, b), std::max(a, b));
        const auto it = edgeId.find(k);
        if (it != edgeId.end()) return it->second;
        edges.push_back(k);
        return edgeId[k] = static_cast<int>(edges.size()) - 1;
    };
    std::vector<std::array<int, 4>> quadEdges;
    for (const auto & q : L.quads)
        quadEdges.push_back({id(q[0], q[1]), id(q[1], q[2]), id(q[2], q[3]), id(q[3], q[0])});
    const int ne = static_cast<int>(edges.size());
    std::vector<int> parent(ne);
    for (int e = 0; e < ne; ++e) parent[e] = e;
    std::function<int(int)> find = [&](int e) { return parent[e] == e ? e : parent[e] = find(parent[e]); };
    for (const auto & qe : quadEdges)
    {
        parent[find(qe[0])] = find(qe[2]);
        parent[find(qe[1])] = find(qe[3]);
    }

    // Data of boundary edges, in canonical direction.
    std::vector<Polyline> data(ne);
    std::vector<char> onBoundary(ne, 0);
    for (int e = 0; e < ne; ++e)
    {
        const auto [a, b] = edges[e];
        if (!L.isBoundaryEdge(a, b)) continue;
        onBoundary[e] = 1;
        const int la = L.verts[a].loopIndex, lb = L.verts[b].loopIndex;
        const int nb = static_cast<int>(L.boundary.size());
        const int ia = static_cast<int>(std::find(L.boundary.begin(), L.boundary.end(), a) - L.boundary.begin());
        data[e] = L.boundary[(ia + 1) % nb] == b ? loopPiece(loop, la, lb) : reversed(loopPiece(loop, lb, la));
    }

    // One symmetric knot vector per class, from the adaptive fits of its boundary edges.
    std::map<int, gsKnotVector<>> classKv;
    for (int e = 0; e < ne; ++e)
    {
        auto it = classKv.find(find(e));
        if (it == classKv.end())
            it = classKv.emplace(find(e), gsKnotVector<>(0, 1, 0, p + 1)).first;
        if (onBoundary[e])
            it->second = mergeKnots(it->second, fitCurve(data[e], fo).curve.knots());
    }
    for (auto & [c, kv] : classKv)
        kv = symmetricKnots(kv);

    // Final edge curves.
    PatchResult res;
    std::vector<gsBSpline<>> curve(ne);
    for (int e = 0; e < ne; ++e)
    {
        const gsKnotVector<> & kv = classKv.at(find(e));
        if (onBoundary[e])
        {
            const FitResult r = fitCurveWithKnots(data[e], kv, fo);
            curve[e] = r.curve;
            res.sideMaxErr.push_back(r.maxErr);
        }
        else
            curve[e] = straightLine(L.verts[edges[e].first].p, L.verts[edges[e].second].p, kv);
    }
    const auto oriented = [&](int a, int b) { // curve from vertex a to vertex b
        const gsBSpline<> & c = curve[edgeId.at({std::min(a, b), std::max(a, b)})];
        return a < b ? c : reversedOnSameKnots(c);
    };

    for (const auto & q : L.quads)
    {
        gsMultiPatch<> bnd; // west, east, south, north
        bnd.addPatch(oriented(q[0], q[3]));
        bnd.addPatch(oriented(q[1], q[2]));
        bnd.addPatch(oriented(q[0], q[1]));
        bnd.addPatch(oriented(q[3], q[2]));
        gsCoonsPatch<real_t> coons(bnd);
        coons.compute();
        res.mp.addPatch(coons.result().clone());
    }
    finish(res, opt);
    return res;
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
