#include "multipatch.h"

#include <algorithm>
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
    res.mp.computeTopology(); // the barrier step keeps boundary control points fixed

    if (opt.barrier)
    {
        try
        {
            gsBarrierPatch<2> bp(res.mp, false);
            bp.compute();
            res.mp = bp.result();
            res.barrierApplied = true;
        }
        catch (const std::exception & e)
        {
            gsWarn << "Barrier optimization failed (" << e.what() << "); keeping the Coons patch.\n";
        }
    }

    res.minDetJ = minJacobianDet(res.mp.patch(0));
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
