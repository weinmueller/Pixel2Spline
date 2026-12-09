// Reproducer: gsBarrierPatch<2> with free interfaces (patchWise = false) degrades or destroys
// a two-patch parametrization that is already optimal, unless both patches are parametrized
// with the same orientation.
//
// Geometry: the rectangle [0,2]x[0,1] as two unit squares. Every patch is an affine map
// (det J = 1), so the input is the exact solution and should be returned unchanged.
// Only the parametrization of patch 1 differs between the cases:
//   A: (u,v) -> (1+u,   v)    interface east(0) <-> west(1)   (same orientation)
//   B: (u,v) -> (1+v, 1-u)    interface east(0) <-> south(1)  (rotated  90 deg)
//   C: (u,v) -> (2-u, 1-v)    interface east(0) <-> east(1)   (rotated 180 deg)
//   D: (u,v) -> (2-v,   u)    interface east(0) <-> north(1)  (rotated 270 deg)
#include <gismo.h>
using namespace gismo;

gsVector<real_t, 2> vec(real_t x, real_t y) { gsVector<real_t, 2> v; v << x, y; return v; }

// Bi-quadratic patch with 4x4 elements representing (u,v) -> o + u*a + v*b exactly
// (control points = affine map at the Greville abscissae).
gsTensorBSpline<2> affinePatch(const gsVector<real_t, 2> & o, const gsVector<real_t, 2> & a,
                               const gsVector<real_t, 2> & b)
{
    gsKnotVector<> kv(0, 1, 3, 3);
    gsTensorBSplineBasis<2> basis(kv, kv);
    const gsMatrix<> g = basis.anchors();
    gsMatrix<> coefs(g.cols(), 2);
    for (index_t i = 0; i < g.cols(); ++i)
        coefs.row(i) = (o + g(0, i) * a + g(1, i) * b).transpose();
    return gsTensorBSpline<2>(basis, give(coefs));
}

gsMultiPatch<> twoSquares(const gsVector<real_t, 2> & o, const gsVector<real_t, 2> & a,
                          const gsVector<real_t, 2> & b)
{
    gsMultiPatch<> mp;
    mp.addPatch(affinePatch(vec(0, 0), vec(1, 0), vec(0, 1)));
    mp.addPatch(affinePatch(o, a, b));
    mp.computeTopology();
    return mp;
}

// Minimum Jacobian determinant on a 21x21 grid per patch.
real_t minDetJ(const gsMultiPatch<> & mp)
{
    const int n = 21;
    gsMatrix<> pts(2, n * n);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
            pts.col(j * n + i) << real_t(i) / (n - 1), real_t(j) / (n - 1);
    real_t m = std::numeric_limits<real_t>::max();
    for (size_t k = 0; k < mp.nPatches(); ++k)
    {
        const gsMatrix<> J = mp.patch(k).deriv(pts);
        for (index_t c = 0; c < pts.cols(); ++c)
            m = std::min(m, J(0, c) * J(3, c) - J(1, c) * J(2, c));
    }
    return m;
}

// Residual of the second stage ("needPDEH1") of gsBarrierCore::computePDEPatch,
// expression copied from there, evaluated at the input (= exact solution).
real_t h1Residual(const gsMultiPatch<> & mp)
{
    gsMultiBasis<> mb(mp);
    gsExprAssembler<> A;
    A.setIntegrationDomain(mb.domain());
    gsBoundaryConditions<> bc;
    bc.setGeoMap(mp);
    for (auto bit = mp.bBegin(); bit != mp.bEnd(); ++bit)
        bc.addCondition(*bit, condition_type::dirichlet, nullptr);
    auto v = A.getSpace(mb, 2);
    v.setup(bc, dirichlet::homogeneous, 0);
    auto G = A.getMap(mp);
    auto invJacMat = jac(G).inv();
    auto jacU = jac(v) * invJacMat;
    A.initSystem();
    A.assemble(jacU % invJacMat);
    return A.rhs().norm();
}

real_t optimizedMinDetJ(const gsMultiPatch<> & mp, bool patchWise, bool needPDEH1)
{
    gsBarrierPatch<2> bp(mp, patchWise);
    bp.options().setSwitch("needPDEH1", needPDEH1);
    bp.compute();
    return minDetJ(bp.result());
}

int main()
{
    const std::vector<std::pair<std::string, gsMultiPatch<>>> cases = {
        {"A  east <-> west ", twoSquares(vec(1, 0), vec( 1, 0), vec( 0,  1))},
        {"B  east <-> south", twoSquares(vec(1, 1), vec( 0, -1), vec( 1,  0))},
        {"C  east <-> east ", twoSquares(vec(2, 1), vec(-1, 0), vec( 0, -1))},
        {"D  east <-> north", twoSquares(vec(2, 0), vec( 0, 1), vec(-1,  0))},
    };

    std::ostringstream table;
    table << "case               | input det J | H1 residual at input | free, H1 on | free, H1 off | patch-wise\n"
          << "-------------------|-------------|----------------------|-------------|--------------|-----------\n";
    for (const auto & c : cases)
    {
        GISMO_ENSURE(c.second.nInterfaces() == 1, "topology not detected");
        table << c.first << "  | " << std::setw(11) << minDetJ(c.second)
              << " | " << std::setw(20) << h1Residual(c.second)
              << " | " << std::setw(11) << optimizedMinDetJ(c.second, false, true)
              << " | " << std::setw(12) << optimizedMinDetJ(c.second, false, false)
              << " | " << std::setw(9)  << optimizedMinDetJ(c.second, true, true) << "\n";
    }
    gsInfo << "\nmin det J (exact: 1)\n" << table.str();
    return 0;
}
