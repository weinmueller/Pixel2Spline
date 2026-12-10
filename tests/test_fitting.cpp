#include "check.h"
#include "fit.h"

#include <cmath>

using namespace gismo;

int main()
{
    // Open arc of a parabola, 1 px sampling.
    p2s::Polyline arc;
    for (int i = 0; i <= 200; ++i)
        arc.pts.push_back({double(i), 0.005 * (i - 100) * (i - 100)});

    p2s::FitOptions opt;
    opt.tol     = 0.1;
    opt.fixEnds = true;
    const p2s::FitResult r = p2s::fitCurve(arc, opt);
    CHECK(r.converged);
    CHECK(r.maxErr <= opt.tol);
    const index_t nc = r.curve.coefs().rows();
    CHECK_NEAR(r.curve.coef(0)[0], 0.0, 1e-10); // fixed end points
    CHECK_NEAR(r.curve.coef(0)[1], 50.0, 1e-10);
    CHECK_NEAR(r.curve.coef(nc - 1)[0], 200.0, 1e-10);
    CHECK_NEAR(r.curve.coef(nc - 1)[1], 50.0, 1e-10);

    // Merged knots contain the breakpoints of both inputs; refit keeps the ends.
    const gsKnotVector<> a(0, 1, 1, 4), b(0, 1, 2, 4); // interior knots {0.5} and {1/3, 2/3}
    const gsKnotVector<> m = p2s::mergeKnots(a, b);
    CHECK(m.degree() == 3);
    CHECK(m.unique().size() == 5); // 0, 1/3, 1/2, 2/3, 1
    const p2s::FitResult rk = p2s::fitCurveWithKnots(arc, m, opt);
    CHECK(rk.curve.knots() == m);
    CHECK_NEAR(rk.curve.coef(0)[0], 0.0, 1e-10);
    CHECK(rk.maxErr <= 1.0);

    // Short piece (5 points) with a knot vector of more coefficients than points: no wild control points.
    p2s::Polyline shortPiece;
    for (int i = 0; i <= 4; ++i)
        shortPiece.pts.push_back({100.0 + i, 200.0 + 0.5 * i});
    const gsKnotVector<> many(0, 1, 7, 4); // 11 coefficients
    const p2s::FitResult rs = p2s::fitCurveWithKnots(shortPiece, many, opt);
    for (index_t i = 0; i < rs.curve.coefs().rows(); ++i)
    {
        CHECK(rs.curve.coef(i)[0] >= 100.0 - 1 && rs.curve.coef(i)[0] <= 104.0 + 1);
        CHECK(rs.curve.coef(i)[1] >= 200.0 - 1 && rs.curve.coef(i)[1] <= 202.0 + 1);
    }
    CHECK(rs.maxErr <= opt.tol);

    // Closed circle, radius 50: closed curve meets itself.
    p2s::Polyline circle;
    circle.closed = true;
    for (int i = 0; i < 314; ++i)
        circle.pts.push_back({50 * std::cos(i / 50.0), 50 * std::sin(i / 50.0)});
    opt.tol = 0.5;
    const p2s::FitResult rc = p2s::fitCurve(circle, opt);
    CHECK(rc.converged);
    gsMatrix<> ends(1, 2);
    ends << 0, 1;
    gsMatrix<> v;
    rc.curve.eval_into(ends, v);
    CHECK_NEAR((v.col(0) - v.col(1)).norm(), 0.0, 1e-8);

    return TEST_RESULT();
}
