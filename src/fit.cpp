#include "fit.h"

#include <algorithm>
#include <cmath>
#include <numeric>

using namespace gismo;

namespace p2s
{

namespace
{

// br: breakpoints 0 = b_0 < ... < b_m = 1. Closed: periodic ghost knots, needs m >= p.
gsKnotVector<> makeKnots(const std::vector<real_t> & br, int p, bool closed)
{
    const int m = static_cast<int>(br.size()) - 1;
    std::vector<real_t> k;
    if (closed)
    {
        for (int i = p; i >= 1; --i) k.push_back(br[m - i] - 1);
        k.insert(k.end(), br.begin(), br.end());
        for (int i = 1; i <= p; ++i) k.push_back(1 + br[i]);
    }
    else
    {
        k.assign(p, 0);
        k.insert(k.end(), br.begin(), br.end());
        k.insert(k.end(), p, 1);
    }
    return gsKnotVector<>(k, p);
}

gsMatrix<> chordParams(const gsMatrix<> & Q, bool closed)
{
    const index_t n = Q.cols();
    gsMatrix<> u(1, n);
    u(0, 0) = 0;
    for (index_t j = 1; j < n; ++j)
        u(0, j) = u(0, j - 1) + (Q.col(j) - Q.col(j - 1)).norm();
    const real_t total = u(0, n - 1) + (closed ? (Q.col(0) - Q.col(n - 1)).norm() : 0);
    return u / total;
}

gsBSpline<> leastSquares(const gsMatrix<> & u, const gsMatrix<> & Q, const gsKnotVector<> & kv, bool closed)
{
    gsCurveFitting<> f(u.transpose(), Q.transpose(), kv, closed);
    f.compute();
    return f.curve();
}

// Open curve whose first and last control points are the first and last data points.
gsBSpline<> leastSquaresFixedEnds(const gsMatrix<> & u, const gsMatrix<> & Q, const gsKnotVector<> & kv)
{
    const gsBSplineBasis<> basis(kv);
    const index_t nb = basis.size(), n = Q.cols();
    const gsMatrix<> A = basis.collocationMatrix(u).toDense();
    gsMatrix<> coefs(nb, 2);
    coefs.row(0)      = Q.col(0).transpose();
    coefs.row(nb - 1) = Q.col(n - 1).transpose();
    const gsMatrix<> rhs = Q.transpose() - A.col(0) * coefs.row(0) - A.col(nb - 1) * coefs.row(nb - 1);
    coefs.middleRows(1, nb - 2) = A.middleCols(1, nb - 2).colPivHouseholderQr().solve(rhs);
    return gsBSpline<>(basis, give(coefs));
}

gsVector<> distances(const gsBSpline<> & c, const gsMatrix<> & u, const gsMatrix<> & Q)
{
    gsMatrix<> v;
    c.eval_into(u, v);
    return (v - Q).colwise().norm().transpose();
}

// Newton projection of each point onto the curve; a step is kept only if it brings the point closer.
void correctParams(const gsBSpline<> & c, const gsMatrix<> & Q, gsMatrix<> & u, bool closed)
{
    for (int it = 0; it < 5; ++it)
    {
        gsMatrix<> v, d1, d2;
        c.eval_into(u, v);
        c.deriv_into(u, d1);
        c.deriv2_into(u, d2);
        gsMatrix<> un = u;
        for (index_t j = 0; j < u.cols(); ++j)
        {
            const gsVector<> r = v.col(j) - Q.col(j);
            real_t den = d1.col(j).squaredNorm() + r.dot(d2.col(j));
            if (den <= 0) den = d1.col(j).squaredNorm();
            if (den <= 0) continue;
            real_t t = u(0, j) - r.dot(d1.col(j)) / den;
            un(0, j) = closed ? t - std::floor(t) : std::min<real_t>(1, std::max<real_t>(0, t));
        }
        const gsVector<> e0 = distances(c, u, Q), e1 = distances(c, un, Q);
        for (index_t j = 0; j < u.cols(); ++j)
            if (e1[j] < e0[j]) u(0, j) = un(0, j);
    }
}

// Fit with parameter correction for a fixed knot vector; fills curve and errors of res.
void fitWithKnots(const gsMatrix<> & Q, gsMatrix<> & u, const gsKnotVector<> & kv, bool closed,
                  const FitOptions & opt, FitResult & res, gsVector<> & err)
{
    const bool fixed = opt.fixEnds && !closed;
    for (int k = 0; k <= opt.paramIter; ++k)
    {
        res.curve = fixed ? leastSquaresFixedEnds(u, Q, kv) : leastSquares(u, Q, kv, closed);
        if (k < opt.paramIter) correctParams(res.curve, Q, u, closed);
    }
    err = distances(res.curve, u, Q);
    res.maxErr  = err.maxCoeff();
    res.meanErr = err.mean();
    res.converged = res.maxErr <= opt.tol;
}

gsMatrix<> toMatrix(const Polyline & line)
{
    const index_t n = static_cast<index_t>(line.pts.size());
    gsMatrix<> Q(2, n);
    for (index_t j = 0; j < n; ++j)
        Q.col(j) << line.pts[j][0], line.pts[j][1];
    return Q;
}

// Open polyline with count points equally spaced by arc length (linear interpolation).
Polyline resampled(const Polyline & line, size_t count)
{
    const size_t n = line.pts.size();
    std::vector<double> s(n, 0);
    for (size_t i = 1; i < n; ++i)
        s[i] = s[i - 1] + std::hypot(line.pts[i][0] - line.pts[i - 1][0], line.pts[i][1] - line.pts[i - 1][1]);
    Polyline out;
    size_t k = 0;
    for (size_t j = 0; j < count; ++j)
    {
        const double t = s[n - 1] * j / (count - 1);
        while (k + 2 < n && s[k + 1] < t) ++k;
        const double len = s[k + 1] - s[k], a = len > 0 ? (t - s[k]) / len : 0;
        out.pts.push_back({(1 - a) * line.pts[k][0] + a * line.pts[k + 1][0],
                           (1 - a) * line.pts[k][1] + a * line.pts[k + 1][1]});
    }
    return out;
}

// Clamps a closed curve with periodic ghost knots to an open knot vector on [0,1].
gsBSpline<> clampClosed(const gsBSpline<> & c, int p)
{
    gsBSpline<> t = c;
    std::vector<real_t> ins(p, 0);
    ins.insert(ins.end(), p, 1);
    t.insertKnots(ins.begin(), ins.end());
    gsKnotVector<> kv = t.knots();
    kv.trimLeft(p);
    kv.trimRight(p);
    gsMatrix<> coefs = t.coefs().middleRows(p, t.coefs().rows() - 2 * p);
    coefs.row(coefs.rows() - 1) = coefs.row(0);
    return gsBSpline<>(gsBSplineBasis<>(kv), give(coefs));
}

} // namespace

FitResult fitCurve(const Polyline & line, const FitOptions & opt)
{
    const int p = opt.degree;
    const bool closed = line.closed;
    const gsMatrix<> Q = toMatrix(line);
    const index_t n = Q.cols();

    int m0 = std::max(opt.initSpans, closed ? p + 1 : 1);
    while (!closed && m0 > 1 && n < 2 * (m0 + p)) --m0; // short pieces: fewer spans
    std::vector<real_t> br(m0 + 1);
    for (int i = 0; i <= m0; ++i) br[i] = real_t(i) / m0;

    FitResult res;
    gsMatrix<> u = chordParams(Q, closed);
    while (true)
    {
        gsVector<> err;
        fitWithKnots(Q, u, makeKnots(br, p, closed), closed, opt, res, err);
        if (res.converged)
            break;

        // Split the worst spans that still hold enough points, within the control-point budget.
        const int m = static_cast<int>(br.size()) - 1;
        std::vector<real_t> spanErr(m, 0);
        std::vector<int> spanCount(m, 0);
        for (index_t j = 0; j < n; ++j)
        {
            int s = static_cast<int>(std::upper_bound(br.begin(), br.end(), u(0, j)) - br.begin()) - 1;
            s = std::min(std::max(s, 0), m - 1);
            spanErr[s] = std::max(spanErr[s], err[j]);
            ++spanCount[s];
        }
        std::vector<int> cand;
        for (int s = 0; s < m; ++s)
            if (spanErr[s] > opt.tol && spanCount[s] >= 2 * (p + 1))
                cand.push_back(s);
        std::sort(cand.begin(), cand.end(), [&](int a, int b) { return spanErr[a] > spanErr[b]; });
        const int nCtrl = closed ? m : m + p;
        cand.resize(std::min<size_t>(cand.size(), std::max(0, opt.maxCtrl - nCtrl)));
        if (cand.empty())
            break;

        for (int s : cand)
            br.push_back(0.5 * (br[s] + br[s + 1]));
        std::sort(br.begin(), br.end());
        ++res.refinements;
    }

    if (closed)
        res.curve = clampClosed(res.curve, p);
    return res;
}

FitResult fitCurveWithKnots(const Polyline & line, const gsKnotVector<> & kv, const FitOptions & opt)
{
    // Too few points for the knot vector leave the system rank deficient (wild control points):
    // resample by arc length so that every knot span holds data.
    const std::vector<real_t> br = kv.unique();
    real_t minSpan = 1;
    for (size_t i = 1; i < br.size(); ++i) minSpan = std::min(minSpan, br[i] - br[i - 1]);
    const size_t want = std::min<size_t>(
        5000, std::max<size_t>(4 * (kv.size() - kv.degree() - 1), static_cast<size_t>(std::ceil(4 / minSpan)) + 1));
    const gsMatrix<> Q = toMatrix(line.pts.size() < want ? resampled(line, want) : line);
    gsMatrix<> u = chordParams(Q, false);
    FitResult res;
    gsVector<> err;
    fitWithKnots(Q, u, kv, false, opt, res, err);
    return res;
}

gsKnotVector<> mergeKnots(const gsKnotVector<> & a, const gsKnotVector<> & b)
{
    std::vector<real_t> br = a.unique();
    const std::vector<real_t> bu = b.unique();
    br.insert(br.end(), bu.begin(), bu.end());
    std::sort(br.begin(), br.end());
    std::vector<real_t> out;
    for (real_t t : br)
        if (out.empty() || t - out.back() > 1e-3)
            out.push_back(t);
    out.back() = 1; // keep the end knot exact after merging
    return makeKnots(out, a.degree(), false);
}

} // namespace p2s
