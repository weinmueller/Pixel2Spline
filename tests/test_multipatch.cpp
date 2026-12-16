#include "boundary.h"
#include "check.h"
#include "multipatch.h"

#include <array>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

using namespace gismo;
using p2s::test::blank;
using p2s::test::fillRect;

namespace
{

// Both sides of every interface describe the same curve (same or opposite direction).
void checkConforming(const gsMultiPatch<> & mp)
{
    gsMatrix<> t(1, 11), tr(1, 11), a, b, br;
    for (index_t i = 0; i < 11; ++i) { t(0, i) = i / 10.0; tr(0, i) = 1 - i / 10.0; }
    for (auto it = mp.iBegin(); it != mp.iEnd(); ++it)
    {
        const auto ca = mp.patch(it->first().patch).boundary(it->first().side());
        const auto cb = mp.patch(it->second().patch).boundary(it->second().side());
        ca->eval_into(t, a);
        cb->eval_into(t, b);
        cb->eval_into(tr, br);
        CHECK_NEAR(std::min((a - b).colwise().norm().maxCoeff(), (a - br).colwise().norm().maxCoeff()), 0.0, 1e-8);
    }
}

p2s::PatchResult regionToPatches(const p2s::BinaryImage & img, size_t expectCorners, double patchSize, bool barrier,
                                 p2s::Coarsen coarsen = p2s::Coarsen::Chords)
{
    const p2s::Boundary b = p2s::extractBoundary(img, p2s::RegionInput::Fill, 10);
    const std::vector<int> corners = p2s::detectCorners(b.loop, 30, 8);
    CHECK(corners.size() == expectCorners);
    p2s::LayoutOptions lopt;
    lopt.patchSize = patchSize;
    lopt.coarsen = coarsen;
    p2s::PatchOptions popt;
    popt.barrier = barrier;
    return p2s::buildMultiPatch(b.loop, p2s::buildQuadLayout(b.loop, corners, lopt), popt);
}

// Pipeline as in main: all loops, corners on the fitted spline, trimmed corner rounding, automatic
// window, fold repair. holes / boundaryEdges (optional) receive the hole and boundary edge counts.
p2s::PatchResult imageToPatches(const p2s::BinaryImage & img, double patchSize, size_t * holes = nullptr,
                                size_t * boundaryEdges = nullptr, p2s::Coarsen coarsen = p2s::Coarsen::Chords)
{
    const p2s::Boundary b = p2s::extractBoundary(img, p2s::RegionInput::Auto, 10);
    std::vector<p2s::Polyline> loops = {b.loop};
    loops.insert(loops.end(), b.holes.begin(), b.holes.end());
    p2s::LayoutOptions lopt;
    lopt.patchSize = patchSize;
    lopt.angleWindow = p2s::autoCornerWindow(b.loop);
    lopt.coarsen = coarsen;
    p2s::PatchOptions popt;
    std::vector<std::vector<int>> corners;
    for (size_t l = 0; l < loops.size(); ++l)
    {
        const std::vector<p2s::Corner> cl = p2s::detectCornersOnSpline(loops[l], p2s::CornerOptions());
        corners.push_back(p2s::cornerIndices(cl));
        for (const p2s::Corner & c : cl)
            popt.trim[{static_cast<int>(l), c.index}] = c.trim;
    }
    p2s::QuadLayout layout;
    const p2s::PatchResult res = p2s::buildRepairedMultiPatch(loops, corners, lopt, popt, layout);
    if (holes) *holes = b.holes.size();
    if (boundaryEdges)
    {
        *boundaryEdges = 0;
        for (const std::vector<int> & bl : layout.boundary) *boundaryEdges += bl.size();
    }
    return res;
}

} // namespace

int main()
{
    // Filled square, corner pixel centres (40.5|30.5) .. (159.5|129.5), y up.
    p2s::BinaryImage img = blank(200, 160);
    fillRect(img, 40, 30, 160, 130);
    const p2s::Boundary b = p2s::extractBoundary(img, p2s::RegionInput::Fill, 10);
    const std::vector<p2s::Polyline> sides = p2s::splitAtCorners(b.loop, p2s::detectCorners(b.loop, 30, 8));

    p2s::PatchOptions opt;
    const p2s::PatchResult coons = p2s::buildSinglePatch(sides, opt);
    CHECK(coons.mp.nPatches() == 1);
    CHECK(coons.mp.nBoundary() == 4);
    CHECK(coons.minDetJ > 0);
    for (double e : coons.sideMaxErr)
        CHECK(e <= opt.fit.tol);

    // Parametric corners lie on the image corners (in some orientation).
    gsMatrix<> uv(2, 4), xy;
    uv << 0, 1, 0, 1,
          0, 0, 1, 1;
    coons.mp.patch(0).eval_into(uv, xy);
    const std::vector<std::array<double, 2>> expected = {{{40.5, 30.5}}, {{159.5, 30.5}}, {{40.5, 129.5}}, {{159.5, 129.5}}};
    for (const auto & e : expected)
    {
        double best = 1e9;
        for (index_t j = 0; j < xy.cols(); ++j)
            best = std::min(best, std::hypot(xy(0, j) - e[0], xy(1, j) - e[1]));
        CHECK_NEAR(best, 0.0, 1.0);
    }

    // Barrier optimization keeps the boundary and a valid parametrization.
    opt.barrier = true;
    const p2s::PatchResult bar = p2s::buildSinglePatch(sides, opt);
    CHECK(bar.barrierApplied);
    CHECK(bar.minDetJ > 0);
    const gsMatrix<index_t> bidx = coons.mp.basis(0).allBoundary();
    for (index_t k = 0; k < bidx.rows(); ++k)
        CHECK_NEAR((coons.mp.patch(0).coef(bidx(k, 0)) - bar.mp.patch(0).coef(bidx(k, 0))).norm(), 0.0, 1e-8);

    // Not four corners.
    CHECK_THROWS(p2s::buildSinglePatch(std::vector<p2s::Polyline>(sides.begin(), sides.begin() + 3), opt));

    // L-shape: 2 conforming patches with one interface.
    p2s::BinaryImage limg = blank(240, 240);
    fillRect(limg, 20, 20, 120, 220);
    fillRect(limg, 120, 120, 220, 220);
    const p2s::PatchResult l = regionToPatches(limg, 6, 0, false);
    CHECK(l.mp.nPatches() == 2);
    CHECK(l.mp.nInterfaces() == 1);
    CHECK(l.mp.nBoundary() == 6);
    CHECK(l.minDetJ > 0);
    for (double e : l.sideMaxErr)
        CHECK(e <= 1.0);
    checkConforming(l.mp);

    // Pentagon image: a sixth boundary vertex (even triangle count) gives 2 patches, valid also after
    // barrier optimization.
    const p2s::BinaryImage pimg = p2s::loadBinaryImage(P2S_DATA_DIR "/pentagon.png");
    for (bool barrier : {false, true})
    {
        const p2s::PatchResult pr = regionToPatches(pimg, 5, 0, barrier);
        CHECK(pr.mp.nPatches() == 2);
        CHECK(pr.mp.nBoundary() + 2 * pr.mp.nInterfaces() == 4 * 2);
        CHECK(pr.minDetJ > 0);
        CHECK(pr.barrierApplied == barrier);
        checkConforming(pr.mp);
    }

    // With a patch size: more patches without coarsening, the 2 of z 0 after chord collapse; conforming.
    const p2s::PatchResult pz = regionToPatches(pimg, 5, 80, false, p2s::Coarsen::None);
    CHECK(pz.mp.nPatches() >= 5);
    CHECK(pz.minDetJ > 0);
    checkConforming(pz.mp);
    const p2s::PatchResult pc = regionToPatches(pimg, 5, 80, false);
    CHECK(pc.mp.nPatches() == 2);
    CHECK(pc.minDetJ > 0);
    checkConforming(pc.mp);

    // Curved non-convex region: smooth boundary vertices must not become degenerate patch
    // corners (folded before plan 005 with patch size 80).
    const p2s::BinaryImage cimg = p2s::loadBinaryImage(P2S_DATA_DIR "/curved_region.png");
    for (double z : {0.0, 80.0})
    {
        const p2s::PatchResult cr = regionToPatches(cimg, 3, z, false);
        CHECK(cr.minDetJ > 0);
        checkConforming(cr.mp);
    }

    // Large outline drawing with rounded tips and sharp notches (folded before plan 008).
    const p2s::BinaryImage tree = p2s::loadBinaryImage(P2S_DATA_DIR "/weihnachtsbaum.png");
    for (double z : {0.0, 150.0})
    {
        const p2s::PatchResult tr = imageToPatches(tree, z);
        CHECK(tr.minDetJ > 0);
        CHECK(tr.trimDev < 4);
        for (double e : tr.sideMaxErr)
            CHECK(e <= 1.0);
        checkConforming(tr.mp);
    }

    // Pixel-art whale: non-white mask, smoothed with sigma 14 (plan 009); valid at z 80.
    {
        p2s::BinaryImage wal = p2s::loadBinaryImage(P2S_DATA_DIR "/wal.png", 255);
        CHECK_THROWS(p2s::extractBoundary(wal, p2s::RegionInput::Auto, 10));
        p2s::smoothBinaryImage(wal, 14);
        for (p2s::Coarsen cm : {p2s::Coarsen::Chords, p2s::Coarsen::Blocks})
        {
            const p2s::PatchResult wr = imageToPatches(wal, 80, nullptr, nullptr, cm);
            CHECK(wr.minDetJ > 0);
            for (double e : wr.sideMaxErr)
                CHECK(e <= 1.0);
            checkConforming(wr.mp);
        }
    }

    // Samples without holes at patch sizes 40 and 80, with and without chord collapse: valid,
    // conforming, fitted; collapsing never adds patches.
    for (const char * name : {"quad_filled", "quad_outline", "l_shape", "pentagon", "curved_region", "weihnachtsbaum"})
    {
        const p2s::BinaryImage simg = p2s::loadBinaryImage(std::string(P2S_DATA_DIR) + "/" + name + ".png");
        for (double z : {40.0, 80.0})
        {
            const p2s::PatchResult sn = imageToPatches(simg, z, nullptr, nullptr, p2s::Coarsen::None);
            CHECK(sn.minDetJ > 0);
            for (double e : sn.sideMaxErr)
                CHECK(e <= 1.0);
            checkConforming(sn.mp);
            const p2s::PatchResult sr = imageToPatches(simg, z);
            CHECK(sr.mp.nPatches() <= sn.mp.nPatches());
            CHECK(sr.minDetJ > 0);
            for (double e : sr.sideMaxErr)
                CHECK(e <= 1.0);
            CHECK(sr.mp.nBoundary() + 2 * sr.mp.nInterfaces() == 4 * sr.mp.nPatches());
            checkConforming(sr.mp);
            const p2s::PatchResult sb = imageToPatches(simg, z, nullptr, nullptr, p2s::Coarsen::Blocks);
            CHECK(sb.mp.nPatches() <= sr.mp.nPatches());
            CHECK(sb.minDetJ > 0);
            for (double e : sb.sideMaxErr)
                CHECK(e <= 1.0);
            CHECK(sb.mp.nBoundary() + 2 * sb.mp.nInterfaces() == 4 * sb.mp.nPatches());
            checkConforming(sb.mp);
        }
    }

    // Regions with holes, with and without patch size (z 0 on plate_holes needs the automatic
    // patch size) and every coarsening: valid, conforming, boundary fitted; hole edges are free
    // boundaries (one patch side per layout boundary edge, fewer with blocks).
    for (const auto & [name, nHoles] : std::vector<std::pair<const char *, size_t>>{
             {"annulus", 1}, {"plate_holes", 2}, {"l_shape_hole", 1}})
    {
        const p2s::BinaryImage himg = p2s::loadBinaryImage(std::string(P2S_DATA_DIR) + "/" + name + ".png");
        for (double z : {0.0, 40.0, 80.0})
            for (p2s::Coarsen cm : {p2s::Coarsen::None, p2s::Coarsen::Chords, p2s::Coarsen::Blocks})
        {
            size_t holes = 0, edges = 0;
            const p2s::PatchResult hr = imageToPatches(himg, z, &holes, &edges, cm);
            CHECK(holes == nHoles);
            CHECK(hr.minDetJ > 0);
            for (double e : hr.sideMaxErr)
                CHECK(e <= 1.0);
            CHECK(cm == p2s::Coarsen::Blocks ? hr.mp.nBoundary() <= edges : hr.mp.nBoundary() == edges);
            if (cm == p2s::Coarsen::Blocks && std::string(name) == "annulus")
                CHECK(hr.mp.nPatches() <= 4); // a ring without singular vertices: cut closed strips
            CHECK(hr.mp.nBoundary() + 2 * hr.mp.nInterfaces() == 4 * hr.mp.nPatches());
            checkConforming(hr.mp);
        }
    }

    return TEST_RESULT();
}
