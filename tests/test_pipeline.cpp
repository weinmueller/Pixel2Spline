#include "check.h"

#include "pipeline.h"

#include <gismo.h>

#include <algorithm>
#include <fstream>
#include <string>

namespace
{

p2s::BinaryImage sample(const char * name)
{
    return p2s::loadBinaryImage(std::string(P2S_DATA_DIR "/") + name + ".png");
}

// Reads an XML string with the regular G+Smo reader (through a file in the working directory).
gismo::gsFileData<> readBack(const std::string & xml, const std::string & name)
{
    const std::string path = "test_pipeline_" + name + ".xml";
    std::ofstream(path) << xml;
    return gismo::gsFileData<>(path);
}

} // namespace

// Figures of the CLI before the pipeline moved out of main.cpp (plan 013); the pipeline must keep them.
int main()
{
    const p2s::RunOptions opt;
    {
        const p2s::CurveRun run = p2s::runCurve(sample("open_curve"), opt);
        CHECK(run.line.pts.size() == 465 && !run.line.closed);
        CHECK(run.fit.curve.coefs().rows() == 14);
        CHECK_NEAR(run.fit.maxErr, 0.864792, 1e-5);
        CHECK_NEAR(run.fit.meanErr, 0.25908, 1e-5);

        // toXml reads back as the same curve.
        const gismo::gsFileData<> fd = readBack(p2s::toXml(run.fit.curve), "curve");
        CHECK(fd.has<gismo::gsBSpline<>>());
        gismo::memory::unique_ptr<gismo::gsBSpline<>> back = fd.getFirst<gismo::gsBSpline<>>();
        CHECK(back->coefs().rows() == 14);
        CHECK((back->coefs() - run.fit.curve.coefs()).norm() < 1e-9 * run.fit.curve.coefs().norm());
    }
    {
        const p2s::CurveRun run = p2s::runCurve(sample("closed_curve"), opt);
        CHECK(run.line.pts.size() == 752 && run.line.closed);
        CHECK(run.fit.curve.coefs().rows() == 23);
        CHECK_NEAR(run.fit.maxErr, 0.953039, 1e-5);
    }
    {
        const p2s::PatchRun run = p2s::runPatch(sample("quad_filled"), opt);
        CHECK(!run.hasLayout);
        CHECK(run.boundary.mode == p2s::RegionInput::Fill && run.boundary.loop.pts.size() == 850);
        CHECK(run.corners == 4 && run.result.mp.nPatches() == 1);
        CHECK_NEAR(run.maxErr, 0.937358, 1e-5);
        CHECK_NEAR(run.result.minDetJ, 19611.6, 0.1);
    }
    {
        const p2s::PatchRun run = p2s::runPatch(sample("annulus"), opt);
        CHECK(run.hasLayout && run.layout.quads.size() == 6);
        CHECK(run.boundary.holes.size() == 1 && run.corners == 0);
        CHECK(run.result.mp.nPatches() == 2);
        CHECK_NEAR(run.maxErr, 0.855427, 1e-5);
        CHECK_NEAR(run.result.minDetJ, 4665.22, 0.01);

        const gismo::gsFileData<> fd = readBack(p2s::toXml(run.result.mp), "multipatch");
        gismo::gsMultiPatch<> back;
        CHECK(fd.getFirst(back));
        CHECK(back.nPatches() == 2);
    }
    {
        // Normalized coordinates are scaled by 1/max(width, height).
        p2s::RunOptions norm;
        norm.normalize = true;
        const p2s::CurveRun a = p2s::runCurve(sample("open_curve"), opt);
        const p2s::CurveRun b = p2s::runCurve(sample("open_curve"), norm);
        const p2s::BinaryImage img = sample("open_curve");
        CHECK(((a.fit.curve.coefs() / std::max(img.width, img.height)) - b.fit.curve.coefs()).norm() < 1e-9);
    }
    CHECK_THROWS(p2s::parsePairing("nonsense"));
    CHECK(p2s::parseCoarsen("chords") == p2s::Coarsen::Chords);
    CHECK(p2s::parseRegionInput("outline") == p2s::RegionInput::Outline);
    return TEST_RESULT();
}
