#include "pipeline.h"

#include "skeleton.h"

#include <algorithm>
#include <sstream>
#include <stdexcept>

namespace p2s
{

namespace
{

double coordinateScale(const BinaryImage & img, const RunOptions & opt)
{
    return opt.normalize ? 1.0 / std::max(img.width, img.height) : 1.0;
}

template <class Object>
std::string xmlOf(const Object & obj)
{
    gismo::gsFileData<> fd;
    fd << obj;
    std::ostringstream os;
    os << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
    fd.print(os);
    return os.str();
}

} // namespace

CurveRun runCurve(BinaryImage img, const RunOptions & opt)
{
    smoothBinaryImage(img, opt.smooth);
    const double scale = coordinateScale(img, opt);
    CurveRun run;
    skeletonize(img, opt.spur);
    run.line = traceSkeleton(img);
    run.fit = fitCurve(run.line, opt.fit);
    run.fit.curve.coefs() *= scale;
    return run;
}

PatchRun runPatch(BinaryImage img, const RunOptions & opt)
{
    smoothBinaryImage(img, opt.smooth);
    const double scale = coordinateScale(img, opt);
    PatchRun run;
    run.boundary = extractBoundary(img, opt.region, opt.spur, opt.minHole);
    const Boundary & bnd = run.boundary;
    std::vector<Polyline> loops = {bnd.loop};
    loops.insert(loops.end(), bnd.holes.begin(), bnd.holes.end());
    const int window = opt.cornerWindow > 0 ? opt.cornerWindow : autoCornerWindow(bnd.loop);

    PatchOptions popt;
    popt.fit     = opt.fit;
    popt.barrier = opt.barrier;
    std::vector<std::vector<int>> corners;
    for (size_t l = 0; l < loops.size(); ++l)
    {
        const std::vector<Corner> cdet = detectCornersOnSpline(loops[l], opt.corners);
        corners.push_back(cornerIndices(cdet));
        run.corners += cdet.size();
        for (const Corner & c : cdet)
            popt.trim[{static_cast<int>(l), c.index}] = c.trim;
    }
    if (loops.size() == 1 && corners[0].size() == 4 && opt.layout.patchSize <= 0)
        run.result = buildSinglePatch(bnd.loop, corners[0], popt);
    else
    {
        LayoutOptions lopt = opt.layout;
        lopt.angleWindow = window;
        run.result = buildRepairedMultiPatch(loops, corners, lopt, popt, run.layout);
        run.hasLayout = true;
    }
    run.maxErr = *std::max_element(run.result.sideMaxErr.begin(), run.result.sideMaxErr.end());
    for (size_t k = 0; k < run.result.mp.nPatches(); ++k)
        run.result.mp.patch(k).coefs() *= scale;
    return run;
}

RegionInput parseRegionInput(const std::string & s)
{
    if (s == "auto")    return RegionInput::Auto;
    if (s == "fill")    return RegionInput::Fill;
    if (s == "outline") return RegionInput::Outline;
    throw std::invalid_argument("unknown region '" + s + "' (auto, fill, outline)");
}

Pairing parsePairing(const std::string & s)
{
    if (s == "matching") return Pairing::Matching;
    if (s == "greedy")   return Pairing::Greedy;
    throw std::invalid_argument("unknown pairing '" + s + "' (matching, greedy)");
}

Coarsen parseCoarsen(const std::string & s)
{
    if (s == "blocks") return Coarsen::Blocks;
    if (s == "chords") return Coarsen::Chords;
    if (s == "none")   return Coarsen::None;
    throw std::invalid_argument("unknown coarsening '" + s + "' (blocks, chords, none)");
}

std::string toXml(const gismo::gsGeometry<> & g) { return xmlOf(g); }
std::string toXml(const gismo::gsMultiPatch<> & mp) { return xmlOf(mp); }

} // namespace p2s
