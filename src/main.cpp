#include "boundary.h"
#include "fit.h"
#include "image.h"
#include "multipatch.h"
#include "skeleton.h"
#include "trace.h"

#include <gismo.h>

#include <algorithm>
#include <exception>
#include <stdexcept>

using namespace gismo;

namespace
{

std::string xmlName(const std::string & output)
{
    return output + (util::ends_with(output, ".xml") ? "" : ".xml");
}

p2s::RegionInput parseInput(const std::string & s)
{
    if (s == "auto")    return p2s::RegionInput::Auto;
    if (s == "fill")    return p2s::RegionInput::Fill;
    if (s == "outline") return p2s::RegionInput::Outline;
    throw std::runtime_error("unknown --input '" + s + "' (auto, fill, outline)");
}

p2s::Pairing parsePairing(const std::string & s)
{
    if (s == "matching") return p2s::Pairing::Matching;
    if (s == "greedy")   return p2s::Pairing::Greedy;
    throw std::runtime_error("unknown --pairing '" + s + "' (matching, greedy)");
}

p2s::Coarsen parseCoarsen(const std::string & s)
{
    if (s == "blocks") return p2s::Coarsen::Blocks;
    if (s == "chords") return p2s::Coarsen::Chords;
    if (s == "none")   return p2s::Coarsen::None;
    throw std::runtime_error("unknown --coarsen '" + s + "' (blocks, chords, none)");
}

} // namespace

int main(int argc, char * argv[])
{
    std::string input, output = "curve", inputMode = "auto", pairing = "matching", coarsen = "blocks";
    index_t degree = 3, maxCtrl = 200, threshold = 128, spur = 10, cornerWindow = 0, minHole = -1;
    real_t tol = 1.0, cornerAngle = 30, patchSize = 0, maxBoundaryAngle = 150, maxEdgeTurn = 90,
           cornerScale = 32, cornerFitTol = 2, smooth = 0;
    bool normalize = false, patch = false, barrier = false;

    gsCmdLine cmd("Fits a B-spline curve to the black curve in an image, or (--patch) a B-spline patch "
                  "to the black region, and writes G+Smo XML.");
    cmd.addString("i", "input", "Input image (PNG, JPG, BMP, ...)", input);
    cmd.addString("o", "output", "Output file (.xml is appended)", output);
    cmd.addInt("d", "degree", "Spline degree", degree);
    cmd.addReal("t", "tol", "Max point distance in pixels", tol);
    cmd.addInt("m", "max-ctrl", "Max number of control points", maxCtrl);
    cmd.addInt("b", "threshold", "Grey value below which a pixel is black (0-255)", threshold);
    cmd.addReal("", "smooth", "Gaussian smoothing of the black mask before processing (sigma, pixels; 0: off)", smooth);
    cmd.addInt("s", "spur", "Max length of skeleton side branches to prune (pixels)", spur);
    cmd.addSwitch("n", "normalize", "Scale coordinates by 1/max(width, height)", normalize);
    cmd.addSwitch("p", "patch", "Build a planar patch of the region instead of fitting a curve", patch);
    cmd.addString("r", "region", "Patch mode: region drawn as auto, fill or outline", inputMode);
    cmd.addInt("", "min-hole", "Patch mode: min hole area in pixels; smaller holes are filled (-1: 0.5 % of the region, >= 10)", minHole);
    cmd.addReal("a", "corner-angle", "Patch mode: min turning angle of a corner (degrees)", cornerAngle);
    cmd.addReal("", "corner-scale", "Patch mode: arc length (pixels) over which a corner turns; min corner spacing", cornerScale);
    cmd.addReal("", "corner-fit-tol", "Patch mode: tolerance (pixels) of the smooth boundary fit for corner detection", cornerFitTol);
    cmd.addInt("w", "corner-window", "Patch mode: window (boundary points) for boundary angles and edge turns; 0: automatic", cornerWindow);
    cmd.addSwitch("barrier", "Patch mode: optimize the interior with gsBarrierPatch", barrier);
    cmd.addReal("", "max-boundary-angle", "Patch mode, not 4 corners: boundary points with a larger interior angle (degrees) get >= 2 patches", maxBoundaryAngle);
    cmd.addReal("", "max-edge-turn", "Patch mode, not 4 corners: split boundary edges turning more (degrees)", maxEdgeTurn);
    cmd.addString("", "pairing", "Patch mode, not 4 corners: triangle pairing, matching or greedy", pairing);
    cmd.addString("", "coarsen", "Patch mode, not 4 corners: layout coarsening, blocks (chords, then one patch per block), chords (collapse quad strips) or none", coarsen);
    cmd.addReal("z", "patch-size", "Patch mode, not 4 corners: target patch size in pixels (0: corners only)", patchSize);
    try { cmd.getValues(argc, argv); } catch (int rv) { return rv; }

    if (input.empty())
    {
        gsInfo << "No input image given, see --help.\n";
        return 1;
    }

    try
    {
        p2s::BinaryImage img = p2s::loadBinaryImage(input, static_cast<int>(threshold));
        p2s::smoothBinaryImage(img, smooth);
        const real_t scale = normalize ? real_t(1) / std::max(img.width, img.height) : real_t(1);

        p2s::FitOptions opt;
        opt.degree  = static_cast<int>(degree);
        opt.tol     = tol;
        opt.maxCtrl = static_cast<int>(maxCtrl);

        if (patch)
        {
            const p2s::Boundary bnd = p2s::extractBoundary(img, parseInput(inputMode), static_cast<int>(spur),
                                                           static_cast<int>(minHole));
            std::vector<p2s::Polyline> loops = {bnd.loop};
            loops.insert(loops.end(), bnd.holes.begin(), bnd.holes.end());
            const int window = cornerWindow > 0 ? static_cast<int>(cornerWindow) : p2s::autoCornerWindow(bnd.loop);
            p2s::CornerOptions copt;
            copt.angleDeg = cornerAngle;
            copt.scale    = cornerScale;
            copt.fitTol   = cornerFitTol;

            p2s::PatchOptions popt;
            popt.fit     = opt;
            popt.barrier = barrier;
            std::vector<std::vector<int>> corners;
            size_t nCorners = 0;
            for (size_t l = 0; l < loops.size(); ++l)
            {
                const std::vector<p2s::Corner> cdet = p2s::detectCornersOnSpline(loops[l], copt);
                corners.push_back(p2s::cornerIndices(cdet));
                nCorners += cdet.size();
                for (const p2s::Corner & c : cdet)
                    popt.trim[{static_cast<int>(l), c.index}] = c.trim;
            }
            p2s::PatchResult res;
            if (loops.size() == 1 && corners[0].size() == 4 && patchSize <= 0)
                res = p2s::buildSinglePatch(bnd.loop, corners[0], popt);
            else
            {
                p2s::LayoutOptions lopt;
                lopt.patchSize = patchSize;
                lopt.maxBoundaryAngle = maxBoundaryAngle;
                lopt.maxEdgeTurn = maxEdgeTurn;
                lopt.angleWindow = window;
                lopt.pairing = parsePairing(pairing);
                lopt.coarsen = parseCoarsen(coarsen);
                p2s::QuadLayout layout;
                res = p2s::buildRepairedMultiPatch(loops, corners, lopt, popt, layout);
                gsInfo << "layout      : " << layout.triangles << " triangles, " << layout.paired
                       << " pairs (" << layout.triangles - 2 * layout.paired << " unpaired) -> "
                       << layout.quads.size() << " quads";
                if (res.mp.nPatches() != layout.quads.size())
                    gsInfo << " -> " << res.mp.nPatches() << " blocks";
                if (res.patchSize != patchSize)
                    gsInfo << " (patch size " << res.patchSize << " px chosen from the holes)";
                gsInfo << "\n";
            }
            const double maxErr = *std::max_element(res.sideMaxErr.begin(), res.sideMaxErr.end());
            for (size_t k = 0; k < res.mp.nPatches(); ++k)
                res.mp.patch(k).coefs() *= scale;
            gsWrite(res.mp, output);

            gsInfo << "image       : " << input << " (" << img.width << " x " << img.height << ")\n"
                   << "region      : " << (bnd.mode == p2s::RegionInput::Fill ? "filled" : "outline")
                   << ", " << bnd.loop.pts.size() << " boundary points, " << nCorners << " corners, "
                   << bnd.holes.size() << (bnd.holes.size() == 1 ? " hole" : " holes") << "\n"
                   << "patches     : " << res.mp.nPatches()
                   << (res.barrierApplied ? " (barrier optimized)" : " (Coons)") << "\n"
                   << "max error   : " << maxErr << " px (boundary)\n"
                   << "corner trim : " << res.trimDev << " px (max deviation where corner rounding was cut)\n"
                   << "min det J   : " << res.minDetJ << "\n"
                   << "output      : " << xmlName(output) << "\n";
            if (res.minDetJ <= 0)
                gsWarn << "Patch is singular or folded (det J <= 0); try --barrier.\n";
            return 0;
        }

        p2s::skeletonize(img, static_cast<int>(spur));
        const p2s::Polyline line = p2s::traceSkeleton(img);
        p2s::FitResult res = p2s::fitCurve(line, opt);
        res.curve.coefs() *= scale;
        gsWrite(res.curve, output);

        gsInfo << "image       : " << input << " (" << img.width << " x " << img.height << ")\n"
               << "points      : " << line.pts.size() << (line.closed ? " (closed)" : " (open)") << "\n"
               << "degree      : " << degree << "\n"
               << "ctrl points : " << res.curve.coefs().rows() << "\n"
               << "max error   : " << res.maxErr << " px\n"
               << "mean error  : " << res.meanErr << " px\n"
               << "output      : " << xmlName(output) << "\n";
        if (!res.converged)
            gsWarn << "Tolerance " << tol << " not reached; raise --max-ctrl or --tol.\n";
    }
    catch (const std::exception & e)
    {
        gsInfo << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
