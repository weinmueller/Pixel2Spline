#include "classify.h"
#include "pipeline.h"

#include <gismo.h>

#include <exception>

using namespace gismo;

namespace
{

std::string xmlName(const std::string & output)
{
    return output + (util::ends_with(output, ".xml") ? "" : ".xml");
}

} // namespace

int main(int argc, char * argv[])
{
    std::string input, output = "curve", inputMode = "auto", pairing = "matching", coarsen = "blocks";
    index_t degree = 3, maxCtrl = 200, threshold = 128, spur = 10, cornerWindow = 0, minHole = -1;
    real_t tol = 1.0, cornerAngle = 30, patchSize = 0, maxBoundaryAngle = 150, maxEdgeTurn = 90,
           cornerScale = 32, cornerFitTol = 2, smooth = 0;
    bool normalize = false, patch = false, barrier = false, autoShape = false;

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
    cmd.addSwitch("auto", "Classify the image first: an open curve is fitted, a closed curve or a region becomes a patch", autoShape);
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
        const p2s::BinaryImage img = p2s::loadBinaryImage(input, static_cast<int>(threshold));

        p2s::RunOptions opt;
        opt.fit.degree  = static_cast<int>(degree);
        opt.fit.tol     = tol;
        opt.fit.maxCtrl = static_cast<int>(maxCtrl);
        opt.smooth      = smooth;
        opt.spur        = static_cast<int>(spur);
        opt.normalize   = normalize;

        if (autoShape)
        {
            p2s::BinaryImage smoothed = img;
            p2s::smoothBinaryImage(smoothed, smooth);
            const p2s::Shape shape = p2s::classifyShape(smoothed, opt.spur).shape;
            gsInfo << "shape       : " << p2s::shapeName(shape) << "\n";
            patch = shape != p2s::Shape::OpenCurve;
        }

        if (patch)
        {
            opt.region          = p2s::parseRegionInput(inputMode);
            opt.minHole         = static_cast<int>(minHole);
            opt.corners.angleDeg = cornerAngle;
            opt.corners.scale    = cornerScale;
            opt.corners.fitTol   = cornerFitTol;
            opt.cornerWindow    = static_cast<int>(cornerWindow);
            opt.barrier         = barrier;
            opt.layout.patchSize        = patchSize;
            opt.layout.maxBoundaryAngle = maxBoundaryAngle;
            opt.layout.maxEdgeTurn      = maxEdgeTurn;
            opt.layout.pairing          = p2s::parsePairing(pairing);
            opt.layout.coarsen          = p2s::parseCoarsen(coarsen);

            const p2s::PatchRun run = p2s::runPatch(img, opt);
            const p2s::PatchResult & res = run.result;
            const p2s::Boundary & bnd = run.boundary;
            if (run.hasLayout)
            {
                const p2s::QuadLayout & layout = run.layout;
                gsInfo << "layout      : " << layout.triangles << " triangles, " << layout.paired
                       << " pairs (" << layout.triangles - 2 * layout.paired << " unpaired) -> "
                       << layout.quads.size() << " quads";
                if (res.mp.nPatches() != layout.quads.size())
                    gsInfo << " -> " << res.mp.nPatches() << " blocks";
                if (res.patchSize != patchSize)
                    gsInfo << " (patch size " << res.patchSize << " px chosen from the holes)";
                gsInfo << "\n";
            }
            gsWrite(res.mp, output);

            gsInfo << "image       : " << input << " (" << img.width << " x " << img.height << ")\n"
                   << "region      : " << (bnd.mode == p2s::RegionInput::Fill ? "filled" : "outline")
                   << ", " << bnd.loop.pts.size() << " boundary points, " << run.corners << " corners, "
                   << bnd.holes.size() << (bnd.holes.size() == 1 ? " hole" : " holes") << "\n"
                   << "patches     : " << res.mp.nPatches()
                   << (res.barrierApplied ? " (barrier optimized)" : " (Coons)") << "\n"
                   << "max error   : " << run.maxErr << " px (boundary)\n"
                   << "corner trim : " << res.trimDev << " px (max deviation where corner rounding was cut)\n"
                   << "min det J   : " << res.minDetJ << "\n"
                   << "output      : " << xmlName(output) << "\n";
            if (res.minDetJ <= 0)
                gsWarn << "Patch is singular or folded (det J <= 0); try --barrier.\n";
            return 0;
        }

        const p2s::CurveRun run = p2s::runCurve(img, opt);
        const p2s::FitResult & res = run.fit;
        gsWrite(res.curve, output);

        gsInfo << "image       : " << input << " (" << img.width << " x " << img.height << ")\n"
               << "points      : " << run.line.pts.size() << (run.line.closed ? " (closed)" : " (open)") << "\n"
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
