#include "fit.h"
#include "image.h"
#include "skeleton.h"
#include "trace.h"

#include <gismo.h>

#include <algorithm>
#include <exception>

using namespace gismo;

int main(int argc, char * argv[])
{
    std::string input, output = "curve";
    index_t degree = 3, maxCtrl = 200, threshold = 128, spur = 10;
    real_t tol = 1.0;
    bool normalize = false;

    gsCmdLine cmd("Fits a B-spline curve to the black curve in an image and writes G+Smo XML.");
    cmd.addString("i", "input", "Input image (PNG, JPG, BMP, ...)", input);
    cmd.addString("o", "output", "Output file (.xml is appended)", output);
    cmd.addInt("d", "degree", "Spline degree", degree);
    cmd.addReal("t", "tol", "Max point distance in pixels", tol);
    cmd.addInt("m", "max-ctrl", "Max number of control points", maxCtrl);
    cmd.addInt("b", "threshold", "Grey value below which a pixel is black (0-255)", threshold);
    cmd.addInt("s", "spur", "Max length of skeleton side branches to prune (pixels)", spur);
    cmd.addSwitch("n", "normalize", "Scale coordinates by 1/max(width, height)", normalize);
    try { cmd.getValues(argc, argv); } catch (int rv) { return rv; }

    if (input.empty())
    {
        gsInfo << "No input image given, see --help.\n";
        return 1;
    }

    try
    {
        p2s::BinaryImage img = p2s::loadBinaryImage(input, static_cast<int>(threshold));
        p2s::skeletonize(img, static_cast<int>(spur));
        const p2s::Polyline line = p2s::traceSkeleton(img);

        p2s::FitOptions opt;
        opt.degree  = static_cast<int>(degree);
        opt.tol     = tol;
        opt.maxCtrl = static_cast<int>(maxCtrl);
        p2s::FitResult res = p2s::fitCurve(line, opt);

        if (normalize)
            res.curve.coefs() /= static_cast<real_t>(std::max(img.width, img.height));

        gsWrite(res.curve, output);

        gsInfo << "image       : " << input << " (" << img.width << " x " << img.height << ")\n"
               << "points      : " << line.pts.size() << (line.closed ? " (closed)" : " (open)") << "\n"
               << "degree      : " << degree << "\n"
               << "ctrl points : " << res.curve.coefs().rows() << "\n"
               << "max error   : " << res.maxErr << " px\n"
               << "mean error  : " << res.meanErr << " px\n"
               << "output      : " << output << (util::ends_with(output, ".xml") ? "" : ".xml") << "\n";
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
