// Python module pixel2spline (plan 013): the pipelines of the CLI on encoded image bytes.
#include "classify.h"
#include "pipeline.h"

#include <pybind11/pybind11.h>

#include <stdexcept>
#include <string>

namespace py = pybind11;
using namespace py::literals;

namespace
{

p2s::BinaryImage decode(const std::string & bytes, int threshold)
{
    return p2s::decodeBinaryImage(reinterpret_cast<const unsigned char *>(bytes.data()), bytes.size(), threshold);
}

// Runs f without the GIL; errors about the input (std::runtime_error, std::invalid_argument) become ValueError.
template <class F>
auto compute(F && f)
{
    try
    {
        py::gil_scoped_release release;
        return f();
    }
    catch (const std::invalid_argument & e) { throw py::value_error(e.what()); }
    catch (const std::runtime_error & e)    { throw py::value_error(e.what()); }
}

p2s::RunOptions baseOptions(double smooth, int spur, int degree, double tol, int maxCtrl, bool normalize)
{
    p2s::RunOptions opt;
    opt.smooth      = smooth;
    opt.spur        = spur;
    opt.normalize   = normalize;
    opt.fit.degree  = degree;
    opt.fit.tol     = tol;
    opt.fit.maxCtrl = maxCtrl;
    return opt;
}

py::dict classify(const std::string & image, int threshold, double smooth, int spur)
{
    const auto [img, info] = compute([&] {
        p2s::BinaryImage img = decode(image, threshold);
        p2s::smoothBinaryImage(img, smooth);
        p2s::ShapeInfo info = p2s::classifyShape(img, spur);
        return std::make_pair(std::move(img), info);
    });
    return py::dict("shape"_a = p2s::shapeName(info.shape), "width"_a = img.width, "height"_a = img.height,
                    "black"_a = info.figures.black, "enclosed"_a = info.figures.enclosed,
                    "skeleton"_a = info.figures.skeleton, "stroke_width"_a = info.figures.width());
}

py::dict fitCurve(const std::string & image, int threshold, double smooth, int spur, int degree, double tol,
                  int maxCtrl, bool normalize)
{
    const p2s::RunOptions opt = baseOptions(smooth, spur, degree, tol, maxCtrl, normalize);
    const auto [run, xml] = compute([&] {
        p2s::CurveRun run = p2s::runCurve(decode(image, threshold), opt);
        std::string xml = p2s::toXml(run.fit.curve);
        return std::make_pair(std::move(run), std::move(xml));
    });
    return py::dict("xml"_a = xml, "closed"_a = run.line.closed, "points"_a = run.line.pts.size(),
                    "control_points"_a = run.fit.curve.coefs().rows(), "max_error"_a = run.fit.maxErr,
                    "mean_error"_a = run.fit.meanErr, "converged"_a = run.fit.converged);
}

py::dict buildPatch(const std::string & image, int threshold, double smooth, int spur, int degree, double tol,
                    int maxCtrl, bool normalize, const std::string & region, int minHole, double cornerAngle,
                    double cornerScale, double cornerFitTol, int cornerWindow, bool barrier, double maxBoundaryAngle,
                    double maxEdgeTurn, const std::string & pairing, const std::string & coarsen, double patchSize)
{
    p2s::RunOptions opt = baseOptions(smooth, spur, degree, tol, maxCtrl, normalize);
    const auto [run, xml] = compute([&] {
        opt.region                  = p2s::parseRegionInput(region);
        opt.minHole                 = minHole;
        opt.corners.angleDeg        = cornerAngle;
        opt.corners.scale           = cornerScale;
        opt.corners.fitTol          = cornerFitTol;
        opt.cornerWindow            = cornerWindow;
        opt.barrier                 = barrier;
        opt.layout.maxBoundaryAngle = maxBoundaryAngle;
        opt.layout.maxEdgeTurn      = maxEdgeTurn;
        opt.layout.pairing          = p2s::parsePairing(pairing);
        opt.layout.coarsen          = p2s::parseCoarsen(coarsen);
        opt.layout.patchSize        = patchSize;
        p2s::PatchRun run = p2s::runPatch(decode(image, threshold), opt);
        std::string xml = p2s::toXml(run.result.mp);
        return std::make_pair(std::move(run), std::move(xml));
    });
    return py::dict("xml"_a = xml, "patches"_a = run.result.mp.nPatches(),
                    "region"_a = run.boundary.mode == p2s::RegionInput::Outline ? "outline" : "filled",
                    "holes"_a = run.boundary.holes.size(), "corners"_a = run.corners, "max_error"_a = run.maxErr,
                    "min_det_j"_a = run.result.minDetJ, "barrier_applied"_a = run.result.barrierApplied);
}

} // namespace

PYBIND11_MODULE(pixel2spline, m)
{
    m.doc() = "Pixel2Spline: spline curves and multipatches from black-and-white images, as G+Smo XML. "
              "All functions take the encoded image (PNG, JPG, ...) as bytes and raise ValueError for "
              "images they cannot use. Coordinates are in pixels, y up.";

    m.def("classify", &classify, "image"_a, py::kw_only(), "threshold"_a = 128, "smooth"_a = 0.0, "spur"_a = 10,
          "What the largest black region shows: shape 'open_curve', 'closed_curve' or 'region', plus the figures used.");

    m.def("fit_curve", &fitCurve, "image"_a, py::kw_only(), "threshold"_a = 128, "smooth"_a = 0.0, "spur"_a = 10,
          "degree"_a = 3, "tol"_a = 1.0, "max_ctrl"_a = 200, "normalize"_a = false,
          "B-spline fit of the single (open or closed) curve; xml holds one BSpline.");

    m.def("build_patch", &buildPatch, "image"_a, py::kw_only(), "threshold"_a = 128, "smooth"_a = 0.0,
          "spur"_a = 10, "degree"_a = 3, "tol"_a = 1.0, "max_ctrl"_a = 200, "normalize"_a = false,
          "region"_a = "auto", "min_hole"_a = -1, "corner_angle"_a = 30.0, "corner_scale"_a = 32.0,
          "corner_fit_tol"_a = 2.0, "corner_window"_a = 0, "barrier"_a = false, "max_boundary_angle"_a = 150.0,
          "max_edge_turn"_a = 90.0, "pairing"_a = "matching", "coarsen"_a = "blocks", "patch_size"_a = 0.0,
          "Multipatch of the region (filled or drawn as a closed outline); xml holds a MultiPatch.");
}
