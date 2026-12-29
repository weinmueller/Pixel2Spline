#include "check.h"

#include "classify.h"

#include <cmath>
#include <cstdio>
#include <string>

namespace
{

void print(const std::string & name, const p2s::ShapeInfo & s)
{
    const p2s::StrokeFigures & f = s.figures;
    std::printf("%-22s %-12s path %d black %7d enclosed %7d skeleton %5d width %6.1f width/len %.3f width/sqrt(encl) %.3f\n",
                name.c_str(), p2s::shapeName(s.shape), s.openPath, f.black, f.enclosed, f.skeleton, f.width(),
                f.skeleton > 0 ? f.width() / f.skeleton : 0.0,
                f.enclosed > 0 ? f.width() / std::sqrt(static_cast<double>(f.enclosed)) : 0.0);
}

} // namespace

// Prints the figures of every sample; images given on the command line are only measured.
int main(int argc, char * argv[])
{
    using p2s::Shape;
    struct Sample { const char * file; Shape shape; int threshold; };
    const Sample samples[] = {
        {"open_curve",     Shape::OpenCurve,   128},
        {"drawn_open",     Shape::OpenCurve,   128},
        {"drawn_spiral",   Shape::OpenCurve,   128},
        {"closed_curve",   Shape::ClosedCurve, 128},
        {"quad_outline",   Shape::ClosedCurve, 128},
        {"drawn_closed",   Shape::ClosedCurve, 128},
        {"quad_filled",    Shape::Region,      128},
        {"l_shape",        Shape::Region,      128},
        {"pentagon",       Shape::Region,      128},
        {"curved_region",  Shape::Region,      128},
        {"annulus",        Shape::Region,      128},
        {"plate_holes",    Shape::Region,      128},
        {"l_shape_hole",   Shape::Region,      128},
        {"weihnachtsbaum", Shape::ClosedCurve, 128}, // drawn as an outline
        {"wal",            Shape::Region,      255},
        {"drawn_filled",   Shape::Region,      128},
    };
    for (const Sample & s : samples)
    {
        const std::string file = std::string(P2S_DATA_DIR "/") + s.file + ".png";
        const p2s::ShapeInfo info = p2s::classifyShape(p2s::loadBinaryImage(file, s.threshold), 10);
        print(s.file, info);
        CHECK(info.shape == s.shape);
    }
    for (int i = 1; i < argc; ++i)
        print(argv[i], p2s::classifyShape(p2s::loadBinaryImage(argv[i]), 10));

    // Synthetic: a thin horizontal bar is an open curve, a square a region; an empty image throws.
    {
        p2s::BinaryImage bar = p2s::test::blank(200, 50);
        p2s::test::fillRect(bar, 20, 20, 180, 26);
        CHECK(p2s::classifyShape(bar, 10).shape == Shape::OpenCurve);
        p2s::BinaryImage square = p2s::test::blank(200, 200);
        p2s::test::fillRect(square, 50, 50, 150, 150);
        CHECK(p2s::classifyShape(square, 10).shape == Shape::Region);
        CHECK_THROWS(p2s::classifyShape(p2s::test::blank(20, 20), 10));
    }
    return TEST_RESULT();
}
