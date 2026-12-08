#include "boundary.h"
#include "check.h"

#include <array>
#include <cmath>
#include <vector>

using p2s::test::blank;
using p2s::test::fillRect;

namespace
{

// Every expected corner has a detected corner within tol.
void checkCorners(const p2s::Polyline & loop, const std::vector<int> & corners,
                  const std::vector<std::array<double, 2>> & expected, double tol)
{
    CHECK(corners.size() == expected.size());
    for (const auto & e : expected)
    {
        double best = 1e9;
        for (int c : corners)
            best = std::min(best, std::hypot(loop.pts[c][0] - e[0], loop.pts[c][1] - e[1]));
        CHECK_NEAR(best, 0.0, tol);
    }
}

bool counterClockwise(const p2s::Polyline & loop)
{
    double area = 0;
    const size_t n = loop.pts.size();
    for (size_t i = 0; i < n; ++i)
        area += loop.pts[i][0] * loop.pts[(i + 1) % n][1] - loop.pts[(i + 1) % n][0] * loop.pts[i][1];
    return area > 0;
}

} // namespace

int main()
{
    // Filled square, pixels x 40..159, y 30..129 (y down) in a 200 x 160 image.
    p2s::BinaryImage filled = blank(200, 160);
    fillRect(filled, 40, 30, 160, 130);
    fillRect(filled, 5, 5, 8, 8); // small noise blob, must be ignored
    const p2s::Boundary bf = p2s::extractBoundary(filled, p2s::RegionInput::Auto, 10);
    CHECK(bf.mode == p2s::RegionInput::Fill);
    CHECK(bf.loop.closed);
    CHECK(counterClockwise(bf.loop));
    const std::vector<int> cf = p2s::detectCorners(bf.loop, 30, 8);
    checkCorners(bf.loop, cf, {{{40.5, 129.5}}, {{159.5, 129.5}}, {{159.5, 30.5}}, {{40.5, 30.5}}}, 1.0);

    // Same square as a 6 px wide outline; centreline at x 43 / 157, y 33 / 127 (y up).
    p2s::BinaryImage outline = filled;
    fillRect(outline, 46, 36, 154, 124, false);
    const p2s::Boundary bo = p2s::extractBoundary(outline, p2s::RegionInput::Auto, 10);
    CHECK(bo.mode == p2s::RegionInput::Outline);
    CHECK(counterClockwise(bo.loop));
    const std::vector<int> co = p2s::detectCorners(bo.loop, 30, 8);
    checkCorners(bo.loop, co, {{{43, 127}}, {{157, 127}}, {{157, 33}}, {{43, 33}}}, 2.0); // skeleton: half-pixel offset + thinning

    // Forced mode overrides detection.
    CHECK(p2s::extractBoundary(outline, p2s::RegionInput::Fill, 10).mode == p2s::RegionInput::Fill);

    // Split: one piece per side, consecutive pieces share their corner.
    const std::vector<p2s::Polyline> sides = p2s::splitAtCorners(bf.loop, cf);
    CHECK(sides.size() == 4);
    for (size_t j = 0; j < sides.size(); ++j)
    {
        CHECK(!sides[j].closed);
        CHECK(sides[j].pts.back() == sides[(j + 1) % sides.size()].pts.front());
    }

    // Two regions of similar size are ambiguous; an empty image has no region.
    p2s::BinaryImage two = blank(200, 100);
    fillRect(two, 10, 10, 60, 60);
    fillRect(two, 100, 10, 150, 60);
    CHECK_THROWS(p2s::extractBoundary(two, p2s::RegionInput::Auto, 10));
    CHECK_THROWS(p2s::extractBoundary(blank(50, 50), p2s::RegionInput::Auto, 10));

    return TEST_RESULT();
}
