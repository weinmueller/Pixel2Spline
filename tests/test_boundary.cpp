#include "boundary.h"
#include "check.h"

#include <array>
#include <cmath>
#include <string>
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

double signedArea(const p2s::Polyline & loop)
{
    double area = 0;
    const size_t n = loop.pts.size();
    for (size_t i = 0; i < n; ++i)
        area += loop.pts[i][0] * loop.pts[(i + 1) % n][1] - loop.pts[(i + 1) % n][0] * loop.pts[i][1];
    return area / 2;
}

bool counterClockwise(const p2s::Polyline & loop) { return signedArea(loop) > 0; }

// Disc of radius r around (cx, cy), image coordinates.
void fillDisc(p2s::BinaryImage & img, double cx, double cy, double r, bool v = true)
{
    for (int y = 0; y < img.height; ++y)
        for (int x = 0; x < img.width; ++x)
            if (std::hypot(x + 0.5 - cx, y + 0.5 - cy) <= r) img.set(x, y, v);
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
    CHECK(bf.holes.empty());
    CHECK(counterClockwise(bf.loop));
    const std::vector<int> cf = p2s::detectCorners(bf.loop, 30, 8);
    checkCorners(bf.loop, cf, {{{40.5, 129.5}}, {{159.5, 129.5}}, {{159.5, 30.5}}, {{40.5, 30.5}}}, 1.0);

    // Same square as a 6 px wide outline; centreline at x 43 / 157, y 33 / 127 (y up).
    p2s::BinaryImage outline = filled;
    fillRect(outline, 46, 36, 154, 124, false);
    const p2s::Boundary bo = p2s::extractBoundary(outline, p2s::RegionInput::Auto, 10);
    CHECK(bo.mode == p2s::RegionInput::Outline);
    CHECK(bo.holes.empty());
    CHECK(counterClockwise(bo.loop));
    const std::vector<int> co = p2s::detectCorners(bo.loop, 30, 8);
    checkCorners(bo.loop, co, {{{43, 127}}, {{157, 127}}, {{157, 33}}, {{43, 33}}}, 2.0); // skeleton: half-pixel offset + thinning

    // Forced mode overrides detection; as a fill the outline has its interior as a hole.
    {
        const p2s::Boundary forced = p2s::extractBoundary(outline, p2s::RegionInput::Fill, 10);
        CHECK(forced.mode == p2s::RegionInput::Fill);
        CHECK(forced.holes.size() == 1);
    }

    // Plate with a round hole (r 25), a square hole (40 x 40) and a 3 x 3 hole below the minimum.
    {
        p2s::BinaryImage plate = blank(300, 200);
        fillRect(plate, 20, 20, 280, 180);
        fillDisc(plate, 90, 100, 25, false);
        fillRect(plate, 170, 80, 210, 120, false);
        fillRect(plate, 240, 40, 243, 43, false);
        const p2s::Boundary bp = p2s::extractBoundary(plate, p2s::RegionInput::Auto, 10);
        CHECK(bp.mode == p2s::RegionInput::Fill);
        CHECK(bp.holes.size() == 2);
        double holeArea = 0;
        for (const p2s::Polyline & h : bp.holes)
        {
            CHECK(h.closed);
            CHECK(!counterClockwise(h));
            holeArea -= signedArea(h);
            for (const auto & p : h.pts) // black pixel centres inside the plate, not on the outer contour
                CHECK(p[0] > 21 && p[0] < 279 && p[1] > 21 && p[1] < 179
                      && plate.at(static_cast<int>(p[0]), 200 - 1 - static_cast<int>(p[1])));
        }
        // Contours through the black pixel centres around each hole enclose about the hole areas
        // plus half a pixel ring: pi (25.5)^2 + 41^2.
        CHECK_NEAR(holeArea, M_PI * 25.5 * 25.5 + 41 * 41, 120);
        CHECK(p2s::extractBoundary(plate, p2s::RegionInput::Auto, 10, 5).holes.size() == 3);
        CHECK(p2s::extractBoundary(plate, p2s::RegionInput::Auto, 10, 1700).holes.size() == 1);
    }

    // Ring with a 40 px wall around a 120 px hole is a filled region with one hole; with a 6 px
    // wall it is an outline.
    {
        p2s::BinaryImage ring = blank(300, 300);
        fillDisc(ring, 150, 150, 100);
        fillDisc(ring, 150, 150, 60, false);
        const p2s::Boundary br = p2s::extractBoundary(ring, p2s::RegionInput::Auto, 10);
        CHECK(br.mode == p2s::RegionInput::Fill);
        CHECK(br.holes.size() == 1);
        CHECK(counterClockwise(br.loop) && !counterClockwise(br.holes[0]));

        p2s::BinaryImage thin = blank(300, 300);
        fillDisc(thin, 150, 150, 100);
        fillDisc(thin, 150, 150, 94, false);
        CHECK(p2s::extractBoundary(thin, p2s::RegionInput::Auto, 10).mode == p2s::RegionInput::Outline);
    }

    // Sample images keep their mode; filled samples have no holes.
    for (const char * name : {"quad_filled", "l_shape", "pentagon", "curved_region"})
    {
        const p2s::Boundary s = p2s::extractBoundary(
            p2s::loadBinaryImage(std::string(P2S_DATA_DIR) + "/" + name + ".png"), p2s::RegionInput::Auto, 10);
        CHECK(s.mode == p2s::RegionInput::Fill && s.holes.empty());
    }
    for (const char * name : {"quad_outline", "closed_curve", "weihnachtsbaum"})
        CHECK(p2s::extractBoundary(p2s::loadBinaryImage(std::string(P2S_DATA_DIR) + "/" + name + ".png"),
                                   p2s::RegionInput::Auto, 10).mode == p2s::RegionInput::Outline);

    // Split: one piece per side, consecutive pieces share their corner.
    const std::vector<p2s::Polyline> sides = p2s::splitAtCorners(bf.loop, cf);
    CHECK(sides.size() == 4);
    for (size_t j = 0; j < sides.size(); ++j)
    {
        CHECK(!sides[j].closed);
        CHECK(sides[j].pts.back() == sides[(j + 1) % sides.size()].pts.front());
    }

    // Corners on the fitted spline: same corners for the filled square and its outline.
    const std::vector<p2s::Corner> sf = p2s::detectCornersOnSpline(bf.loop, p2s::CornerOptions());
    checkCorners(bf.loop, p2s::cornerIndices(sf), {{{40.5, 129.5}}, {{159.5, 129.5}}, {{159.5, 30.5}}, {{40.5, 30.5}}}, 1.0);
    for (const p2s::Corner & c : sf)
        CHECK_NEAR(c.turn, 90.0, 10.0);
    checkCorners(bo.loop, p2s::cornerIndices(p2s::detectCornersOnSpline(bo.loop, p2s::CornerOptions())),
                 {{{43, 127}}, {{157, 127}}, {{157, 33}}, {{43, 33}}}, 2.0);

    // Square 200 x 200 with corners rounded to radius 15, sampled at 1 unit: corners at the arc
    // midpoints, radius about 15, trimmed by about the arc length on either side (capped at L/2).
    {
        p2s::Polyline rl;
        rl.closed = true;
        const double r = 15, h = 100 - r;
        const double cx[4] = {h, -h, -h, h}, cy[4] = {h, h, -h, -h};
        std::vector<std::array<double, 2>> apex;
        for (int q = 0; q < 4; ++q)
        {
            const double a0 = q * M_PI / 2;
            for (int k = 0; k < 24; ++k) // quarter arc, length 23.6
                rl.pts.push_back({cx[q] + r * std::cos(a0 + k * M_PI / 48), cy[q] + r * std::sin(a0 + k * M_PI / 48)});
            apex.push_back({cx[q] + r * std::cos(a0 + M_PI / 4), cy[q] + r * std::sin(a0 + M_PI / 4)});
            const auto & e = std::array<double, 2>{cx[q] + r * std::cos(a0 + M_PI / 2), cy[q] + r * std::sin(a0 + M_PI / 2)};
            const auto & f = std::array<double, 2>{cx[(q + 1) % 4] + r * std::cos(a0 + M_PI / 2), cy[(q + 1) % 4] + r * std::sin(a0 + M_PI / 2)};
            for (int k = 0; k < 170; ++k)
                rl.pts.push_back({e[0] + (f[0] - e[0]) * k / 170, e[1] + (f[1] - e[1]) * k / 170});
        }
        const std::vector<p2s::Corner> rc = p2s::detectCornersOnSpline(rl, p2s::CornerOptions());
        checkCorners(rl, p2s::cornerIndices(rc), apex, 1.5);
        for (const p2s::Corner & c : rc)
        {
            CHECK_NEAR(c.radius, r, 0.3 * r);
            CHECK(c.trim > 8 && c.trim <= 16 + 1e-9);
        }
    }

    // Smooth circle (radius 100): no corners.
    {
        p2s::Polyline circle;
        circle.closed = true;
        for (int k = 0; k < 628; ++k)
            circle.pts.push_back({100 * std::cos(k / 100.0), 100 * std::sin(k / 100.0)});
        CHECK(p2s::detectCornersOnSpline(circle, p2s::CornerOptions()).empty());
        // Small circle (radius 30): turns about 60 degrees over the scale, but uniformly.
        p2s::Polyline small;
        small.closed = true;
        for (int k = 0; k < 188; ++k)
            small.pts.push_back({30 * std::cos(k / 30.0), 30 * std::sin(k / 30.0)});
        CHECK(p2s::detectCornersOnSpline(small, p2s::CornerOptions()).empty());
    }

    // Trimming replaces points near the ends by chord points and keeps the end points.
    {
        p2s::Polyline hook; // up 10, then right 30
        for (int k = 0; k <= 10; ++k) hook.pts.push_back({0, double(k)});
        for (int k = 1; k <= 30; ++k) hook.pts.push_back({double(k), 10});
        const p2s::Polyline t = p2s::trimmedPiece(hook, 15, 0);
        CHECK(t.pts.size() == hook.pts.size());
        CHECK(t.pts.front() == hook.pts.front() && t.pts.back() == hook.pts.back());
        for (size_t k = 1; k <= 15; ++k) // on the chord (0,0) -> (6,10)
            CHECK_NEAR(t.pts[k][0] * 10 - t.pts[k][1] * 6, 0.0, 1e-9);
        CHECK(t.pts[16] == hook.pts[16]);
    }

    // Two regions of similar size are ambiguous; an empty image has no region.
    p2s::BinaryImage two = blank(200, 100);
    fillRect(two, 10, 10, 60, 60);
    fillRect(two, 100, 10, 150, 60);
    CHECK_THROWS(p2s::extractBoundary(two, p2s::RegionInput::Auto, 10));
    CHECK_THROWS(p2s::extractBoundary(blank(50, 50), p2s::RegionInput::Auto, 10));

    // Two squares touching diagonally in one pixel: the contour would visit that pixel twice.
    {
        p2s::BinaryImage pinch = blank(120, 120);
        fillRect(pinch, 10, 10, 60, 60);
        fillRect(pinch, 60, 60, 110, 110);
        std::string msg;
        try { p2s::extractBoundary(pinch, p2s::RegionInput::Fill, 10); }
        catch (const std::exception & e) { msg = e.what(); }
        CHECK(msg.find("touches itself") != std::string::npos);
        CHECK(msg.find("--smooth") != std::string::npos);
    }

    return TEST_RESULT();
}
