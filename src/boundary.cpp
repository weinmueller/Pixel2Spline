#include "boundary.h"

#include "skeleton.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace p2s
{

namespace
{

// Clockwise ring in image coordinates (y down), starting at W.
constexpr int MX[8] = {-1, -1, 0, 1, 1, 1, 0, -1};
constexpr int MY[8] = {0, -1, -1, -1, 0, 1, 1, 1};

// Labels connected components; 8-connected for black, 4-connected for white pixels.
std::vector<int> label(const BinaryImage & img, bool black, std::vector<int> & sizes,
                       std::vector<char> & touchesBorder)
{
    std::vector<int> lab(img.data.size(), -1);
    std::vector<std::pair<int, int>> stack;
    const int step = black ? 1 : 2; // 4-neighbours are the even ring entries (W, N, E, S)
    for (int y = 0; y < img.height; ++y)
        for (int x = 0; x < img.width; ++x)
        {
            if (img.at(x, y) != black || lab[y * img.width + x] >= 0)
                continue;
            const int id = static_cast<int>(sizes.size());
            sizes.push_back(0);
            touchesBorder.push_back(0);
            stack.emplace_back(x, y);
            lab[y * img.width + x] = id;
            while (!stack.empty())
            {
                auto [cx, cy] = stack.back();
                stack.pop_back();
                ++sizes[id];
                for (int k = 0; k < 8; k += step)
                {
                    const int nx = cx + MX[k], ny = cy + MY[k];
                    if (nx < 0 || ny < 0 || nx >= img.width || ny >= img.height)
                        touchesBorder[id] = 1;
                    else if (img.at(nx, ny) == black && lab[ny * img.width + nx] < 0)
                    {
                        lab[ny * img.width + nx] = id;
                        stack.emplace_back(nx, ny);
                    }
                }
            }
        }
    return lab;
}

// Keeps the largest black component; throws if a second one is of similar size.
// Returns the area of the largest white region it encloses.
int keepSingleRegion(BinaryImage & img)
{
    std::vector<int> sizes;
    std::vector<char> border;
    const std::vector<int> lab = label(img, true, sizes, border);
    if (sizes.empty())
        throw std::runtime_error("no black region found in image");

    std::vector<int> order(sizes.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = static_cast<int>(i);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return sizes[a] > sizes[b]; });
    if (order.size() > 1 && sizes[order[1]] > 0.2 * sizes[order[0]])
        throw std::runtime_error("image contains several regions of similar size");
    for (size_t i = 0; i < img.data.size(); ++i)
        img.data[i] = lab[i] == order[0];

    std::vector<int> wSizes;
    std::vector<char> wBorder;
    label(img, false, wSizes, wBorder);
    int hole = 0;
    for (size_t i = 0; i < wSizes.size(); ++i)
        if (!wBorder[i]) hole = std::max(hole, wSizes[i]);
    return hole;
}

int countBlack(const BinaryImage & img)
{
    return static_cast<int>(std::count(img.data.begin(), img.data.end(), 1));
}

// Moore neighbour tracing with Jacob's stopping criterion.
Polyline traceContour(const BinaryImage & img)
{
    int sx = -1, sy = -1;
    for (int i = 0; i < static_cast<int>(img.data.size()) && sx < 0; ++i)
        if (img.data[i]) { sx = i % img.width; sy = i / img.width; }

    Polyline line;
    line.closed = true;
    line.pts.push_back({sx + 0.5, img.height - sy - 0.5});

    int cx = sx, cy = sy, back = 0; // backtrack neighbour index, W of start is white
    const int bx0 = sx - 1, by0 = sy;
    const size_t maxSteps = 4 * img.data.size();
    for (size_t step = 0; step < maxSteps; ++step)
    {
        int k = -1;
        for (int i = 1; i <= 8; ++i)
        {
            const int j = (back + i) % 8;
            if (img.at(cx + MX[j], cy + MY[j])) { k = j; break; }
        }
        if (k < 0)
            break; // single pixel
        const int bx = cx + MX[(k + 7) % 8], by = cy + MY[(k + 7) % 8];
        cx += MX[k];
        cy += MY[k];
        for (int j = 0; j < 8; ++j)
            if (MX[j] == bx - cx && MY[j] == by - cy) { back = j; break; }
        if (cx == sx && cy == sy && bx == bx0 && by == by0)
            return line;
        line.pts.push_back({cx + 0.5, img.height - cy - 0.5});
    }
    if (line.pts.size() < 3)
        throw std::runtime_error("region is too small");
    throw std::runtime_error("contour tracing did not terminate");
}

void makeCounterClockwise(Polyline & line)
{
    double area = 0;
    const size_t n = line.pts.size();
    for (size_t i = 0; i < n; ++i)
    {
        const auto & a = line.pts[i];
        const auto & b = line.pts[(i + 1) % n];
        area += a[0] * b[1] - b[0] * a[1];
    }
    if (area < 0)
        std::reverse(line.pts.begin(), line.pts.end());
}

} // namespace

Boundary extractBoundary(const BinaryImage & input, RegionInput mode, int maxSpurLength)
{
    BinaryImage img = input;
    const int hole = keepSingleRegion(img);

    Boundary b;
    if (mode == RegionInput::Auto)
    {
        const double ratio = static_cast<double>(hole) / countBlack(img);
        if (ratio >= 0.2)
            mode = RegionInput::Outline;
        else if (ratio < 0.02)
            mode = RegionInput::Fill;
        else
            throw std::runtime_error("cannot tell filled region from outline; use --input fill|outline");
    }
    b.mode = mode;

    if (mode == RegionInput::Fill)
        b.loop = traceContour(img);
    else
    {
        skeletonize(img, maxSpurLength);
        b.loop = traceSkeleton(img);
        if (!b.loop.closed)
            throw std::runtime_error("outline is not closed");
    }
    makeCounterClockwise(b.loop);
    return b;
}

std::vector<int> detectCorners(const Polyline & loop, double angleDeg, int window)
{
    const int n = static_cast<int>(loop.pts.size());
    if (n < 2 * window + 1)
        throw std::runtime_error("boundary too short for corner detection");

    std::vector<double> angle(n);
    for (int i = 0; i < n; ++i)
    {
        const auto & p = loop.pts[i];
        const auto & a = loop.pts[(i - window + n) % n];
        const auto & c = loop.pts[(i + window) % n];
        const double ux = p[0] - a[0], uy = p[1] - a[1];
        const double vx = c[0] - p[0], vy = c[1] - p[1];
        angle[i] = std::abs(std::atan2(ux * vy - uy * vx, ux * vx + uy * vy)) * 180.0 / M_PI;
    }

    std::vector<int> cand;
    for (int i = 0; i < n; ++i)
        if (angle[i] > angleDeg) cand.push_back(i);
    std::stable_sort(cand.begin(), cand.end(), [&](int a, int b) { return angle[a] > angle[b]; });

    std::vector<int> corners;
    for (int i : cand)
    {
        bool isolated = true;
        for (int c : corners)
        {
            const int d = std::abs(i - c);
            if (std::min(d, n - d) <= window) { isolated = false; break; }
        }
        if (isolated) corners.push_back(i);
    }
    std::sort(corners.begin(), corners.end());
    return corners;
}

std::vector<Polyline> splitAtCorners(const Polyline & loop, const std::vector<int> & corners)
{
    if (corners.empty())
        throw std::runtime_error("boundary has no corners (try a smaller --corner-angle)");
    const int n = static_cast<int>(loop.pts.size());
    const int m = static_cast<int>(corners.size());
    std::vector<Polyline> pieces(m);
    for (int j = 0; j < m; ++j)
    {
        const int a = corners[j];
        int b = corners[(j + 1) % m];
        if (b <= a) b += n;
        for (int i = a; i <= b; ++i)
            pieces[j].pts.push_back(loop.pts[i % n]);
    }
    return pieces;
}

} // namespace p2s
