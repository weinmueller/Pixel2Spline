#include "boundary.h"

#include "fit.h"
#include "skeleton.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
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
void keepSingleRegion(BinaryImage & img)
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
}

// White components (4-connected) not touching the image border.
struct Holes
{
    std::vector<int>  label;    ///< per pixel, -1 for black
    std::vector<int>  size;     ///< per component
    std::vector<char> enclosed; ///< per component: does not touch the border
    int largest = 0;            ///< area of the largest enclosed component
};

Holes findHoles(const BinaryImage & img)
{
    Holes h;
    std::vector<char> border;
    h.label = label(img, false, h.size, border);
    h.enclosed.resize(border.size());
    for (size_t i = 0; i < border.size(); ++i)
    {
        h.enclosed[i] = !border[i];
        if (h.enclosed[i]) h.largest = std::max(h.largest, h.size[i]);
    }
    return h;
}

int countBlack(const BinaryImage & img)
{
    return static_cast<int>(std::count(img.data.begin(), img.data.end(), 1));
}

// Moore neighbour tracing with Jacob's stopping criterion, from black pixel (sx, sy) whose
// neighbour `back` (ring index) is white; follows the border to that white region.
Polyline traceContour(const BinaryImage & img, int sx, int sy, int back)
{
    Polyline line;
    line.closed = true;
    line.pts.push_back({sx + 0.5, img.height - sy - 0.5});

    int cx = sx, cy = sy;
    const int bx0 = sx + MX[back], by0 = sy + MY[back];
    std::vector<char> visited(img.data.size(), 0);
    visited[sy * img.width + sx] = 1;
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
        if (visited[cy * img.width + cx]++)
            throw std::runtime_error("region touches itself or is one pixel wide at pixel (" + std::to_string(cx)
                                     + ", " + std::to_string(cy) + "); try --smooth");
        line.pts.push_back({cx + 0.5, img.height - cy - 0.5});
    }
    if (line.pts.size() < 3)
        throw std::runtime_error("region is too small");
    throw std::runtime_error("contour tracing did not terminate");
}

// Outer contour: starts at the first black pixel in scan order, whose W neighbour is white.
Polyline traceOuterContour(const BinaryImage & img)
{
    const auto it = std::find(img.data.begin(), img.data.end(), 1);
    const int i = static_cast<int>(it - img.data.begin());
    return traceContour(img, i % img.width, i / img.width, 0);
}

// Inner contour around enclosed white component `id`: starts at the black pixel above its first
// pixel in scan order (S neighbour = ring index 6 is in the hole).
Polyline traceHoleContour(const BinaryImage & img, const Holes & holes, int id)
{
    const auto it = std::find(holes.label.begin(), holes.label.end(), id);
    const int i = static_cast<int>(it - holes.label.begin());
    return traceContour(img, i % img.width, i / img.width - 1, 6);
}

int skeletonLength(const BinaryImage & img, int maxSpurLength)
{
    BinaryImage skel = img;
    skeletonize(skel, maxSpurLength);
    return std::max(1, countBlack(skel));
}

double signedArea(const Polyline & line)
{
    double area = 0;
    const size_t n = line.pts.size();
    for (size_t i = 0; i < n; ++i)
    {
        const auto & a = line.pts[i];
        const auto & b = line.pts[(i + 1) % n];
        area += a[0] * b[1] - b[0] * a[1];
    }
    return area / 2;
}

void orient(Polyline & line, bool counterClockwise)
{
    if ((signedArea(line) > 0) != counterClockwise)
        std::reverse(line.pts.begin(), line.pts.end());
}

} // namespace

StrokeFigures measureStroke(const BinaryImage & input, int maxSpurLength)
{
    BinaryImage img = input;
    keepSingleRegion(img);
    StrokeFigures f;
    f.black    = countBlack(img);
    f.enclosed = findHoles(img).largest;
    f.skeleton = skeletonLength(img, maxSpurLength);
    return f;
}

bool isOutline(const StrokeFigures & f)
{
    // A closed stroke encloses a large white area and is thin relative to it.
    return f.enclosed > 0 && f.enclosed >= 0.2 * f.black
        && f.width() < 0.15 * std::sqrt(static_cast<double>(f.enclosed));
}

Boundary extractBoundary(const BinaryImage & input, RegionInput mode, int maxSpurLength, int minHoleArea)
{
    BinaryImage img = input;
    keepSingleRegion(img);
    const Holes holes = findHoles(img);
    const int black = countBlack(img);

    Boundary b;
    if (mode == RegionInput::Auto)
    {
        StrokeFigures f;
        f.black    = black;
        f.enclosed = holes.largest;
        if (f.enclosed >= 0.2 * f.black) // the skeleton is only needed then
            f.skeleton = skeletonLength(img, maxSpurLength);
        mode = isOutline(f) ? RegionInput::Outline : RegionInput::Fill;
    }
    b.mode = mode;

    if (mode == RegionInput::Outline)
    {
        skeletonize(img, maxSpurLength);
        b.loop = traceSkeleton(img);
        if (!b.loop.closed)
            throw std::runtime_error("outline is not closed");
        orient(b.loop, true);
        return b;
    }

    b.loop = traceOuterContour(img);
    orient(b.loop, true);
    if (minHoleArea < 0)
        minHoleArea = std::max(10, static_cast<int>(std::lround(0.005 * black)));
    for (int id = 0; id < static_cast<int>(holes.size.size()); ++id)
        if (holes.enclosed[id] && holes.size[id] >= minHoleArea)
        {
            b.holes.push_back(traceHoleContour(img, holes, id));
            orient(b.holes.back(), false);
        }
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
            if (std::min(d, n - d) <= 2 * window) { isolated = false; break; }
        }
        if (isolated) corners.push_back(i);
    }
    std::sort(corners.begin(), corners.end());
    return corners;
}

std::vector<Corner> detectCornersOnSpline(const Polyline & loop, const CornerOptions & opt)
{
    const int n = static_cast<int>(loop.pts.size());
    if (n < 8)
        throw std::runtime_error("boundary too short for corner detection");
    Polyline closed = loop;
    closed.closed = true;
    FitOptions fo;
    fo.tol = opt.fitTol;
    fo.maxCtrl = std::max(200, n / 4);
    const gismo::gsBSpline<> c = fitCurve(closed, fo).curve;

    // Dense samples: point, tangent angle (unwrapped), curvature, arc length.
    double perimeter = 0;
    for (int i = 0; i < n; ++i)
        perimeter += std::hypot(loop.pts[(i + 1) % n][0] - loop.pts[i][0], loop.pts[(i + 1) % n][1] - loop.pts[i][1]);
    const int m = std::max(64, static_cast<int>(std::ceil(2 * perimeter)));
    gismo::gsMatrix<> u(1, m), x, d1, d2;
    for (int j = 0; j < m; ++j) u(0, j) = static_cast<double>(j) / m;
    c.eval_into(u, x);
    c.deriv_into(u, d1);
    c.deriv2_into(u, d2);
    std::vector<double> s(m + 1, 0), phi(m), kappa(m);
    for (int j = 0; j < m; ++j)
    {
        const double dx = d1(0, j), dy = d1(1, j);
        phi[j] = std::atan2(dy, dx);
        if (j > 0) phi[j] += 2 * M_PI * std::round((phi[j - 1] - phi[j]) / (2 * M_PI));
        kappa[j] = (dx * d2(1, j) - dy * d2(0, j)) / std::pow(std::hypot(dx, dy), 3);
        const int k = (j + 1) % m;
        s[j + 1] = s[j] + std::hypot(x(0, k) - x(0, j), x(1, k) - x(1, j));
    }
    const double total = s[m], winding = phi[m - 1] - phi[0] + std::remainder(phi[0] - phi[m - 1], 2 * M_PI);
    const double L = opt.scale;
    if (L <= 0)
        throw std::runtime_error("corner scale must be positive");
    // Tangent angle at arc length t (any real t, periodic with winding per lap).
    const auto angleAt = [&](double t) {
        const double lap = std::floor(t / total);
        const double r = t - lap * total;
        const int j = std::min(m - 1, static_cast<int>(std::upper_bound(s.begin(), s.end(), r) - s.begin()) - 1);
        return phi[j] + lap * winding;
    };
    const auto arcDist = [&](double a, double b) { const double d = std::abs(a - b); return std::min(d, total - d); };

    // T: turning over the window; E: excess over the less curved flanking window of the same length,
    // so that constant curvature (a circle of any radius) gives no corner.
    std::vector<double> T(m), E(m);
    for (int j = 0; j < m; ++j)
    {
        T[j] = angleAt(s[j] + L / 2) - angleAt(s[j] - L / 2);
        const double tl = angleAt(s[j] - L / 2) - angleAt(s[j] - 1.5 * L);
        const double tr = angleAt(s[j] + 1.5 * L) - angleAt(s[j] + L / 2);
        const double flank = std::abs(tl) < std::abs(tr) ? tl : tr;
        E[j] = flank * T[j] > 0 ? (std::abs(T[j]) > std::abs(flank) ? T[j] - flank : 0) : T[j];
    }
    std::vector<int> cand;
    for (int j = 0; j < m; ++j)
        if (std::abs(E[j]) * 180 / M_PI > opt.angleDeg && std::abs(E[j]) >= std::abs(E[(j + m - 1) % m]) &&
            std::abs(E[j]) >= std::abs(E[(j + 1) % m]))
            cand.push_back(j);
    std::stable_sort(cand.begin(), cand.end(), [&](int a, int b) { return std::abs(E[a]) > std::abs(E[b]); });

    std::vector<int> peaks;
    for (int j : cand)
    {
        bool isolated = true;
        for (int k : peaks)
            if (arcDist(s[j], s[k]) < L) { isolated = false; break; }
        if (isolated) peaks.push_back(j);
    }

    std::vector<Corner> out;
    for (int j : peaks)
    {
        // Curvature maximum of the same sign inside the window.
        int best = j;
        for (int k = 0; k < m; ++k)
            if (arcDist(s[k], s[j]) <= L / 2 && kappa[k] * T[j] > 0 && std::abs(kappa[k]) > std::abs(kappa[best]))
                best = k;
        // Rounding zone of the fit: curvature above a quarter of the maximum, at most L/2 per side.
        // The corner is placed at the middle of the zone (more stable than the maximum itself).
        int ends[2] = {best, best};
        for (int e = 0; e < 2; ++e)
        {
            const int dir = e == 0 ? -1 : 1;
            int k = best;
            while (true)
            {
                const int k1 = ((k + dir) % m + m) % m;
                if (arcDist(s[k1], s[best]) > L / 2 || kappa[k1] * kappa[best] <= 0 ||
                    std::abs(kappa[k1]) < 0.25 * std::abs(kappa[best]))
                    break;
                k = k1;
            }
            ends[e] = k;
        }
        double zone = s[ends[1]] - s[ends[0]];
        if (zone < 0) zone += total;
        double mid = s[ends[0]] + 0.5 * zone;
        if (mid >= total) mid -= total;
        const int cj = std::min(m - 1, static_cast<int>(std::upper_bound(s.begin(), s.end(), mid) - s.begin()) - 1);

        // Loop point on the normal through the rounding's middle (the nearest loop point would sit
        // beside the corner, since the rounding cuts it): least offset from the normal line among
        // the loop points near the middle.
        Corner cr;
        const double tx = d1(0, cj), ty = d1(1, cj), tl = std::hypot(tx, ty);
        double dmin = 1e300;
        for (int i = 0; i < n; ++i)
            dmin = std::min(dmin, std::hypot(loop.pts[i][0] - x(0, cj), loop.pts[i][1] - x(1, cj)));
        double off = 1e300;
        for (int i = 0; i < n; ++i)
        {
            const double dx = loop.pts[i][0] - x(0, cj), dy = loop.pts[i][1] - x(1, cj);
            if (std::hypot(dx, dy) > 2 * dmin + 2)
                continue;
            const double o = std::abs(dx * tx + dy * ty) / tl; // offset along the tangent
            if (o < off) { off = o; cr.index = i; }
        }
        cr.radius = 1 / std::max(std::abs(kappa[best]), 1e-12);
        cr.turn = T[j] * 180 / M_PI;
        cr.trim = std::max(arcDist(s[ends[0]], s[cj]), arcDist(s[ends[1]], s[cj]));
        out.push_back(cr);
    }
    std::sort(out.begin(), out.end(), [](const Corner & a, const Corner & b) { return a.index < b.index; });
    return out;
}

Polyline trimmedPiece(const Polyline & piece, double trimStart, double trimEnd)
{
    const size_t n = piece.pts.size();
    std::vector<double> s(n, 0);
    for (size_t i = 1; i < n; ++i)
        s[i] = s[i - 1] + std::hypot(piece.pts[i][0] - piece.pts[i - 1][0], piece.pts[i][1] - piece.pts[i - 1][1]);
    size_t first = 1, last = n - 2; // first and last kept interior points
    while (first + 1 < n && s[first] <= trimStart) ++first;
    while (last > 0 && s[n - 1] - s[last] <= trimEnd) --last;
    if (n < 3 || first > last)
        return piece; // too short to trim
    // Trimmed points are replaced by points on the chord to the end point, same arc-length spacing.
    const auto onChord = [&](size_t end, size_t kept, size_t i) {
        const double t = s[kept] == s[end] ? 0 : (s[i] - s[end]) / (s[kept] - s[end]);
        return std::array<double, 2>{piece.pts[end][0] + t * (piece.pts[kept][0] - piece.pts[end][0]),
                      piece.pts[end][1] + t * (piece.pts[kept][1] - piece.pts[end][1])};
    };
    Polyline out;
    for (size_t i = 0; i < n; ++i)
        out.pts.push_back(i < first ? onChord(0, first, i) : i > last ? onChord(n - 1, last, i) : piece.pts[i]);
    return out;
}

std::vector<int> cornerIndices(const std::vector<Corner> & corners)
{
    std::vector<int> idx;
    for (const Corner & c : corners) idx.push_back(c.index);
    return idx;
}

int autoCornerWindow(const Polyline & loop)
{
    return std::max(8, static_cast<int>(std::lround(loop.pts.size() / 130.0)));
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
