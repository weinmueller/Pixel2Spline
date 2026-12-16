#include "blocks.h"
#include "check.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace
{

// Layout from counter-clockwise quads: boundary loops from the unpaired directed edges (the loop with
// the largest area is loop 0); corners: boundary vertices where the boundary turns.
p2s::QuadLayout makeLayout(const std::vector<std::array<double, 2>> & pts, const std::vector<std::array<int, 4>> & quads,
                           std::vector<std::vector<int>> & corners)
{
    p2s::QuadLayout L;
    for (const auto & p : pts) L.verts.push_back({p, -1, -1});
    L.quads = quads;
    std::set<std::pair<int, int>> directed;
    for (const auto & q : quads)
        for (int i = 0; i < 4; ++i) directed.insert({q[i], q[(i + 1) % 4]});
    std::map<int, int> next;
    for (const auto & [a, b] : directed)
        if (!directed.count({b, a})) next[a] = b;
    std::vector<std::vector<int>> loops;
    std::set<int> seen;
    for (const auto & [a, b] : next)
    {
        if (seen.count(a)) continue;
        std::vector<int> loop;
        for (int v = a; !seen.count(v); v = next.at(v)) { seen.insert(v); loop.push_back(v); }
        loops.push_back(loop);
    }
    const auto area = [&](const std::vector<int> & l) {
        double s = 0;
        for (size_t k = 0; k < l.size(); ++k)
        {
            const auto & p = pts[l[k]], & q = pts[l[(k + 1) % l.size()]];
            s += p[0] * q[1] - q[0] * p[1];
        }
        return s;
    };
    std::sort(loops.begin(), loops.end(), [&](const auto & x, const auto & y) { return area(x) > area(y); });
    corners.assign(loops.size(), {});
    for (size_t l = 0; l < loops.size(); ++l)
        for (size_t k = 0; k < loops[l].size(); ++k)
        {
            const int v = loops[l][k];
            L.verts[v].loop = static_cast<int>(l);
            L.verts[v].loopIndex = static_cast<int>(k);
            const auto & a = pts[loops[l][(k + loops[l].size() - 1) % loops[l].size()]], & p = pts[v],
                       & c = pts[loops[l][(k + 1) % loops[l].size()]];
            if (std::abs((p[0] - a[0]) * (c[1] - p[1]) - (p[1] - a[1]) * (c[0] - p[0])) > 1e-9)
                corners[l].push_back(static_cast<int>(k));
        }
    L.boundary = loops;
    return L;
}

// Grid layout over the unit cells (i, j), 0 <= i < nx, 0 <= j < ny, with in(i, j).
p2s::QuadLayout gridLayout(int nx, int ny, const std::function<bool(int, int)> & in, std::vector<std::vector<int>> & corners)
{
    std::vector<std::array<double, 2>> pts;
    for (int i = 0; i <= nx; ++i)
        for (int j = 0; j <= ny; ++j) pts.push_back({double(i), double(j)});
    const auto v = [&](int i, int j) { return i * (ny + 1) + j; };
    std::vector<std::array<int, 4>> quads;
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            if (in(i, j)) quads.push_back({v(i, j), v(i + 1, j), v(i + 1, j + 1), v(i, j + 1)});
    // Drop unused vertices.
    std::vector<int> used(pts.size(), -1);
    std::vector<std::array<double, 2>> upts;
    for (auto & q : quads)
        for (int & x : q)
        {
            if (used[x] < 0) { used[x] = static_cast<int>(upts.size()); upts.push_back(pts[x]); }
            x = used[x];
        }
    return makeLayout(upts, quads, corners);
}

// Every block side is a boundary chain (once) or shared with exactly one other block side; blocks cover
// every quad once and are grids of their quads.
void checkComplex(const p2s::QuadLayout & L, const std::vector<p2s::Block> & blocks)
{
    std::map<std::vector<int>, int> count;
    std::vector<int> covered(L.quads.size(), 0);
    for (const p2s::Block & b : blocks)
    {
        CHECK(static_cast<size_t>(b.k() * b.l()) == b.quads.size());
        for (int q : b.quads) ++covered[q];
        for (int s = 0; s < 4; ++s)
        {
            std::vector<int> c = b.side(s);
            if (c.front() > c.back()) std::reverse(c.begin(), c.end());
            ++count[c];
        }
    }
    for (int c : covered) CHECK(c == 1);
    for (const auto & [c, n] : count)
    {
        const bool bnd = L.isBoundaryEdge(c[0], c[1]);
        CHECK(n == (bnd ? 1 : 2));
        for (size_t t = 1; t < c.size(); ++t) CHECK(L.isBoundaryEdge(c[t - 1], c[t]) == bnd);
    }
}

} // namespace

int main()
{
    // Structured 3 x 2 grid: one block.
    {
        std::vector<std::vector<int>> corners;
        const p2s::QuadLayout L = gridLayout(3, 2, [](int, int) { return true; }, corners);
        CHECK(corners[0].size() == 4);
        const std::vector<p2s::Block> B = p2s::buildBlocks(L, corners);
        CHECK(B.size() == 1);
        CHECK(B[0].k() * B[0].l() == 6);
        CHECK((B[0].k() == 3 && B[0].l() == 2) || (B[0].k() == 2 && B[0].l() == 3));
        checkComplex(L, B);

        // A seed cuts the grid along its chord; middleChord splits the longer direction.
        std::pair<int, int> e;
        CHECK(p2s::middleChord(B[0], e));
        const std::vector<p2s::Block> S = p2s::buildBlocks(L, corners, {e});
        CHECK(S.size() == 2);
        checkComplex(L, S);
    }

    // L-shape 4 x 4 without the upper right 2 x 2: the concave corner gives 3 blocks of 2 x 2.
    {
        std::vector<std::vector<int>> corners;
        const p2s::QuadLayout L = gridLayout(4, 4, [](int i, int j) { return i < 2 || j < 2; }, corners);
        CHECK(corners[0].size() == 6);
        const std::vector<p2s::Block> B = p2s::buildBlocks(L, corners);
        CHECK(B.size() == 3);
        for (const p2s::Block & b : B) CHECK(b.k() == 2 && b.l() == 2);
        checkComplex(L, B);
    }

    // Interior singular vertex: 3 quads around a valence-3 vertex (triangle split into quads) -> 3 blocks.
    {
        const std::vector<std::array<double, 2>> pts = {{0, 0}, {2, 0}, {1, 1.7}, {1, 0}, {1.5, 0.85}, {0.5, 0.85}, {1, 0.57}};
        std::vector<std::vector<int>> corners;
        const p2s::QuadLayout L = makeLayout(pts, {{0, 3, 6, 5}, {3, 1, 4, 6}, {6, 4, 2, 5}}, corners);
        const std::vector<p2s::Block> B = p2s::buildBlocks(L, corners);
        CHECK(B.size() == 3);
        checkComplex(L, B);
    }

    // Ring without singular vertices or corners: a closed strip, cut into >= 2 blocks without seams.
    {
        const int n = 8;
        std::vector<std::array<double, 2>> pts;
        for (int k = 0; k < n; ++k)
        {
            const double t = 2 * M_PI * k / n;
            pts.push_back({2 * std::cos(t), 2 * std::sin(t)});
            pts.push_back({std::cos(t), std::sin(t)});
        }
        std::vector<std::array<int, 4>> quads;
        for (int k = 0; k < n; ++k)
            quads.push_back({2 * k, 2 * ((k + 1) % n), 2 * ((k + 1) % n) + 1, 2 * k + 1});
        std::vector<std::vector<int>> corners;
        const p2s::QuadLayout L = makeLayout(pts, quads, corners);
        CHECK(L.boundary.size() == 2);
        corners.assign(2, {}); // a smooth ring: the octagon's vertices are no corners
        const std::vector<p2s::Block> B = p2s::buildBlocks(L, corners);
        CHECK(B.size() >= 2);
        checkComplex(L, B);
        for (const p2s::Block & b : B)
        {
            std::set<int> vs;
            for (const auto & col : b.grid) vs.insert(col.begin(), col.end());
            CHECK(vs.size() == static_cast<size_t>((b.k() + 1) * (b.l() + 1)));
        }
    }

    return TEST_RESULT();
}
