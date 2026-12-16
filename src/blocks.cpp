#include "blocks.h"

#include <algorithm>
#include <array>
#include <functional>
#include <map>
#include <queue>
#include <set>

namespace p2s
{

namespace
{

using EdgeKey = std::pair<int, int>;

EdgeKey key(int a, int b) { return {std::min(a, b), std::max(a, b)}; }

struct Topology
{
    std::vector<std::set<int>>           nb;        ///< vertex neighbours
    std::map<EdgeKey, std::vector<int>>  edgeQuads;
    std::set<EdgeKey>                    boundary;  ///< boundary edges
    std::vector<char>                    singular;

    Topology(const QuadLayout & L, const std::vector<std::vector<int>> & corners) : nb(L.verts.size())
    {
        for (size_t k = 0; k < L.quads.size(); ++k)
            for (int i = 0; i < 4; ++i)
            {
                const int a = L.quads[k][i], b = L.quads[k][(i + 1) % 4];
                nb[a].insert(b);
                nb[b].insert(a);
                edgeQuads[key(a, b)].push_back(static_cast<int>(k));
            }
        for (const std::vector<int> & bl : L.boundary)
            for (size_t k = 0; k < bl.size(); ++k) boundary.insert(key(bl[k], bl[(k + 1) % bl.size()]));
        singular.assign(L.verts.size(), 0);
        for (size_t v = 0; v < L.verts.size(); ++v)
        {
            const LayoutVertex & lv = L.verts[v];
            const bool corner = lv.loop >= 0 && lv.loop < static_cast<int>(corners.size()) &&
                                std::binary_search(corners[lv.loop].begin(), corners[lv.loop].end(), lv.loopIndex);
            singular[v] = lv.loop < 0 ? nb[v].size() != 4 : nb[v].size() != 3 || corner;
        }
    }

    // Neighbour of the regular interior vertex v straight on from u: the one sharing no quad with u-v.
    int straightOn(const QuadLayout & L, int u, int v) const
    {
        std::set<int> side = {u};
        for (int q : edgeQuads.at(key(u, v)))
            for (int i = 0; i < 4; ++i)
                if (L.quads[q][i] == v)
                {
                    side.insert(L.quads[q][(i + 1) % 4]);
                    side.insert(L.quads[q][(i + 3) % 4]);
                }
        for (int w : nb[v])
            if (!side.count(w)) return w;
        return -1;
    }
};

std::set<EdgeKey> separatrices(const QuadLayout & L, const Topology & T, const std::vector<EdgeKey> & seeds)
{
    std::set<EdgeKey> cut;
    std::set<std::pair<int, int>> done; // directed edges already traced
    const auto trace = [&](int u, int v) {
        while (done.insert({u, v}).second)
        {
            cut.insert(key(u, v));
            if (L.verts[v].loop >= 0 || T.singular[v])
                return;
            const int w = T.straightOn(L, u, v);
            if (w < 0)
                return;
            u = v;
            v = w;
        }
    };
    for (size_t v = 0; v < L.verts.size(); ++v)
        if (T.singular[v])
            for (int w : T.nb[v])
                if (!T.boundary.count(key(static_cast<int>(v), w))) trace(static_cast<int>(v), w);
    for (const auto & [a, b] : seeds)
    {
        trace(a, b);
        trace(b, a);
    }
    return cut;
}

// Grid of the quads (a component between cut edges). False if they form no simple k x l grid with
// pure sides; then seed is an edge whose cut helps (-1, -1 if none is known).
bool extractGrid(const QuadLayout & L, const Topology & T, const std::set<EdgeKey> & cut,
                 const std::vector<int> & quads, Block & b, EdgeKey & seed)
{
    static const int di[4] = {0, 1, 0, -1}, dj[4] = {-1, 0, 1, 0}; // neighbour across side k
    static const int oi[4] = {0, 1, 1, 0}, oj[4] = {0, 0, 1, 1};   // offset of corner k
    struct Place { int i, j, r; };
    std::map<int, Place> place;
    std::map<std::pair<int, int>, int> quadAt, vertAt;
    std::map<int, std::pair<int, int>> posOf;
    const auto corner = [&](int q, int r, int k) { return L.quads[q][(r + k) % 4]; };
    const auto put = [&](int q, int i, int j, int r) {
        if (quadAt.count({i, j}))
            return false;
        for (int k = 0; k < 4; ++k)
        {
            const int v = corner(q, r, k);
            const std::pair<int, int> P = {i + oi[k], j + oj[k]};
            const auto a = vertAt.find(P);
            const auto c = posOf.find(v);
            if ((a != vertAt.end() && a->second != v) || (c != posOf.end() && c->second != P))
                return false; // overlap or seam
        }
        quadAt[{i, j}] = q;
        place[q] = {i, j, r};
        for (int k = 0; k < 4; ++k)
        {
            vertAt[{i + oi[k], j + oj[k]}] = corner(q, r, k);
            posOf[corner(q, r, k)] = {i + oi[k], j + oj[k]};
        }
        return true;
    };
    // Edge on the middle grid line of the placed quads, else the given edge.
    const auto middleOf = [&](EdgeKey fallback) {
        int i0 = 1 << 30, i1 = -(1 << 30), j0 = i0, j1 = i1;
        for (const auto & [q, p] : place)
        {
            i0 = std::min(i0, p.i); i1 = std::max(i1, p.i);
            j0 = std::min(j0, p.j); j1 = std::max(j1, p.j);
        }
        const int K = i1 - i0 + 1, M = j1 - j0 + 1;
        for (const auto & [q, p] : place)
        {
            if (K >= M && K >= 2 && p.i == i0 + K / 2)
                return key(corner(q, p.r, 3), corner(q, p.r, 0)); // west edge
            if (K < M && M >= 2 && p.j == j0 + M / 2)
                return key(corner(q, p.r, 0), corner(q, p.r, 1)); // south edge
        }
        return fallback;
    };

    seed = {-1, -1};
    put(quads.front(), 0, 0, 0);
    std::queue<int> todo;
    todo.push(quads.front());
    while (!todo.empty())
    {
        const int q = todo.front();
        todo.pop();
        const Place p = place.at(q);
        for (int k = 0; k < 4; ++k)
        {
            const int a = corner(q, p.r, k), c = corner(q, p.r, k + 1);
            const EdgeKey e = key(a, c);
            const std::vector<int> & eq = T.edgeQuads.at(e);
            if (cut.count(e) || eq.size() < 2)
                continue;
            const int n = eq[0] == q ? eq[1] : eq[0];
            const int s = static_cast<int>(std::find(L.quads[n].begin(), L.quads[n].end(), c) - L.quads[n].begin());
            const int r = ((s - k - 2) % 4 + 4) % 4;
            const auto it = place.find(n);
            if (it != place.end())
            {
                if (it->second.i == p.i + di[k] && it->second.j == p.j + dj[k] && it->second.r == r)
                    continue;
            }
            else if (put(n, p.i + di[k], p.j + dj[k], r))
            {
                todo.push(n);
                continue;
            }
            seed = middleOf(e);
            return false;
        }
    }

    int i0 = 1 << 30, i1 = -(1 << 30), j0 = i0, j1 = i1;
    for (const auto & [P, v] : vertAt)
    {
        i0 = std::min(i0, P.first); i1 = std::max(i1, P.first);
        j0 = std::min(j0, P.second); j1 = std::max(j1, P.second);
    }
    if (static_cast<size_t>((i1 - i0) * (j1 - j0)) != quads.size())
    {
        seed = middleOf(seed); // a hole inside
        return false;
    }
    b.quads = quads;
    b.grid.assign(i1 - i0 + 1, std::vector<int>(j1 - j0 + 1, -1));
    for (const auto & [P, v] : vertAt) b.grid[P.first - i0][P.second - j0] = v;

    // Pure sides: all edges on the boundary or none; else cut inwards at the change.
    const int K = b.k(), M = b.l();
    for (int s = 0; s < 4; ++s)
    {
        const std::vector<int> c = b.side(s);
        for (size_t t = 1; t + 1 < c.size(); ++t)
            if (T.boundary.count(key(c[t - 1], c[t])) != T.boundary.count(key(c[t], c[t + 1])))
            {
                const int i = s == 0 || s == 2 ? static_cast<int>(t) : s == 1 ? K : 0;
                const int j = s == 1 || s == 3 ? static_cast<int>(t) : s == 2 ? M : 0;
                const int ii = s == 1 ? K - 1 : s == 3 ? 1 : i, jj = s == 0 ? 1 : s == 2 ? M - 1 : j;
                seed = key(b.grid[i][j], b.grid[ii][jj]);
                return false;
            }
    }
    return true;
}

} // namespace

std::vector<int> Block::side(int s) const
{
    std::vector<int> c;
    const int K = k(), M = l();
    if (s == 0 || s == 2)
        for (int i = 0; i <= K; ++i) c.push_back(grid[i][s == 0 ? 0 : M]);
    else
        for (int j = 0; j <= M; ++j) c.push_back(grid[s == 1 ? K : 0][j]);
    return c;
}

std::vector<Block> buildBlocks(const QuadLayout & L, const std::vector<std::vector<int>> & corners,
                               const std::vector<std::pair<int, int>> & seeds)
{
    std::vector<std::vector<int>> sorted = corners;
    for (std::vector<int> & c : sorted) std::sort(c.begin(), c.end());
    const Topology T(L, sorted);
    std::vector<EdgeKey> extra;
    for (const auto & [a, b] : seeds) extra.push_back(key(a, b));
    std::set<int> single; // quads that are blocks of their own
    const int nq = static_cast<int>(L.quads.size());
    for (;;)
    {
        std::set<EdgeKey> cut = separatrices(L, T, extra);
        for (int q : single)
            for (int i = 0; i < 4; ++i) cut.insert(key(L.quads[q][i], L.quads[q][(i + 1) % 4]));

        std::vector<int> parent(nq);
        for (int q = 0; q < nq; ++q) parent[q] = q;
        std::function<int(int)> find = [&](int q) { return parent[q] == q ? q : parent[q] = find(parent[q]); };
        for (const auto & [e, qs] : T.edgeQuads)
            if (qs.size() == 2 && !cut.count(e)) parent[find(qs[0])] = find(qs[1]);
        std::map<int, std::vector<int>> comps;
        for (int q = 0; q < nq; ++q) comps[find(q)].push_back(q);

        std::vector<Block> blocks;
        bool redo = false;
        for (const auto & [root, qs] : comps)
        {
            Block b;
            EdgeKey seed;
            if (extractGrid(L, T, cut, qs, b, seed))
            {
                blocks.push_back(std::move(b));
                continue;
            }
            redo = true;
            if (seed.first >= 0 && !cut.count(seed))
                extra.push_back(seed);
            else
                single.insert(qs.begin(), qs.end());
        }
        if (!redo)
            return blocks;
    }
}

bool middleChord(const Block & b, std::pair<int, int> & edge)
{
    const int K = b.k(), M = b.l();
    if (K >= M && K >= 2)
        edge = {b.grid[K / 2][0], b.grid[K / 2][1]};
    else if (M >= 2)
        edge = {b.grid[0][M / 2], b.grid[1][M / 2]};
    else
        return false;
    return true;
}

} // namespace p2s
