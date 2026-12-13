#include "check.h"
#include "matching.h"

#include <algorithm>
#include <chrono>
#include <random>
#include <vector>

namespace
{

struct Score
{
    int       card = 0;
    long long weight = 0;
};

// Validates mate (symmetric, only graph edges) and returns cardinality and weight.
Score evaluate(int n, const std::vector<p2s::WeightedEdge> & edges, const std::vector<int> & mate)
{
    Score s;
    CHECK(static_cast<int>(mate.size()) == n);
    for (int v = 0; v < n; ++v)
    {
        if (mate[v] < 0)
            continue;
        CHECK(mate[mate[v]] == v);
        if (v > mate[v])
            continue;
        long long best = -1; // heaviest parallel edge between v and mate[v]
        for (const auto & e : edges)
            if ((e.u == v && e.v == mate[v]) || (e.v == v && e.u == mate[v])) best = std::max(best, e.w);
        CHECK(best >= 0);
        ++s.card;
        s.weight += best;
    }
    return s;
}

// Exhaustive search over edge subsets.
void bruteForce(int n, const std::vector<p2s::WeightedEdge> & edges, size_t k, std::vector<char> & used,
                Score cur, Score & bestW, Score & bestCW)
{
    if (k == edges.size())
    {
        if (cur.weight > bestW.weight) bestW = cur;
        if (cur.card > bestCW.card || (cur.card == bestCW.card && cur.weight > bestCW.weight)) bestCW = cur;
        return;
    }
    bruteForce(n, edges, k + 1, used, cur, bestW, bestCW);
    const auto & e = edges[k];
    if (!used[e.u] && !used[e.v])
    {
        used[e.u] = used[e.v] = 1;
        bruteForce(n, edges, k + 1, used, {cur.card + 1, cur.weight + e.w}, bestW, bestCW);
        used[e.u] = used[e.v] = 0;
    }
}

void compare(int n, const std::vector<p2s::WeightedEdge> & edges)
{
    std::vector<char> used(n, 0);
    Score bestW, bestCW;
    bruteForce(n, edges, 0, used, {}, bestW, bestCW);
    const Score w = evaluate(n, edges, p2s::maxWeightMatching(n, edges, false));
    const Score cw = evaluate(n, edges, p2s::maxWeightMatching(n, edges, true));
    CHECK(w.weight == bestW.weight);
    CHECK(cw.card == bestCW.card);
    CHECK(cw.weight == bestCW.weight);
}

} // namespace

int main()
{
    // Trivial cases.
    CHECK(p2s::maxWeightMatching(3, {}, true) == std::vector<int>(3, -1));
    CHECK((p2s::maxWeightMatching(2, {{0, 1, 1}}, false) == std::vector<int>{1, 0}));
    // Path 0-1-2-3: weight prefers the middle edge, cardinality the two outer ones.
    {
        const std::vector<p2s::WeightedEdge> e = {{0, 1, 5}, {1, 2, 11}, {2, 3, 5}};
        CHECK((p2s::maxWeightMatching(4, e, false) == std::vector<int>{-1, 2, 1, -1}));
        CHECK((p2s::maxWeightMatching(4, e, true) == std::vector<int>{1, 0, 3, 2}));
    }
    // Odd cycle with stems: needs a blossom (S-blossom, then augment through it).
    {
        const std::vector<p2s::WeightedEdge> e = {{0, 1, 8}, {0, 2, 9}, {1, 2, 10}, {2, 3, 7}, {0, 4, 6}, {3, 5, 6}};
        compare(6, e);
        CHECK(evaluate(6, e, p2s::maxWeightMatching(6, e, true)).card == 3);
    }
    // Nested blossoms that must be expanded (mwmatching test cases 23-26).
    compare(9, {{1, 2, 19}, {1, 3, 20}, {1, 8, 8}, {2, 3, 25}, {2, 4, 18}, {3, 5, 18}, {4, 5, 13}, {4, 7, 7},
                {5, 6, 7}} );
    compare(9, {{1, 2, 45}, {1, 5, 45}, {2, 3, 50}, {3, 4, 45}, {4, 5, 50}, {1, 6, 30}, {3, 8, 35}, {4, 7, 26},
                {5, 6, 40}, {7, 8, 50}, {2, 8, 40}, {6, 7, 26}} );
    compare(11, {{1, 2, 40}, {1, 3, 40}, {2, 3, 60}, {2, 4, 55}, {3, 5, 55}, {4, 5, 50}, {1, 8, 15}, {5, 7, 30},
                 {7, 6, 10}, {8, 10, 10}, {4, 9, 30}} );
    compare(11, {{1, 2, 40}, {1, 3, 40}, {2, 3, 60}, {2, 4, 55}, {3, 5, 55}, {4, 5, 50}, {1, 8, 15}, {5, 7, 30},
                 {7, 6, 10}, {8, 10, 10}, {4, 9, 30}, {9, 10, 30}} );

    // Random small graphs against brute force.
    std::mt19937 rng(42);
    for (int it = 0; it < 3000; ++it)
    {
        const int n = 2 + static_cast<int>(rng() % 9);
        std::vector<p2s::WeightedEdge> e;
        const double density = 0.2 + 0.6 * (rng() % 100) / 100.0;
        const int wmax = it % 3 == 0 ? 3 : 1000;
        for (int u = 0; u < n; ++u)
            for (int v = u + 1; v < n; ++v)
                if ((rng() % 1000) < density * 1000 && e.size() < 18)
                    e.push_back({u, v, 1 + static_cast<long long>(rng() % wmax)});
        std::shuffle(e.begin(), e.end(), rng);
        compare(n, e);
    }

    // Speed: planar-like grid dual (triangle strips), 4000 vertices.
    {
        const int w = 80, h = 50, n = w * h;
        std::vector<p2s::WeightedEdge> e;
        for (int y = 0; y < h; ++y)
            for (int x = 0; x < w; ++x)
            {
                const int v = y * w + x;
                if (x + 1 < w) e.push_back({v, v + 1, 1 + static_cast<long long>(rng() % 1000000)});
                if (y + 1 < h && x % 2 == 0) e.push_back({v, v + w, 1 + static_cast<long long>(rng() % 1000000)});
            }
        const auto t0 = std::chrono::steady_clock::now();
        const Score s = evaluate(n, e, p2s::maxWeightMatching(n, e, true));
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "grid " << n << " vertices: " << s.card << " pairs in " << sec << " s\n";
        CHECK(s.card == n / 2);
        CHECK(sec < 5);
    }
    return TEST_RESULT();
}
