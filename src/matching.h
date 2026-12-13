#pragma once

#include <vector>

namespace p2s
{

struct WeightedEdge
{
    int       u, v;
    long long w; ///< integer weight (exact dual arithmetic)
};

/// Maximum-weight matching on a general graph (Edmonds' blossom algorithm, O(n³)).
/// With maxCardinality, a maximum-cardinality matching of maximum weight among those.
/// Returns mate[v] (partner vertex or -1) for v < n.
/// Port of mwmatching.py by Joris van Rantwijk (public domain),
/// http://jorisvr.nl/article/maximum-matching
std::vector<int> maxWeightMatching(int n, const std::vector<WeightedEdge> & edges, bool maxCardinality);

} // namespace p2s
