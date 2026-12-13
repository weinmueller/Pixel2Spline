#include "matching.h"

#include <algorithm>
#include <functional>
#include <stdexcept>

namespace p2s
{

namespace
{

// Notation follows mwmatching.py: vertices 0..n-1, blossoms n..2n-1; endpoint p of edge k = p / 2 is
// edges[k].u for even p and edges[k].v for odd p; labels 1 = S, 2 = T. Weights are doubled internally
// so that all dual values and slacks stay even (delta3 = slack / 2 is exact).
class Matcher
{
public:
    Matcher(int n, const std::vector<WeightedEdge> & e) : nv(n), edges(e)
    {
        const int ne = static_cast<int>(edges.size());
        long long maxw = 0;
        for (WeightedEdge & ed : edges)
        {
            if (ed.u < 0 || ed.v < 0 || ed.u >= n || ed.v >= n || ed.u == ed.v)
                throw std::invalid_argument("maxWeightMatching: invalid edge");
            ed.w *= 2;
            maxw = std::max(maxw, ed.w);
        }
        endpoint.resize(2 * ne);
        for (int p = 0; p < 2 * ne; ++p) endpoint[p] = p % 2 ? edges[p / 2].v : edges[p / 2].u;
        neighbend.assign(nv, {});
        for (int k = 0; k < ne; ++k)
        {
            neighbend[edges[k].u].push_back(2 * k + 1);
            neighbend[edges[k].v].push_back(2 * k);
        }
        mate.assign(nv, -1);
        label.assign(2 * nv, 0);
        labelend.assign(2 * nv, -1);
        inblossom.resize(nv);
        for (int i = 0; i < nv; ++i) inblossom[i] = i;
        blossomparent.assign(2 * nv, -1);
        blossomchilds.assign(2 * nv, {});
        blossombase.assign(2 * nv, -1);
        for (int i = 0; i < nv; ++i) blossombase[i] = i;
        blossomendps.assign(2 * nv, {});
        bestedge.assign(2 * nv, -1);
        blossombestedges.assign(2 * nv, {});
        hasBestEdges.assign(2 * nv, 0);
        for (int b = 2 * nv - 1; b >= nv; --b) unusedblossoms.push_back(b);
        dualvar.assign(2 * nv, 0);
        for (int i = 0; i < nv; ++i) dualvar[i] = maxw;
        allowedge.assign(ne, 0);
    }

    std::vector<int> run(bool maxCardinality);

private:
    int                            nv;
    std::vector<WeightedEdge>      edges;
    std::vector<int>               endpoint;
    std::vector<std::vector<int>>  neighbend;
    std::vector<int>               mate; // remote endpoint of the matched edge, -1 if single
    std::vector<int>               label, labelend, inblossom, blossomparent, blossombase, bestedge;
    std::vector<std::vector<int>>  blossomchilds, blossomendps, blossombestedges;
    std::vector<char>              hasBestEdges; // blossombestedges[b] is set (Python: not None)
    std::vector<int>               unusedblossoms;
    std::vector<long long>         dualvar;
    std::vector<char>              allowedge;
    std::vector<int>               queue;

    long long slack(int k) const { return dualvar[edges[k].u] + dualvar[edges[k].v] - 2 * edges[k].w; }

    void leaves(int b, std::vector<int> & out) const
    {
        if (b < nv)
            out.push_back(b);
        else
            for (int t : blossomchilds[b]) leaves(t, out);
    }
    std::vector<int> leaves(int b) const
    {
        std::vector<int> out;
        leaves(b, out);
        return out;
    }

    void assignLabel(int w, int t, int p)
    {
        const int b = inblossom[w];
        label[w] = label[b] = t;
        labelend[w] = labelend[b] = p;
        bestedge[w] = bestedge[b] = -1;
        if (t == 1)
            leaves(b, queue);
        else if (t == 2)
        {
            const int base = blossombase[b];
            assignLabel(endpoint[mate[base]], 1, mate[base] ^ 1);
        }
    }

    // Trace back from v and w to find a new blossom (returns its base) or an augmenting path (-1).
    int scanBlossom(int v, int w)
    {
        std::vector<int> path;
        int base = -1;
        while (v != -1 || w != -1)
        {
            int b = inblossom[v];
            if (label[b] & 4)
            {
                base = blossombase[b];
                break;
            }
            path.push_back(b);
            label[b] = 5;
            if (labelend[b] == -1)
                v = -1;
            else
            {
                v = endpoint[labelend[b]];
                b = inblossom[v];
                v = endpoint[labelend[b]];
            }
            if (w != -1) std::swap(v, w);
        }
        for (int b : path) label[b] = 1;
        return base;
    }

    void addBlossom(int base, int k)
    {
        int v = edges[k].u, w = edges[k].v;
        const int bb = inblossom[base];
        int bv = inblossom[v], bw = inblossom[w];
        const int b = unusedblossoms.back();
        unusedblossoms.pop_back();
        blossombase[b] = base;
        blossomparent[b] = -1;
        blossomparent[bb] = b;
        std::vector<int> path, endps;
        while (bv != bb)
        {
            blossomparent[bv] = b;
            path.push_back(bv);
            endps.push_back(labelend[bv]);
            v = endpoint[labelend[bv]];
            bv = inblossom[v];
        }
        path.push_back(bb);
        std::reverse(path.begin(), path.end());
        std::reverse(endps.begin(), endps.end());
        endps.push_back(2 * k);
        while (bw != bb)
        {
            blossomparent[bw] = b;
            path.push_back(bw);
            endps.push_back(labelend[bw] ^ 1);
            w = endpoint[labelend[bw]];
            bw = inblossom[w];
        }
        blossomchilds[b] = path;
        blossomendps[b] = endps;
        label[b] = 1;
        labelend[b] = labelend[bb];
        dualvar[b] = 0;
        for (int x : leaves(b))
        {
            if (label[inblossom[x]] == 2) queue.push_back(x);
            inblossom[x] = b;
        }
        std::vector<int> bestedgeto(2 * nv, -1);
        for (int s : path)
        {
            std::vector<int> nblist;
            if (!hasBestEdges[s])
            {
                for (int x : leaves(s))
                    for (int p : neighbend[x]) nblist.push_back(p / 2);
            }
            else
                nblist = blossombestedges[s];
            for (int kk : nblist)
            {
                int i = edges[kk].u, j = edges[kk].v;
                if (inblossom[j] == b) std::swap(i, j);
                const int bj = inblossom[j];
                if (bj != b && label[bj] == 1 && (bestedgeto[bj] == -1 || slack(kk) < slack(bestedgeto[bj])))
                    bestedgeto[bj] = kk;
            }
            blossombestedges[s].clear();
            hasBestEdges[s] = 0;
            bestedge[s] = -1;
        }
        blossombestedges[b].clear();
        for (int kk : bestedgeto)
            if (kk != -1) blossombestedges[b].push_back(kk);
        hasBestEdges[b] = 1;
        bestedge[b] = -1;
        for (int kk : blossombestedges[b])
            if (bestedge[b] == -1 || slack(kk) < slack(bestedge[b])) bestedge[b] = kk;
    }

    void expandBlossom(int b, bool endstage)
    {
        for (int s : blossomchilds[b])
        {
            blossomparent[s] = -1;
            if (s < nv)
                inblossom[s] = s;
            else if (endstage && dualvar[s] == 0)
                expandBlossom(s, endstage);
            else
                for (int x : leaves(s)) inblossom[x] = s;
        }
        if (!endstage && label[b] == 2)
        {
            // Relabel the T-sub-blossoms on the even path from the entry child to the base.
            const std::vector<int> & ch = blossomchilds[b];
            const std::vector<int> & ep = blossomendps[b];
            const int len = static_cast<int>(ch.size());
            const auto at = [len](const std::vector<int> & a, int j) { return a[((j % len) + len) % len]; };
            const int entrychild = inblossom[endpoint[labelend[b] ^ 1]];
            int j = static_cast<int>(std::find(ch.begin(), ch.end(), entrychild) - ch.begin());
            int jstep, endptrick;
            if (j & 1)
            {
                j -= len;
                jstep = 1;
                endptrick = 0;
            }
            else
            {
                jstep = -1;
                endptrick = 1;
            }
            int p = labelend[b];
            while (j != 0)
            {
                label[endpoint[p ^ 1]] = 0;
                label[endpoint[at(ep, j - endptrick) ^ endptrick ^ 1]] = 0;
                assignLabel(endpoint[p ^ 1], 2, p);
                allowedge[at(ep, j - endptrick) / 2] = 1;
                j += jstep;
                p = at(ep, j - endptrick) ^ endptrick;
                allowedge[p / 2] = 1;
                j += jstep;
            }
            int bv = at(ch, j);
            label[endpoint[p ^ 1]] = label[bv] = 2;
            labelend[endpoint[p ^ 1]] = labelend[bv] = p;
            bestedge[bv] = -1;
            j += jstep;
            while (at(ch, j) != entrychild)
            {
                bv = at(ch, j);
                if (label[bv] == 1)
                {
                    j += jstep;
                    continue;
                }
                int v = -1;
                for (int x : leaves(bv))
                    if (label[x] != 0)
                    {
                        v = x;
                        break;
                    }
                if (v >= 0)
                {
                    label[v] = 0;
                    label[endpoint[mate[blossombase[bv]]]] = 0;
                    assignLabel(v, 2, labelend[v]);
                }
                j += jstep;
            }
        }
        label[b] = labelend[b] = -1;
        blossomchilds[b].clear();
        blossomendps[b].clear();
        blossombase[b] = -1;
        blossombestedges[b].clear();
        hasBestEdges[b] = 0;
        bestedge[b] = -1;
        unusedblossoms.push_back(b);
    }

    // Swap matched and unmatched edges along the even path from vertex v to the base of blossom b.
    void augmentBlossom(int b, int v)
    {
        int t = v;
        while (blossomparent[t] != b) t = blossomparent[t];
        if (t >= nv) augmentBlossom(t, v);
        std::vector<int> & ch = blossomchilds[b];
        std::vector<int> & ep = blossomendps[b];
        const int len = static_cast<int>(ch.size());
        const auto at = [len](const std::vector<int> & a, int j) { return a[((j % len) + len) % len]; };
        const int i = static_cast<int>(std::find(ch.begin(), ch.end(), t) - ch.begin());
        int j = i, jstep, endptrick;
        if (i & 1)
        {
            j -= len;
            jstep = 1;
            endptrick = 0;
        }
        else
        {
            jstep = -1;
            endptrick = 1;
        }
        while (j != 0)
        {
            j += jstep;
            t = at(ch, j);
            const int p = at(ep, j - endptrick) ^ endptrick;
            if (t >= nv) augmentBlossom(t, endpoint[p]);
            j += jstep;
            t = at(ch, j);
            if (t >= nv) augmentBlossom(t, endpoint[p ^ 1]);
            mate[endpoint[p]] = p ^ 1;
            mate[endpoint[p ^ 1]] = p;
        }
        std::rotate(ch.begin(), ch.begin() + i, ch.end());
        std::rotate(ep.begin(), ep.begin() + i, ep.end());
        blossombase[b] = blossombase[ch[0]];
    }

    void augmentMatching(int k)
    {
        const int v = edges[k].u, w = edges[k].v;
        const int starts[2][2] = {{v, 2 * k + 1}, {w, 2 * k}};
        for (const auto & sp : starts)
        {
            int s = sp[0], p = sp[1];
            for (;;)
            {
                const int bs = inblossom[s];
                if (bs >= nv) augmentBlossom(bs, s);
                mate[s] = p;
                if (labelend[bs] == -1)
                    break;
                const int t = endpoint[labelend[bs]];
                const int bt = inblossom[t];
                s = endpoint[labelend[bt]];
                const int j = endpoint[labelend[bt] ^ 1];
                if (bt >= nv) augmentBlossom(bt, j);
                mate[j] = labelend[bt];
                p = labelend[bt] ^ 1;
            }
        }
    }
};

std::vector<int> Matcher::run(bool maxCardinality)
{
    for (int stage = 0; stage < nv; ++stage)
    {
        std::fill(label.begin(), label.end(), 0);
        std::fill(bestedge.begin(), bestedge.end(), -1);
        for (int b = nv; b < 2 * nv; ++b)
        {
            blossombestedges[b].clear();
            hasBestEdges[b] = 0;
        }
        std::fill(allowedge.begin(), allowedge.end(), 0);
        queue.clear();
        for (int v = 0; v < nv; ++v)
            if (mate[v] == -1 && label[inblossom[v]] == 0) assignLabel(v, 1, -1);

        bool augmented = false;
        for (;;)
        {
            while (!queue.empty() && !augmented)
            {
                const int v = queue.back();
                queue.pop_back();
                for (int p : neighbend[v])
                {
                    const int k = p / 2, w = endpoint[p];
                    if (inblossom[v] == inblossom[w])
                        continue;
                    long long kslack = 0;
                    if (!allowedge[k])
                    {
                        kslack = slack(k);
                        if (kslack <= 0) allowedge[k] = 1;
                    }
                    if (allowedge[k])
                    {
                        if (label[inblossom[w]] == 0)
                            assignLabel(w, 2, p ^ 1);
                        else if (label[inblossom[w]] == 1)
                        {
                            const int base = scanBlossom(v, w);
                            if (base >= 0)
                                addBlossom(base, k);
                            else
                            {
                                augmentMatching(k);
                                augmented = true;
                                break;
                            }
                        }
                        else if (label[w] == 0)
                        {
                            label[w] = 2;
                            labelend[w] = p ^ 1;
                        }
                    }
                    else if (label[inblossom[w]] == 1)
                    {
                        const int b = inblossom[v];
                        if (bestedge[b] == -1 || kslack < slack(bestedge[b])) bestedge[b] = k;
                    }
                    else if (label[w] == 0)
                    {
                        if (bestedge[w] == -1 || kslack < slack(bestedge[w])) bestedge[w] = k;
                    }
                }
            }
            if (augmented)
                break;

            // No augmenting path with tight edges: compute the dual update delta.
            int deltatype = -1, deltaedge = -1, deltablossom = -1;
            long long delta = 0;
            if (!maxCardinality)
            {
                deltatype = 1;
                delta = *std::min_element(dualvar.begin(), dualvar.begin() + nv);
            }
            for (int v = 0; v < nv; ++v)
                if (label[inblossom[v]] == 0 && bestedge[v] != -1)
                {
                    const long long d = slack(bestedge[v]);
                    if (deltatype == -1 || d < delta)
                    {
                        delta = d;
                        deltatype = 2;
                        deltaedge = bestedge[v];
                    }
                }
            for (int b = 0; b < 2 * nv; ++b)
                if (blossomparent[b] == -1 && label[b] == 1 && bestedge[b] != -1)
                {
                    const long long d = slack(bestedge[b]) / 2;
                    if (deltatype == -1 || d < delta)
                    {
                        delta = d;
                        deltatype = 3;
                        deltaedge = bestedge[b];
                    }
                }
            for (int b = nv; b < 2 * nv; ++b)
                if (blossombase[b] >= 0 && blossomparent[b] == -1 && label[b] == 2 &&
                    (deltatype == -1 || dualvar[b] < delta))
                {
                    delta = dualvar[b];
                    deltatype = 4;
                    deltablossom = b;
                }
            if (deltatype == -1)
            {
                // Max cardinality reached: final update to make the duals optimal.
                deltatype = 1;
                delta = std::max(0LL, *std::min_element(dualvar.begin(), dualvar.begin() + nv));
            }

            for (int v = 0; v < nv; ++v)
            {
                if (label[inblossom[v]] == 1)
                    dualvar[v] -= delta;
                else if (label[inblossom[v]] == 2)
                    dualvar[v] += delta;
            }
            for (int b = nv; b < 2 * nv; ++b)
                if (blossombase[b] >= 0 && blossomparent[b] == -1)
                {
                    if (label[b] == 1)
                        dualvar[b] += delta;
                    else if (label[b] == 2)
                        dualvar[b] -= delta;
                }

            if (deltatype == 1)
                break;
            if (deltatype == 2)
            {
                allowedge[deltaedge] = 1;
                int i = edges[deltaedge].u, j = edges[deltaedge].v;
                if (label[inblossom[i]] == 0) std::swap(i, j);
                queue.push_back(i);
            }
            else if (deltatype == 3)
            {
                allowedge[deltaedge] = 1;
                queue.push_back(edges[deltaedge].u);
            }
            else
                expandBlossom(deltablossom, false);
        }
        if (!augmented)
            break;
        for (int b = nv; b < 2 * nv; ++b)
            if (blossomparent[b] == -1 && blossombase[b] >= 0 && label[b] == 1 && dualvar[b] == 0)
                expandBlossom(b, true);
    }
    std::vector<int> out(nv, -1);
    for (int v = 0; v < nv; ++v)
        if (mate[v] >= 0) out[v] = endpoint[mate[v]];
    return out;
}

} // namespace

std::vector<int> maxWeightMatching(int n, const std::vector<WeightedEdge> & edges, bool maxCardinality)
{
    if (edges.empty() || n <= 0)
        return std::vector<int>(std::max(n, 0), -1);
    return Matcher(n, edges).run(maxCardinality);
}

} // namespace p2s
