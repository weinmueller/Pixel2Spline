#include "skeleton.h"

#include <array>
#include <cstdlib>
#include <utility>
#include <vector>

namespace p2s
{

namespace
{

// Ring order: N, NE, E, SE, S, SW, W, NW (y grows downwards).
constexpr std::array<int, 8> DX = {0, 1, 1, 1, 0, -1, -1, -1};
constexpr std::array<int, 8> DY = {-1, -1, 0, 1, 1, 1, 0, -1};

std::array<bool, 8> ring(const BinaryImage & img, int x, int y)
{
    std::array<bool, 8> r;
    for (int k = 0; k < 8; ++k)
        r[k] = img.at(x + DX[k], y + DY[k]);
    return r;
}

void keepLargestComponent(BinaryImage & img)
{
    std::vector<int> label(img.data.size(), -1);
    std::vector<int> sizes;
    std::vector<std::pair<int, int>> stack;

    for (int y = 0; y < img.height; ++y)
        for (int x = 0; x < img.width; ++x)
        {
            if (!img.at(x, y) || label[y * img.width + x] >= 0)
                continue;
            const int id = static_cast<int>(sizes.size());
            sizes.push_back(0);
            stack.emplace_back(x, y);
            label[y * img.width + x] = id;
            while (!stack.empty())
            {
                auto [cx, cy] = stack.back();
                stack.pop_back();
                ++sizes[id];
                for (int k = 0; k < 8; ++k)
                {
                    const int nx = cx + DX[k], ny = cy + DY[k];
                    if (img.at(nx, ny) && label[ny * img.width + nx] < 0)
                    {
                        label[ny * img.width + nx] = id;
                        stack.emplace_back(nx, ny);
                    }
                }
            }
        }

    if (sizes.empty())
        return;
    int best = 0;
    for (int i = 1; i < static_cast<int>(sizes.size()); ++i)
        if (sizes[i] > sizes[best])
            best = i;
    for (size_t i = 0; i < img.data.size(); ++i)
        img.data[i] = label[i] == best;
}

// Fills enclosed background regions (4-connected) smaller than maxArea: holes in the stroke.
void fillSmallHoles(BinaryImage & img, int maxArea)
{
    std::vector<char> seen(img.data.size(), 0);
    std::vector<std::pair<int, int>> stack, region;
    for (int y = 0; y < img.height; ++y)
        for (int x = 0; x < img.width; ++x)
        {
            if (img.at(x, y) || seen[y * img.width + x])
                continue;
            bool border = false;
            region.clear();
            stack.emplace_back(x, y);
            seen[y * img.width + x] = 1;
            while (!stack.empty())
            {
                auto [cx, cy] = stack.back();
                stack.pop_back();
                region.emplace_back(cx, cy);
                for (int k = 0; k < 8; k += 2)
                {
                    const int nx = cx + DX[k], ny = cy + DY[k];
                    if (nx < 0 || ny < 0 || nx >= img.width || ny >= img.height)
                        border = true;
                    else if (!img.at(nx, ny) && !seen[ny * img.width + nx])
                    {
                        seen[ny * img.width + nx] = 1;
                        stack.emplace_back(nx, ny);
                    }
                }
            }
            if (!border && static_cast<int>(region.size()) <= maxArea)
                for (auto [rx, ry] : region)
                    img.set(rx, ry, true);
        }
}

void zhangSuen(BinaryImage & img)
{
    std::vector<int> del;
    bool changed = true;
    while (changed)
    {
        changed = false;
        for (int pass = 0; pass < 2; ++pass)
        {
            del.clear();
            for (int y = 0; y < img.height; ++y)
                for (int x = 0; x < img.width; ++x)
                {
                    if (!img.at(x, y))
                        continue;
                    const auto r = ring(img, x, y);
                    int b = 0, a = 0;
                    for (int k = 0; k < 8; ++k)
                    {
                        b += r[k];
                        a += !r[k] && r[(k + 1) % 8];
                    }
                    if (b < 2 || b > 6 || a != 1)
                        continue;
                    const bool n = r[0], e = r[2], s = r[4], w = r[6];
                    const bool ok = pass == 0 ? !(n && e && s) && !(e && s && w)
                                              : !(n && e && w) && !(n && s && w);
                    if (ok)
                        del.push_back(y * img.width + x);
                }
            for (int i : del)
                img.data[i] = 0;
            changed |= !del.empty();
        }
    }
}

// True if the set neighbours of (x,y) stay 8-connected without (x,y).
bool neighboursConnected(const BinaryImage & img, int x, int y)
{
    const auto r = ring(img, x, y);
    std::array<int, 8> comp;
    comp.fill(-1);
    int nComp = 0;
    for (int k = 0; k < 8; ++k)
    {
        if (!r[k] || comp[k] >= 0)
            continue;
        std::vector<int> stack{k};
        comp[k] = nComp;
        while (!stack.empty())
        {
            const int i = stack.back();
            stack.pop_back();
            for (int j = 0; j < 8; ++j)
                if (r[j] && comp[j] < 0 && std::abs(DX[i] - DX[j]) <= 1 && std::abs(DY[i] - DY[j]) <= 1)
                {
                    comp[j] = nComp;
                    stack.push_back(j);
                }
        }
        ++nComp;
    }
    return nComp == 1;
}

// Removes pixels whose deletion keeps connectivity (staircase corners, blobs).
void removeRedundant(BinaryImage & img)
{
    bool changed = true;
    while (changed)
    {
        changed = false;
        for (int y = 0; y < img.height; ++y)
            for (int x = 0; x < img.width; ++x)
                if (img.at(x, y) && countNeighbours(img, x, y) >= 2 && neighboursConnected(img, x, y))
                {
                    img.set(x, y, false);
                    changed = true;
                }
    }
}

// Deletes branches from an endpoint to a junction that are shorter than maxLen.
bool pruneSpurs(BinaryImage & img, int maxLen)
{
    bool pruned = false;
    for (int y = 0; y < img.height; ++y)
        for (int x = 0; x < img.width; ++x)
        {
            if (!img.at(x, y) || countNeighbours(img, x, y) != 1)
                continue;
            std::vector<std::pair<int, int>> branch{{x, y}};
            int px = -1, py = -1, cx = x, cy = y;
            bool hitJunction = false;
            while (static_cast<int>(branch.size()) <= maxLen)
            {
                int nx = -1, ny = -1;
                for (int k = 0; k < 8; ++k)
                {
                    const int tx = cx + DX[k], ty = cy + DY[k];
                    if (img.at(tx, ty) && !(tx == px && ty == py))
                    {
                        nx = tx;
                        ny = ty;
                        break;
                    }
                }
                if (nx < 0)
                    break; // isolated segment, keep it
                if (countNeighbours(img, nx, ny) >= 3)
                {
                    hitJunction = true;
                    break;
                }
                px = cx; py = cy; cx = nx; cy = ny;
                branch.emplace_back(cx, cy);
            }
            if (hitJunction)
            {
                for (auto [bx, by] : branch)
                    img.set(bx, by, false);
                pruned = true;
            }
        }
    return pruned;
}

} // namespace

int countNeighbours(const BinaryImage & img, int x, int y)
{
    int c = 0;
    for (int k = 0; k < 8; ++k)
        c += img.at(x + DX[k], y + DY[k]);
    return c;
}

void skeletonize(BinaryImage & img, int maxSpurLength)
{
    keepLargestComponent(img);
    fillSmallHoles(img, maxSpurLength * maxSpurLength);
    zhangSuen(img);
    removeRedundant(img);
    while (pruneSpurs(img, maxSpurLength))
        removeRedundant(img);
}

} // namespace p2s
