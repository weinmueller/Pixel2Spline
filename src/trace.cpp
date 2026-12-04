#include "trace.h"

#include "skeleton.h"

#include <stdexcept>
#include <string>

namespace p2s
{

Polyline traceSkeleton(const BinaryImage & skel)
{
    int sx = -1, sy = -1, nPix = 0;
    for (int y = 0; y < skel.height; ++y)
        for (int x = 0; x < skel.width; ++x)
        {
            if (!skel.at(x, y))
                continue;
            ++nPix;
            const int n = countNeighbours(skel, x, y);
            if (n > 2)
                throw std::runtime_error("curve branches at pixel (" + std::to_string(x) + ", " +
                                         std::to_string(y) + "); only simple curves are supported");
            if (sx < 0 || (n == 1 && countNeighbours(skel, sx, sy) != 1))
            {
                sx = x;
                sy = y;
            }
        }
    if (nPix < 2)
        throw std::runtime_error("no curve found in image");

    Polyline line;
    line.closed = countNeighbours(skel, sx, sy) == 2;

    // 4-neighbours first, so diagonal shortcuts are not taken
    static const int DX[8] = {0, 1, 0, -1, 1, 1, -1, -1};
    static const int DY[8] = {-1, 0, 1, 0, -1, 1, 1, -1};

    std::vector<char> visited(skel.data.size(), 0);
    int cx = sx, cy = sy;
    while (true)
    {
        visited[cy * skel.width + cx] = 1;
        line.pts.push_back({cx + 0.5, skel.height - cy - 0.5});
        int k = 0;
        for (; k < 8; ++k)
        {
            const int nx = cx + DX[k], ny = cy + DY[k];
            if (skel.at(nx, ny) && !visited[ny * skel.width + nx])
                break;
        }
        if (k == 8)
            break;
        cx += DX[k];
        cy += DY[k];
    }

    if (static_cast<int>(line.pts.size()) != nPix)
        throw std::runtime_error("skeleton is not a single simple curve");
    return line;
}

} // namespace p2s
