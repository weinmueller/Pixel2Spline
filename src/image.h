#pragma once

#include <string>
#include <vector>

namespace p2s
{

/// Binary image, row-major, row 0 = top. true = curve (dark) pixel.
struct BinaryImage
{
    int width  = 0;
    int height = 0;
    std::vector<char> data;

    bool at(int x, int y) const
    {
        return x >= 0 && y >= 0 && x < width && y < height && data[y * width + x];
    }
    void set(int x, int y, bool v) { data[y * width + x] = v; }
};

/// Loads an image file (PNG/JPG/BMP/...) and marks pixels darker than threshold.
BinaryImage loadBinaryImage(const std::string & path, int threshold = 128);

} // namespace p2s
