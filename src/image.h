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

/// Same as loadBinaryImage for an encoded image in memory (e.g. PNG bytes from an upload).
BinaryImage decodeBinaryImage(const unsigned char * bytes, size_t size, int threshold = 128);

/// Smooths the mask: separable Gaussian blur (sigma in pixels, radius 3 sigma, outside = background),
/// then keeps pixels with value >= 0.5. sigma <= 0 leaves the image unchanged.
void smoothBinaryImage(BinaryImage & img, double sigma);

} // namespace p2s
