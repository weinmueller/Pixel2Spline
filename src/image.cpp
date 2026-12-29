#include "image.h"

#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>

#define STB_IMAGE_IMPLEMENTATION
#include <stb_image.h>

namespace p2s
{

namespace
{

// Takes ownership of px (grey + alpha, as returned by stbi_load*).
BinaryImage binarize(unsigned char * px, int w, int h, int threshold)
{
    const std::unique_ptr<unsigned char, void (*)(void *)> owner(px, stbi_image_free);
    BinaryImage img;
    img.width  = w;
    img.height = h;
    img.data.resize(static_cast<size_t>(w) * h);
    for (size_t i = 0; i < img.data.size(); ++i)
        img.data[i] = px[2 * i] < threshold && px[2 * i + 1] >= 128; // transparent = background
    return img;
}

} // namespace

BinaryImage loadBinaryImage(const std::string & path, int threshold)
{
    int w, h, n;
    unsigned char * px = stbi_load(path.c_str(), &w, &h, &n, 2); // grey + alpha
    if (!px)
        throw std::runtime_error("cannot read image '" + path + "': " + stbi_failure_reason());
    return binarize(px, w, h, threshold);
}

BinaryImage decodeBinaryImage(const unsigned char * bytes, size_t size, int threshold)
{
    if (size > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::runtime_error("cannot read image: too large");
    int w, h, n;
    unsigned char * px = stbi_load_from_memory(bytes, static_cast<int>(size), &w, &h, &n, 2);
    if (!px)
        throw std::runtime_error(std::string("cannot read image: ") + stbi_failure_reason());
    return binarize(px, w, h, threshold);
}

void smoothBinaryImage(BinaryImage & img, double sigma)
{
    if (sigma <= 0 || img.data.empty())
        return;
    const int r = static_cast<int>(std::ceil(3 * sigma));
    std::vector<double> k(2 * r + 1);
    double sum = 0;
    for (int i = -r; i <= r; ++i)
        sum += k[i + r] = std::exp(-0.5 * i * i / (sigma * sigma));
    for (double & v : k) v /= sum;

    const int w = img.width, h = img.height;
    std::vector<double> rows(img.data.size(), 0.0);
    for (int y = 0; y < h; ++y)
        for (int x = 0; x < w; ++x)
        {
            double v = 0;
            for (int i = std::max(-r, -x); i <= std::min(r, w - 1 - x); ++i)
                v += k[i + r] * img.data[y * w + x + i];
            rows[y * w + x] = v;
        }
    for (int y = 0; y < h; ++y)
        for (int x = 0; x < w; ++x)
        {
            double v = 0;
            for (int i = std::max(-r, -y); i <= std::min(r, h - 1 - y); ++i)
                v += k[i + r] * rows[(y + i) * w + x];
            img.data[y * w + x] = v >= 0.5;
        }
}

} // namespace p2s
