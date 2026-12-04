#include "image.h"

#include <stdexcept>

#define STB_IMAGE_IMPLEMENTATION
#include <stb_image.h>

namespace p2s
{

BinaryImage loadBinaryImage(const std::string & path, int threshold)
{
    int w, h, n;
    unsigned char * px = stbi_load(path.c_str(), &w, &h, &n, 2); // grey + alpha
    if (!px)
        throw std::runtime_error("cannot read image '" + path + "': " + stbi_failure_reason());

    BinaryImage img;
    img.width  = w;
    img.height = h;
    img.data.resize(static_cast<size_t>(w) * h);
    for (size_t i = 0; i < img.data.size(); ++i)
        img.data[i] = px[2 * i] < threshold && px[2 * i + 1] >= 128; // transparent = background

    stbi_image_free(px);
    return img;
}

} // namespace p2s
