#include "check.h"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <vector>

int main()
{
    const p2s::BinaryImage img = p2s::loadBinaryImage(P2S_DATA_DIR "/quad_filled.png");
    CHECK(img.width == 400);
    CHECK(img.height == 300);
    CHECK(!img.at(0, 0));   // background corner
    CHECK(img.at(200, 150)); // inside the region
    CHECK(!img.at(-1, 0));  // outside the image counts as background

    const long nBlack = std::count(img.data.begin(), img.data.end(), 1);
    CHECK(nBlack > 40000 && nBlack < 80000);

    CHECK_THROWS(p2s::loadBinaryImage(P2S_DATA_DIR "/does_not_exist.png"));

    // Decoding from memory gives the same image; garbage throws.
    {
        std::ifstream in(P2S_DATA_DIR "/quad_filled.png", std::ios::binary);
        const std::vector<unsigned char> bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        const p2s::BinaryImage mem = p2s::decodeBinaryImage(bytes.data(), bytes.size());
        CHECK(mem.width == img.width && mem.height == img.height && mem.data == img.data);
        const unsigned char junk[] = {1, 2, 3, 4};
        CHECK_THROWS(p2s::decodeBinaryImage(junk, sizeof junk));
    }

    // Smoothing: sigma 0 is the identity; a large square keeps its area within 1 %; a one-pixel
    // diagonal bridge between two squares is removed.
    {
        p2s::BinaryImage sq = p2s::test::blank(200, 200);
        p2s::test::fillRect(sq, 50, 50, 150, 150);
        p2s::BinaryImage same = sq;
        p2s::smoothBinaryImage(same, 0);
        CHECK(same.data == sq.data);
        p2s::smoothBinaryImage(sq, 4);
        const long area = std::count(sq.data.begin(), sq.data.end(), 1);
        CHECK(std::abs(area - 10000) <= 100);

        p2s::BinaryImage bridge = p2s::test::blank(140, 140);
        p2s::test::fillRect(bridge, 10, 10, 60, 60);
        p2s::test::fillRect(bridge, 80, 80, 130, 130);
        for (int i = 60; i < 80; ++i)
            bridge.set(i, i, true);
        p2s::smoothBinaryImage(bridge, 3);
        for (int i = 62; i < 78; ++i)
            CHECK(!bridge.at(i, i));
        CHECK(bridge.at(35, 35) && bridge.at(105, 105));
    }
    return TEST_RESULT();
}
