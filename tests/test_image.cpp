#include "check.h"

#include <algorithm>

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
    return TEST_RESULT();
}
