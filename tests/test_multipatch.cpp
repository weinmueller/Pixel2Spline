#include "boundary.h"
#include "check.h"
#include "multipatch.h"

#include <array>
#include <cmath>
#include <vector>

using namespace gismo;
using p2s::test::blank;
using p2s::test::fillRect;

int main()
{
    // Filled square, corner pixel centres (40.5|30.5) .. (159.5|129.5), y up.
    p2s::BinaryImage img = blank(200, 160);
    fillRect(img, 40, 30, 160, 130);
    const p2s::Boundary b = p2s::extractBoundary(img, p2s::RegionInput::Fill, 10);
    const std::vector<p2s::Polyline> sides = p2s::splitAtCorners(b.loop, p2s::detectCorners(b.loop, 30, 8));

    p2s::PatchOptions opt;
    const p2s::PatchResult coons = p2s::buildSinglePatch(sides, opt);
    CHECK(coons.mp.nPatches() == 1);
    CHECK(coons.mp.nBoundary() == 4);
    CHECK(coons.minDetJ > 0);
    for (double e : coons.sideMaxErr)
        CHECK(e <= opt.fit.tol);

    // Parametric corners lie on the image corners (in some orientation).
    gsMatrix<> uv(2, 4), xy;
    uv << 0, 1, 0, 1,
          0, 0, 1, 1;
    coons.mp.patch(0).eval_into(uv, xy);
    const std::vector<std::array<double, 2>> expected = {{{40.5, 30.5}}, {{159.5, 30.5}}, {{40.5, 129.5}}, {{159.5, 129.5}}};
    for (const auto & e : expected)
    {
        double best = 1e9;
        for (index_t j = 0; j < xy.cols(); ++j)
            best = std::min(best, std::hypot(xy(0, j) - e[0], xy(1, j) - e[1]));
        CHECK_NEAR(best, 0.0, 1.0);
    }

    // Barrier optimization keeps the boundary and a valid parametrization.
    opt.barrier = true;
    const p2s::PatchResult bar = p2s::buildSinglePatch(sides, opt);
    CHECK(bar.barrierApplied);
    CHECK(bar.minDetJ > 0);
    const gsMatrix<index_t> bidx = coons.mp.basis(0).allBoundary();
    for (index_t k = 0; k < bidx.rows(); ++k)
        CHECK_NEAR((coons.mp.patch(0).coef(bidx(k, 0)) - bar.mp.patch(0).coef(bidx(k, 0))).norm(), 0.0, 1e-8);

    // Not four corners.
    CHECK_THROWS(p2s::buildSinglePatch(std::vector<p2s::Polyline>(sides.begin(), sides.begin() + 3), opt));

    return TEST_RESULT();
}
