#pragma once

#include "image.h"

#include <cmath>
#include <exception>
#include <iostream>

namespace p2s::test
{

inline int & failures()
{
    static int n = 0;
    return n;
}

inline BinaryImage blank(int w, int h)
{
    BinaryImage img;
    img.width  = w;
    img.height = h;
    img.data.assign(static_cast<size_t>(w) * h, 0);
    return img;
}

/// Sets the pixels x0 <= x < x1, y0 <= y < y1 (image coordinates, y down).
inline void fillRect(BinaryImage & img, int x0, int y0, int x1, int y1, bool v = true)
{
    for (int y = y0; y < y1; ++y)
        for (int x = x0; x < x1; ++x)
            img.set(x, y, v);
}

} // namespace p2s::test

#define CHECK(cond)                                                                          \
    do {                                                                                     \
        if (!(cond)) {                                                                       \
            std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #cond "\n";       \
            ++p2s::test::failures();                                                         \
        }                                                                                    \
    } while (0)

#define CHECK_NEAR(a, b, tol)                                                                \
    do {                                                                                     \
        const double va_ = (a), vb_ = (b);                                                   \
        if (!(std::abs(va_ - vb_) <= (tol))) {                                               \
            std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK_NEAR failed: " #a " = "     \
                      << va_ << ", " #b " = " << vb_ << ", tol " << (tol) << "\n";           \
            ++p2s::test::failures();                                                         \
        }                                                                                    \
    } while (0)

#define CHECK_THROWS(expr)                                                                   \
    do {                                                                                     \
        bool thrown_ = false;                                                                \
        try { expr; } catch (const std::exception &) { thrown_ = true; }                     \
        if (!thrown_) {                                                                      \
            std::cerr << __FILE__ << ":" << __LINE__ << ": no exception: " #expr "\n";       \
            ++p2s::test::failures();                                                         \
        }                                                                                    \
    } while (0)

#define TEST_RESULT() (p2s::test::failures() == 0 ? 0 : 1)
