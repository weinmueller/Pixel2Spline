#include "classify.h"

#include "skeleton.h"
#include "trace.h"

#include <exception>

namespace p2s
{

namespace
{

bool isOpenPath(const BinaryImage & img, int maxSpurLength)
{
    BinaryImage skel = img;
    skeletonize(skel, maxSpurLength);
    try
    {
        return !traceSkeleton(skel).closed;
    }
    catch (const std::exception &)
    {
        return false; // branches
    }
}

} // namespace

ShapeInfo classifyShape(const BinaryImage & img, int maxSpurLength)
{
    ShapeInfo info;
    info.figures = measureStroke(img, maxSpurLength);
    if (isOutline(info.figures))
        info.shape = Shape::ClosedCurve;
    else if (info.figures.width() < kMaxOpenStrokeRatio * info.figures.skeleton
             && (info.openPath = isOpenPath(img, maxSpurLength)))
        info.shape = Shape::OpenCurve;
    else
        info.shape = Shape::Region;
    return info;
}

const char * shapeName(Shape s)
{
    switch (s)
    {
    case Shape::OpenCurve:   return "open_curve";
    case Shape::ClosedCurve: return "closed_curve";
    case Shape::Region:      return "region";
    }
    return "region";
}

} // namespace p2s
