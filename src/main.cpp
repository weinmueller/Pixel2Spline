#include <gismo.h>
using namespace gismo;

int main()
{
    gsMultiPatch<> mp(*gsNurbsCreator<>::BSplineSquare());
    gsInfo << mp << "\n";
    gsWrite(mp, "square");   // erzeugt square.xml
}
