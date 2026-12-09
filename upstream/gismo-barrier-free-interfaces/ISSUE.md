**Title:** `gsBarrierPatch` with free interfaces (`patchWise = false`) breaks multipatches whose interfaces join differently oriented sides

### Summary

With `gsBarrierPatch<2>(mp, /*patchWise=*/false)` the result depends on how the patches are parametrized, not only on the geometry. For two unit squares that are already the exact solution (affine, det J = 1), the optimization keeps them unchanged only if the interface is `east ↔ west`. If patch 1 is rotated in parameter space, the result degrades (`east ↔ south`, `east ↔ north`: min det J = 0.37) or blows up (`east ↔ east`: min det J ≈ −4.7·10¹⁰). Interface conformity is preserved in every case; the shape is what changes.

The cause seems to be the second stage of `gsBarrierCore::computePDEPatch` (`needPDEH1`, enabled by default). Its residual does not vanish at the exact solution once the patches' parametric orientations differ across an interface. With `needPDEH1 = false` all four cases of this example stay exact. On larger non-affine layouts, however, the global mode diverges even then (see Analysis).

### Minimal example

Two files below; build against a G+Smo build directory:

```bash
cmake -S . -B build -Dgismo_DIR=/path/to/gismo/build -DCMAKE_BUILD_TYPE=Release
cmake --build build && ./build/barrier_repro
```

Output (min det J, exact value 1):

```
case               | input det J | H1 residual at input | free, H1 on | free, H1 off | patch-wise
-------------------|-------------|----------------------|-------------|--------------|-----------
A  east <-> west   |           1 |           3.8036e-16 |           1 |            1 |         1
B  east <-> south  |           1 |             0.600925 |    0.370901 |            1 |         1
C  east <-> east   |           1 |             0.849837 | -4.66605e+10 |            1 |         1
D  east <-> north  |           1 |             0.600925 |    0.370901 |            1 |         1
```

The four cases describe the same geometry, the rectangle [0,2]×[0,1]; only the parametrization of patch 1 differs. "H1 residual at input" is the residual of the `needPDEH1` stage, with its expression copied from `computePDEPatch` and evaluated at the input. It should be zero for the exact solution.

<details><summary><code>CMakeLists.txt</code></summary>

```cmake
cmake_minimum_required(VERSION 3.16)
project(barrier_repro CXX)
find_package(gismo REQUIRED)
add_executable(barrier_repro barrier_repro.cpp)
target_include_directories(barrier_repro PRIVATE ${GISMO_INCLUDE_DIRS})
target_link_directories(barrier_repro PRIVATE ${GISMO_LIBRARY_DIR})
target_compile_features(barrier_repro PRIVATE cxx_std_17)
target_link_libraries(barrier_repro ${GISMO_LIBRARIES})
set_target_properties(barrier_repro PROPERTIES BUILD_RPATH "${GISMO_LIBRARY_DIR}")
```
</details>

<details><summary><code>barrier_repro.cpp</code></summary>

```cpp
// Reproducer: gsBarrierPatch<2> with free interfaces (patchWise = false) degrades or destroys
// a two-patch parametrization that is already optimal, unless both patches are parametrized
// with the same orientation.
//
// Geometry: the rectangle [0,2]x[0,1] as two unit squares. Every patch is an affine map
// (det J = 1), so the input is the exact solution and should be returned unchanged.
// Only the parametrization of patch 1 differs between the cases:
//   A: (u,v) -> (1+u,   v)    interface east(0) <-> west(1)   (same orientation)
//   B: (u,v) -> (1+v, 1-u)    interface east(0) <-> south(1)  (rotated  90 deg)
//   C: (u,v) -> (2-u, 1-v)    interface east(0) <-> east(1)   (rotated 180 deg)
//   D: (u,v) -> (2-v,   u)    interface east(0) <-> north(1)  (rotated 270 deg)
#include <gismo.h>
using namespace gismo;

gsVector<real_t, 2> vec(real_t x, real_t y) { gsVector<real_t, 2> v; v << x, y; return v; }

// Bi-quadratic patch with 4x4 elements representing (u,v) -> o + u*a + v*b exactly
// (control points = affine map at the Greville abscissae).
gsTensorBSpline<2> affinePatch(const gsVector<real_t, 2> & o, const gsVector<real_t, 2> & a,
                               const gsVector<real_t, 2> & b)
{
    gsKnotVector<> kv(0, 1, 3, 3);
    gsTensorBSplineBasis<2> basis(kv, kv);
    const gsMatrix<> g = basis.anchors();
    gsMatrix<> coefs(g.cols(), 2);
    for (index_t i = 0; i < g.cols(); ++i)
        coefs.row(i) = (o + g(0, i) * a + g(1, i) * b).transpose();
    return gsTensorBSpline<2>(basis, give(coefs));
}

gsMultiPatch<> twoSquares(const gsVector<real_t, 2> & o, const gsVector<real_t, 2> & a,
                          const gsVector<real_t, 2> & b)
{
    gsMultiPatch<> mp;
    mp.addPatch(affinePatch(vec(0, 0), vec(1, 0), vec(0, 1)));
    mp.addPatch(affinePatch(o, a, b));
    mp.computeTopology();
    return mp;
}

// Minimum Jacobian determinant on a 21x21 grid per patch.
real_t minDetJ(const gsMultiPatch<> & mp)
{
    const int n = 21;
    gsMatrix<> pts(2, n * n);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
            pts.col(j * n + i) << real_t(i) / (n - 1), real_t(j) / (n - 1);
    real_t m = std::numeric_limits<real_t>::max();
    for (size_t k = 0; k < mp.nPatches(); ++k)
    {
        const gsMatrix<> J = mp.patch(k).deriv(pts);
        for (index_t c = 0; c < pts.cols(); ++c)
            m = std::min(m, J(0, c) * J(3, c) - J(1, c) * J(2, c));
    }
    return m;
}

// Residual of the second stage ("needPDEH1") of gsBarrierCore::computePDEPatch,
// expression copied from there, evaluated at the input (= exact solution).
real_t h1Residual(const gsMultiPatch<> & mp)
{
    gsMultiBasis<> mb(mp);
    gsExprAssembler<> A;
    A.setIntegrationDomain(mb.domain());
    gsBoundaryConditions<> bc;
    bc.setGeoMap(mp);
    for (auto bit = mp.bBegin(); bit != mp.bEnd(); ++bit)
        bc.addCondition(*bit, condition_type::dirichlet, nullptr);
    auto v = A.getSpace(mb, 2);
    v.setup(bc, dirichlet::homogeneous, 0);
    auto G = A.getMap(mp);
    auto invJacMat = jac(G).inv();
    auto jacU = jac(v) * invJacMat;
    A.initSystem();
    A.assemble(jacU % invJacMat);
    return A.rhs().norm();
}

real_t optimizedMinDetJ(const gsMultiPatch<> & mp, bool patchWise, bool needPDEH1)
{
    gsBarrierPatch<2> bp(mp, patchWise);
    bp.options().setSwitch("needPDEH1", needPDEH1);
    bp.compute();
    return minDetJ(bp.result());
}

int main()
{
    const std::vector<std::pair<std::string, gsMultiPatch<>>> cases = {
        {"A  east <-> west ", twoSquares(vec(1, 0), vec( 1, 0), vec( 0,  1))},
        {"B  east <-> south", twoSquares(vec(1, 1), vec( 0, -1), vec( 1,  0))},
        {"C  east <-> east ", twoSquares(vec(2, 1), vec(-1, 0), vec( 0, -1))},
        {"D  east <-> north", twoSquares(vec(2, 0), vec( 0, 1), vec(-1,  0))},
    };

    std::ostringstream table;
    table << "case               | input det J | H1 residual at input | free, H1 on | free, H1 off | patch-wise\n"
          << "-------------------|-------------|----------------------|-------------|--------------|-----------\n";
    for (const auto & c : cases)
    {
        GISMO_ENSURE(c.second.nInterfaces() == 1, "topology not detected");
        table << c.first << "  | " << std::setw(11) << minDetJ(c.second)
              << " | " << std::setw(20) << h1Residual(c.second)
              << " | " << std::setw(11) << optimizedMinDetJ(c.second, false, true)
              << " | " << std::setw(12) << optimizedMinDetJ(c.second, false, false)
              << " | " << std::setw(9)  << optimizedMinDetJ(c.second, true, true) << "\n";
    }
    gsInfo << "\nmin det J (exact: 1)\n" << table.str();
    return 0;
}
```
</details>

### Analysis

- **Not the DoF mapper.** `_makeMapperGlobalPatches` couples the interfaces correctly: the matched control points coincide after the optimization. The numbering of the unknowns (`m_mapper`) is also identical to the numbering of the residual's test functions (`space1.setup(bc, dirichlet::homogeneous, 0)`) in all four cases (checked separately).
- **Stage 1** (Winslow form with `hess(G)`) vanishes trivially for affine patches, so this example does not test it.
- **Stage 2** (`needPDEH1`) assembles `jac(v) * jac(G).inv() % jac(G).inv()`, i.e. ∇ₓv : (∂ξ/∂x), which looks like the weak form of the inverse harmonic map Δₓξ = 0. The parameter coordinates ξ are defined per patch. They are continuous across an interface only if both patches share the parametric orientation there. With a rotated patch, ∂ξ/∂x jumps at the interface, the interface contributions of the two patches no longer cancel, and the residual is nonzero at the exact solution (0.60 for 90°/270°, 0.85 for 180°). The solver then moves the interface away from the optimum.
- **Real layouts.** Multipatch layouts from unstructured decompositions (e.g. quad layouts from triangulations) almost always contain such interfaces, so `patchWise = false` with default options is currently not usable for them. In our application, valid Coons multipatches with 5–30 patches (min det J > 0, unchanged by patch-wise mode) end with min det J between −10⁸ and −10²⁰ in global mode, **also with `needPDEH1 = false`**. Stage 1 therefore seems to have a problem of its own on non-affine multipatches, which the affine example above cannot show. With 2 patches, `needPDEH1 = false` gives valid results.

- **Variational method is fine.** After rebuilding with `-DGISMO_OPTIONAL=gsHLBFGS` and setting `ParamMethod = 3` (`BarrierPatch`), all four cases stay exact (min det J = 1) in global mode. On our 5–30-patch layouts it also stays valid. The problem is therefore specific to `PDEPatch`, which is the default and the only method available without `gsHLBFGS`.

### Possible fixes (suggestions)

1. Make the `needPDEH1` residual independent of the patch parametrization, or skip that stage when an interface joins differently oriented sides.
2. At least document the limitation, or warn in `_makeMapperGlobalPatches` when such an interface exists.
3. Minor: the comment in `gsBarrierCore::defaultOptions` says `ParamMethod` 0 is "Barrier patch (default)", but `enum class ParamMethod` starts with `PDEPatch`. 0 is therefore `PDEPatch`.

### Environment

- G+Smo `dev` @ `61548b6e7` (2026-12-03), Release build; results above without optional modules (default `ParamMethod` = `PDEPatch`). The `BarrierPatch` comparison uses the same commit with `GISMO_OPTIONAL=gsHLBFGS`.
- GCC 15.2.0, Ubuntu (Linux)
