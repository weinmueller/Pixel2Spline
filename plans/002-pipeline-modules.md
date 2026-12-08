# 002 – Pipeline modules and first single-patch slice

**Status:** Done

## Context
Plan 001 fits the centreline of one black stroke (`image` → `skeleton` → `trace` → `fit`), all compiled into the `pixel2spline` executable; there are no tests. Goal: split the pipeline into modules with one test each and add a first end-to-end slice from a filled region to a planar B-spline patch:

| Module | Task |
|---|---|
| `image` | Load a black-and-white image (existing `stb_image` loader, kept) |
| `boundary` | Extract the closed boundary of the region (filled region or drawn outline), detect corners |
| `fitting` | Approximate boundary curves with B-splines (existing `fitCurve`, `gsCurveFitting`) |
| `multipatch` | Decompose the domain and build patches; first slice: one `gsCoonsPatch`, optionally improved by `gsBarrierPatch` |

First slice: a simply connected region with exactly four corners → four boundary curves → one Coons patch → `gsMultiPatch` written as XML.

Input (decision by the user): the region is given either as
- **filled**: the black pixels form the region; it must be one unambiguous component (largest 8-connected component, small holes filled), or as
- **outline**: a closed black stroke; the region is its interior, the boundary is the stroke's centreline (skeleton + trace from plan 001).

The mode is detected automatically (a black component that encloses a large white area is an outline) and can be forced with `--input fill|outline`.

CLI: no new executable; `pixel2spline` gets a mode `--patch` (user). Without it, behaviour stays as in plan 001.

Non-goals (follow-up plan 003, triangulation-based decomposition): holes, more or fewer than four corners, decomposition into several patches, interface matching between patches, PGM-specific loader (`stb_image` already reads PNG/JPG/BMP/PGM), guaranteed non-singularity of the parametrization.

## Steps
- [x] 1. `CMakeLists.txt`: build a static library `p2s` from `src/` (`image`, `skeleton`, `trace`, `fit`, `boundary`, `multipatch`); `pixel2spline` links it. Behaviour of `pixel2spline` unchanged.
- [x] 2. `src/boundary.{h,cpp}`: closed boundary `Polyline` (y up, counter-clockwise) for both input modes.
  - filled: keep the largest 8-connected black component, fill small holes; Moore neighbour tracing of the outer contour (pixel centres).
  - outline: existing `skeleton` + `traceSkeleton`; must yield a closed curve, otherwise abort with an error.
  - auto-detection as described in Context; abort if ambiguous (e.g. several components of similar size).
- [x] 3. `src/boundary.{h,cpp}`: corner detection on the contour (turning angle over a window of ±k pixels, threshold angle, non-maximum suppression) → corner indices; split into open `Polyline`s between consecutive corners.
- [x] 4. `src/fit.{h,cpp}`: interpolate the endpoints of open curves exactly (corners must coincide); add a fit with a prescribed knot vector so opposite sides can share one (needed by `gsCoonsPatch`, see risks).
- [x] 5. `src/multipatch.{h,cpp}`: from four boundary curves, orient them (south, east, north, west as required by `gsCoonsPatch`), unify knot vectors of opposite sides, compute the Coons patch → `gsMultiPatch<>`. Throws if the corner count ≠ 4.
- [x] 5b. `src/multipatch.{h,cpp}`: optional optimization of the Coons patch with `gsBarrierPatch<2>` (`patchWise = false`, boundary fixed); fall back to the Coons patch with a warning if it fails or is unavailable in the G+Smo build.
- [x] 6. `src/main.cpp`: new flag `--patch` with options `--input auto|fill|outline`, `--corner-angle` and `--barrier`; writes `out.xml` with the `gsMultiPatch` and prints boundary fit errors.
- [x] 7. Tests: `tests/` with one executable per module (`test_image`, `test_boundary`, `test_fitting`, `test_multipatch`), registered with CTest (`enable_testing()`, `add_test`). Minimal assert helper in `tests/check.h`, no new dependency. Test images are generated in memory (`BinaryImage`) where possible; file tests use `data/`.
- [x] 8. `data/`: add `quad_filled.png` (filled, curved quadrilateral) and `quad_outline.png` (same shape as closed stroke).
- [x] 9. `.claude/knowledges/region-to-patch.md`: contour tracing, corner detection, Coons patch, limitations.
- [x] 10. `CLAUDE.md`: structure table (`tests/`), test command `ctest --test-dir build`; `README.md`: usage of `--patch`.

## Deviations
- Step 6: the region mode option is `-r, --region auto|fill|outline` (`-i, --input` is the image); added `-w, --corner-window`. Default `--corner-angle` is 30°: corners of curved quadrilaterals turn only 40–60°, smooth parts < 25°.
- Step 5: the four sides are oriented before `gsCoonsPatch` (south, east, north, west consistent), so its own reorientation changes nothing and the shared knot vectors stay valid.
- Step 5b: `gsBarrierPatch` is available in the local G+Smo build. `computeTopology()` must run before it; otherwise the boundary is not fixed and the patch folds.
- Step 7: the outline corner test uses 2 px tolerance: the skeleton of a 6 px stroke lies half a pixel off the true centre and thinning rounds corners (measured 1.58 px).
- Step 8: images generated with Python/PIL (script not in the repo).

## Risks
| Risk | Mitigation |
|---|---|
| `gsCoonsPatch` needs matching knot vectors on opposite sides | Fit the second side with the knot vector of the first (merged knots, refit); check against `gsCoonsPatch::preparePatch` |
| Corner detection is noisy on pixel staircases | Smooth turning angle over a window; parameters exposed on the CLI; tests with known corners |
| Coons patch can be singular / folded for strongly non-convex regions | `--barrier`; report min Jacobian determinant on a sample grid as a warning |
| `gsBarrierPatch` needs optional G+Smo components (e.g. HLBFGS) | Check the G+Smo build in step 5b; keep the step optional |
| Contour of pixel centres shrinks the region by half a pixel | Document it; acceptable for the first slice |
| Auto-detection fill/outline guesses wrong | Clear error message; `--input` forces the mode |
| Moving sources into a library breaks the existing build | Verify `pixel2spline` on `data/open_curve.png` and `data/closed_curve.png` after step 1 |

## Verification / Tests
- [x] `cmake --build build` builds without warnings in `src/` and `tests/` (also with `-Wall -Wextra`)
- [x] `ctest --test-dir build` passes all four module tests
- [x] `test_boundary`: a synthetic filled square and the same square as outline each yield 4 corners within 1 px (filled) / 2 px (outline, see deviations) of the true corners; auto-detection picks the right mode
- [x] `test_multipatch`: square region → patch corners match the image corners; Jacobian determinant > 0 on a 10×10 grid; with barrier optimization the boundary is unchanged
- [x] `./build/pixel2spline --patch -i data/quad_filled.png -o out_fill` and `... -i data/quad_outline.png -o out_outline` → one patch each, boundary max error ≤ tol (0.76–1.00 px); XML readable with `gsReadFile`
- [x] `./build/pixel2spline` still reproduces the plan-001 results (14 / 23 control points)
- [x] Visual check: patch with isolines over the image (script in the scratchpad)

## Open points
- none

Resolved: input may be filled region or outline; `--patch` mode in `pixel2spline`; tests as plain CTest executables; triangulation in plan 003; optional `gsBarrierPatch` (all user). Approved by the user on 2026-12-08.
