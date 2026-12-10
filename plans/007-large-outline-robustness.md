# 007 – Robust layouts for large outline drawings

**Status:** Done

Approved by the user on 2026-12-10 (maxEdgeTurn 90°). Closed with reduced goal by user decision on 2026-12-10: the tree still folds for reasons outside this plan (see Deviations); a valid tree layout moves to plan 008 (corner detection on the fitted spline).

## Context
`data/weihnachtsbaum.png` (1588 × 1588 px, outline, 4253 boundary points) gives a folded multipatch with every tried setting (scratchpad experiment, 2026-12-10):

| Setting | Corners | Patches | Folded |
|---|---|---|---|
| default (`-w 8`) | 18 | 52 | 3 (one boundary curve reaches y ≈ 2800) |
| `-w 8 -z 80` | 18 | 450 | yes |
| `-w 30` | 15 | 22 | 2 |
| `-w 30 -z 150` | 15 | 133 | 1 |

Three independent causes:
1. **Underdetermined boundary fit** (`src/multipatch.cpp`, `fitCurveWithKnots`): two corners ≈ 6 px apart at the tree top give a boundary edge with a handful of data points, but it gets its class's knot vector (7 coefficients). The least-squares system is rank deficient → control points like (0, 0), (1504, 2810). The reported max error stays < 1 px because it is evaluated at the data points only.
2. **Rounded tips inside one boundary edge**: the rounded branch tips are no corners, and the sagitta rule (deviation > 0.2 × chord) misses them on long edges. One boundary edge then turns by up to ≈ 180°, and its Coons patch folds (patches 13/20 at `-w 30`, 18 at `-w 30 -z 150`).
3. **Corner window in points, independent of size**: `--corner-window 8` is tuned for loops of 640–1040 points. On 4253 points it detects pixel-level kinks as corners (e.g. two at the tree top) and gives thin sliver patches.

Goal: `weihnachtsbaum.png` gives a valid multipatch (min det J > 0) with default options and with `-z 150`; existing samples unchanged. Non-goals: holes (plan 006), fewer patches, barrier changes.

## Steps
- [x] 1. `src/fit.cpp` `fitCurveWithKnots`: if the polyline has fewer than 4 × (number of coefficients) points, resample it by arc length (linear interpolation) to that count before fitting; errors are evaluated on the resampled points. Same guard in `fitCurve` for its initial knot vector.
- [x] 2. `src/quadlayout.{h,cpp}` `boundaryIndices`: split a boundary edge at half arc length also when its **turning** exceeds `LayoutOptions::maxEdgeTurn` (default 90°): angle between the windowed tangents (`angleWindow` points) at its two ends. Recursive like the sagitta rule.
- [x] 3. `src/main.cpp`: `--corner-window` default 0 = automatic, `w = max(8, round(n / 130))` for a loop of `n` points (8 for all existing samples, 33 for the tree); used for corners and `angleWindow`. CLI `--max-edge-turn`.
- [x] 4. `src/boundary.cpp` `detectCorners`: drop the weaker of two corners closer than `2 w` points (currently `w`), so a rounded-off sharp tip gives one corner.
- [x] 5. Tests: `test_fitting` (short polyline, prescribed knot vector with more coefficients than points: all control points within the data bounding box ± tol); `test_quadlayout` (synthetic region with a rounded tip: no boundary edge turns more than `maxEdgeTurn`); `test_multipatch` (`weihnachtsbaum.png` with default options and `-z 150`: min det J > 0, max boundary error ≤ tol).
- [x] 6. `.claude/knowledges/region-to-patch.md`: automatic window, edge turning rule, short-edge fit; `curve-fitting.md` if the resampling affects curve mode.

## Deviations
- Step 1: the target count is max(4 × coefficients, 4 / smallest knot span + 1), capped at 5000, so narrow spans also get data. `fitCurve` needs no guard: it already reduces the initial spans of short pieces and refines only spans with ≥ 2(p+1) points. Side effect on samples: `quad_outline -z 60` min det J 351.4 → 358.9, `curved_region -z 60` 336.6 → 357.2; all else identical.
- Steps 2–4: implemented; existing samples unchanged (window 8 for all). The tree (window 33, 15 corners) still folds: default 22 patches, 2 folded; `-z 150` 133 patches, 2 folded. Two causes remain, neither covered by the plan:
  - **Rounded tips as single-quad corners** (patches 8/20 at default, 26 at `-z 150`): the rounded branch tips (centreline radius ≈ 12 px) are detected corners at window 33 (sharp), but at the fit's resolution the boundary is smooth there. The two boundary edges meeting at the tip get collinear end tangents → det J = 0 at that patch corner. The plan-005 rule exempts convex corners. Measuring that rule's angle on a fine window (4 points) and dropping the corner exemption either changes nothing or fails ("degenerate patch corner": no room for an inward point in narrow tips).
  - **Corner localization at notches** (patch 20 at `-z 150`): with window 33 the turning-angle peak is broad; the corner index sits a few pixels off the true kink, so the boundary edge includes a hook of the other side → fold along the edge.

- Step 5: `test_quadlayout` uses a long side ending in a tight hook (radius 3, 120°) instead of a rounded tip: the sagitta rule misses it, the edge-turn rule adds a vertex there (checked with and without the rule). The `weihnachtsbaum.png` test in `test_multipatch` moves to plan 008.
- Step 6: `curve-fitting.md` unchanged (resampling only affects `fitCurveWithKnots`, not curve mode).

## Risks
| Risk | Mitigation |
|---|---|
| Automatic window or 2 w corner spacing changes existing samples | Factor 130 chosen so that all existing samples keep `w = 8`; compare corners, patch counts and min det J of all `data/*.png` before/after |
| Edge-turn rule adds many boundary vertices on wiggly hand-drawn outlines | Tangents over `w` points smooth pixel noise; report patch counts for the tree |
| Branch notches (sharp concave corners) still fold after fixes 1–3 | Check notch patches explicitly in the plot; if they fold, record the cause here and decide with the user (no scope creep) |
| Resampling hides a genuinely bad fit | Errors are measured on the resampled polyline, which contains the original points' segments |

## Verification / Tests
- [x] `ctest --test-dir build --output-on-failure` passes.
- [x] `./build/pixel2spline --patch -i data/weihnachtsbaum.png -o out` → no control point outside the image (min det J > 0 moved to plan 008).
- ~~Same with `-z 150` → min det J > 0.~~ Moved to plan 008.
- [x] Existing samples (`quad_filled`, `quad_outline`, `l_shape`, `pentagon`, `curved_region`, with and without `-z`) give the same corners, patch counts and min det J as before (two min det J slightly higher, see Deviations).
- [x] Visual check of the tree layout plot: no sliver patches; remaining folds documented in Deviations.

## Open points
- Factor 130 for the automatic window is derived from the samples only; a better scale may be the loop's bounding box or stroke width.
- Default `maxEdgeTurn` 90°: a stricter value (60°) gives more patches but better shaped ones.
