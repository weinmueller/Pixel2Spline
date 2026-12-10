# 008 – Corner detection on the fitted boundary spline

**Status:** Done

Approved by the user on 2026-12-10, with the scale measurement (step 0) instead of a fixed `L = perimeter / 65`.

## Context
Corners are detected on the pixel loop by a turning angle over ±`w` points (`detectCorners`, `src/boundary.cpp`). Plan 007 made `w` scale with the loop, but `weihnachtsbaum.png` still folds (plan 007, Deviations):
- **Rounded tips** (centreline radius ≈ 12 px) are corners at patch scale, but the side fits follow the rounding, so both sides end with collinear tangents → det J = 0 at that patch corner.
- **Localization**: with a large window the turning peak is broad; the corner index sits a few pixels off the kink and leaves a hook in the side.

Literature (from memory, not verified): curvature scale space (Mokhtarian & Mackworth 1992) detects corners at a coarse scale and localizes them at a fine one; Potrace (Selinger 2003) decides corner vs. smooth per vertex with a parameter; dominant-point knot placement (e.g. Park & Lee 2007) fits first and puts full-multiplicity knots at curvature peaks; IGA domain parameterization (e.g. Buchegger & Jüttler) treats corners as the C0 points of a spline boundary.

Approach (user decision 2026-12-10): fit the closed loop first, detect corners on the spline, make every corner a C0 kink.
1. Smooth closed fit of the loop (`fitCurve`, closed, tolerance `--corner-fit-tol`, default 2 px).
2. Curvature κ(s) on a dense arc-length grid (0.5 px). Turning over a scale `L`: `T(s) = ∫ κ` over `[s − L/2, s + L/2]`. Candidates: local maxima of |T| above `--corner-angle`; non-maximum suppression at distance `L`. `L` in pixels replaces the window in points; its default comes from the scale measurement (step 0). Plan 007's `n / 130` only kept the samples (≤ 1039 points) at `w = 8` and is not justified beyond that.
3. **Localization**: the corner is the arg max of |κ| inside the candidate's `L` interval, mapped to the nearest loop point.
4. **Rounding**: radius `r = 1/|κ|max`. If `r > --corner-fit-tol`, the corner is rounded: side data within arc length `t = r · θ / 2` of the corner (θ: turning of the candidate) is dropped before the side fits, so the sides run straight into the corner point (a real kink). The boundary deviation there is reported (`max error` gets a separate `corner rounding` line).

Non-goals: holes (plan 006); smooth (non-corner) treatment of rounded tips with ≥ 2 quads; curve mode (`pixel2spline` without `--patch`); fewer patches.

## Steps
- [x] 0. **Scale measurement** (scratchpad tool on top of step 1): corner count vs. `L` (≈ 4–200 px, logarithmic) for all `data/*.png` and the tree. Find each image's plateau (count constant over a wide range of `L`, as in curvature scale space). Derive a default `L` relative to perimeter or √area that lies on every plateau; record the table and the rule here. No common plateau → `L` stays a parameter; ask the user for the default.
- [x] 1. `src/boundary.{h,cpp}`: `struct Corner { int index; double trim; double radius; }`; `detectCornersOnSpline(loop, opt)` per steps 1–4 above, returning sorted corners. `detectCorners` stays for comparison and tests.
- [x] 2. `src/boundary.{h,cpp}` / `src/quadlayout.{h,cpp}`: helper `trimmedPiece(piece, trimStart, trimEnd)`: drops interior points within the given arc length of either end, keeps both end points.
- [x] 3. `src/multipatch.cpp`: single patch (`splitAtCorners` sides) and multipatch boundary edges adjacent to a rounded corner are fitted on trimmed data; the reported max error is measured on the trimmed data, the rounding deviation separately.
- [x] 4. `src/quadlayout.{h,cpp}`: layout takes `std::vector<Corner>`; corner set for the steep-vertex rule unchanged.
- [x] 5. `src/main.cpp`: use `detectCornersOnSpline`; options `--corner-fit-tol`, `--corner-scale` (L in px, 0 = automatic); `--corner-window` stays for `angleWindow` (boundary angle, edge turn). Report corners as `N corners (M rounded, max rounding deviation x px)`.
- [x] 6. Tests: `test_boundary` (polygon with known corners: detected within 1 px; same polygon with corners rounded to radius 10: corners found at the apex, `radius` ≈ 10, `trim` > 0; smooth circle: no corners); `test_multipatch` (`weihnachtsbaum.png` default and `-z 150`: min det J > 0; all existing samples: same corner count and patch count as before, min det J > 0).
- [x] 7. `.claude/knowledges/region-to-patch.md`: new Corners section (spline, turning scale, localization, rounding); remove the plan 007 limitation entry once fixed.

## Deviations
- Step 0 result (`detectCornersOnSpline`, fit tol 2 px, angle 30°; corner count per `L` in px):

  | Image | perimeter | 4 | 6 | 8 | 11 | 16 | 22 | 32 | 45 | 64 | 90 | 128 | 181 | current |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
  | `quad_filled` | 914 | 1 | 2 | 2 | 4 | 4 | **4** | **4** | **4** | 4 | 4 | 4 | 3 | 4 |
  | `quad_outline` | 911 | 0 | 0 | 2 | 3 | 3 | **4** | **4** | **4** | 4 | 4 | 4 | 3 | 4 |
  | `l_shape` | 1039 | 6 | 6 | 6 | 6 | 6 | **6** | **6** | **6** | 6 | 6 | 4 | 3 | 6 |
  | `pentagon` | 744 | 5 | 5 | 5 | 5 | 5 | **5** | **5** | **5** | 5 | 5 | 4 | 3 | 5 |
  | `curved_region` | 924 | 2 | 2 | 3 | 3 | 3 | **4** | **4** | **4** | 5 | 5 | 5 | 4 | 3 |
  | `closed_curve` | 896 | 0 | 0 | 0 | 0 | 2 | **2** | **2** | **2** | 4 | 4 | 4 | 4 | 0 |
  | `weihnachtsbaum` | 5113 | 7 | 7 | 9 | 15 | 15 | **15** | **15** | **15** | 15 | 15 | 15 | 14 | 15 |

  The common plateau is an **absolute** range, `L` = 22–45 px; relative to perimeter there is none (samples need ≥ 2.4 %, the tree ≤ 2.5 %). The lower end is set by pixel noise and the stroke rounding, both absolute in pixels. Default `L = 32 px` (geometric middle). `curved_region` gets 4 corners instead of 3: the two lower kinks where the side arcs meet the bottom arc are both found now (visible in the image); previously one was missed. `closed_curve` (rounded diamond) gets its two sharper tips. Rule: a uniform circle of radius `r` gets corners once `L > 0.52 r` (turning criterion); the samples have no such tight smooth curves.
- Step 1: "rounded if r > fit tol" is not usable: the 2 px fit rounds even sharp pixel corners with r ≈ 5–16 (`quad_filled`). Every corner is trimmed by the fit's rounding zone instead: arc length on either side where the curvature exceeds a quarter of its maximum, capped at `L/2` (tree tips: 16 px, notches 5–7 px, `quad_filled` 5–10 px).
- Steps 1/3 (corner placement): three variants on the samples and the tree.
  - Curvature maximum, nearest loop point: tree valid, but the filled square's corners 2 px off (the rounding cuts the corner, so the nearest loop point lies beside it).
  - Nudged to the largest pixel-scale turning: square exact, but at concave stroke corners the skeleton has a ≈ 3 px bulge; the nudged corner left a hook that crossed the interior edge (tree folded again at `-z 0/80`). Dropped.
  - **Kept**: middle of the rounding zone, mapped to the loop point with least offset along the tangent. Square within 1 px, tree valid.
- Step 2: dropping trimmed points left the fit unconstrained there; short edges at the tips curled (`-z 150` folded 4 patches). Trimmed points are instead replaced by points on the chord from the corner to the first kept point, so the fit runs straight into the corner.
- Step 3: single patch via a new overload `buildSinglePatch(loop, corners, opt)`; trims passed as `PatchOptions::trim` (loop index → arc length); `PatchResult::trimDev` = max distance of the untrimmed data to the curves.
- Step 4: not needed; the layout keeps corner indices (`cornerIndices`), trims only matter for the fits.
- Step 5: `--corner-scale` default 32 px (no automatic mode, see step 0); report line `corner trim : x px` instead of counting rounded corners (every corner is trimmed, step 1).
- Step 6: rounded test uses a 200 × 200 square with radius 15 (corners within 1.5 px, radius within 30 %, trim in (8, 16]); plus a `trimmedPiece` test. The existing-sample comparison was run with the CLI (scratchpad script), not in `test_multipatch`, whose older cases keep `detectCorners`; the tree test uses the full new pipeline.
- Results (CLI, before plan 007 → now; patches, min det J): `quad_filled` 1/26/18 patches unchanged (det J 23174 → 19612, 519 → 521, 723 → 732); `quad_outline` unchanged counts (25054 → 23264, 351 → 491, 555 → 785); `l_shape` unchanged counts (13202 → 13099, 320 → 315, 1053 → 1052); `pentagon` unchanged counts and det J except `-z 80` 4671 → 4962; `curved_region` 3 → 4 corners: 8 → 1, 32 → 30, 23 → 21 patches (det J 1091 → 25668, 337 → 253, 283 → 144). Tree: 22 / 446 / 133 patches at `-z 0/80/150`, min det J 4045 / 451 / 785, corner trim ≤ 2.6 px, run time 0.9 s.

## Risks
| Risk | Mitigation |
|---|---|
| Closed C2 fit rings or needs many control points near sharp pixel corners → false curvature peaks | Loose tolerance (2 px), `maxCtrl` scaled with perimeter; NMS at distance `L`; turning (integrated κ) is robust to ringing that cancels |
| Corner positions shift on existing samples, changing their layouts | Compare corners (count, positions within 2 px), patch counts and min det J of all `data/*.png` before/after; investigate every difference |
| Trimming at rounded tips deviates more than users expect (several px at r ≈ 12) | Report the deviation explicitly; open point whether to offer the smooth alternative later |
| Tree folds for a further reason once corners are fixed (e.g. notch geometry) | Analyse with the plot scripts; record here and ask, no scope creep |
| Fit cost on large loops (4253 points) | Measure; one closed fit is cheaper than the side fits already done |

## Verification / Tests
- [x] `ctest --test-dir build --output-on-failure` passes.
- [x] `./build/pixel2spline --patch -i data/weihnachtsbaum.png -o out` → min det J > 0; rounding deviation reported.
- [x] Same with `-z 150` → min det J > 0.
- [x] Existing samples (`quad_filled`, `quad_outline`, `l_shape`, `pentagon`, `curved_region`, with `-z 0/60/80`): same corner and patch counts, min det J > 0. Exception `curved_region` (4 instead of 3 corners), expected from step 0.
- [x] Visual check of the tree layout plot (corners at the kinks, no hooks).

## Open points
- Does `--corner-window` remain necessary afterwards, or can `angleWindow` also be derived from `L`?
- Smooth treatment of rounded tips (≥ 2 quads, no deviation) as a later alternative.
