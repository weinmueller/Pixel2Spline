# 006 – Holes: multiply connected regions in `--patch`

**Status:** Done

Revised 2026-12-10 after plans 007/008; user decisions: auto mode by stroke width, `--min-hole` default 0.5 % / 10 px.

## Context
`--patch` handles only simply connected regions: `extractBoundary` traces the outer contour, and holes are ignored (`.claude/knowledges/region-to-patch.md`, Boundary). Worse, auto mode classifies a filled region with a large hole as **outline** (enclosed white area ≥ 20 % of black area), so a thick ring becomes its own centreline.

Goal: a filled black region with holes (white components not touching the image border) gives a conforming multipatch whose inner boundaries follow the holes.

Approach: the region is a list of closed loops, **region on the left of every loop** (outer CCW, holes CW). With that convention `boundaryAngle`, inward normals and sagitta refinement work unchanged per loop. Every place that uses "the loop" switches to (loop id, loop index):
- Boundary: trace every hole contour (Moore tracing of the white component's border pixels in the black region), drop holes below a minimum area.
- Triangulation: hole loops become constrained edges; CDT removes outer triangles **and holes** (`eraseOuterTrianglesAndHoles`).
- Corners: `detectCornersOnSpline` per loop (plan 008); trims keyed by (loop, index). A round hole simply has no corners.
- Layout: boundary vertices per loop; a loop with < 3 corners (typical for round holes) starts from 3 points equally spaced by arc length, then sagitta and edge-turn refinement as usual. This also lifts the "≥ 3 corners" limit of the outer loop.
- Multipatch: boundary edges fitted to the piece of their own loop; holes appear as free boundaries in the G+Smo topology automatically.

Non-goals: holes in **outline** mode (several nested strokes); holes touching each other or the outer contour in a single pixel (non-manifold); the single Coons patch path (4 corners, no `-z`) for regions with holes (they always go through the layout); fewer patches.

## Steps
- [x] 1. `src/boundary.{h,cpp}`: `Boundary::holes` (`std::vector<Polyline>`, clockwise, y up); trace the border of each enclosed white component with at least `minHoleArea` pixels (default 0.5 % of black area, at least 10 px); smaller holes are filled. Auto mode: outline only if the black component is **thin relative to what it encloses** (mean stroke width = black area / skeleton length, divided by √(largest enclosed white area), below a threshold chosen from the samples: `quad_outline` ≈ 6 / 105, `weihnachtsbaum` ≈ 20 / 900 must stay outline; a ring with 40 px wall around a 120 px hole, ≈ 40 / 106, must become fill) **and** encloses a large white area; otherwise fill with holes. An absolute width threshold fails: the tree's stroke is ≈ 20 px.
- [x] 2. `src/triangulate.{h,cpp}`: `triangulateRegion(outer, holes, steiner)`; holes as constrained edges, `eraseOuterTrianglesAndHoles`. Keep `triangulatePolygon` as a wrapper.
- [x] 3. `src/quadlayout.{h,cpp}`: input `std::vector<Polyline> loops` (+ corners per loop); `edgeTurn`, `boundaryAngle` per loop; `LayoutVertex::loop` next to `loopIndex`; `QuadLayout::boundary` per loop; `isBoundaryEdge`, boundary split (step 4), steep vertex rule, inward points and Steiner point filter (`inside outer && outside all holes`, distance to all loops) per loop. Loops with < 3 corners: 3 arc-length-equidistant start points.
- [x] 4. `src/multipatch.{h,cpp}`: `buildMultiPatch(loops, layout, opt)`; boundary edge data via `loopPiece` of the edge's loop; `PatchOptions::trim` keyed by (loop, index).
- [x] 5. `src/main.cpp`: corners per loop; pass holes; single-patch path only without holes; report `N holes`; CLI `--min-hole` (pixels).
- [x] 6. `data/`: `annulus.png` (round ring, no corners on either loop), `plate_holes.png` (rectangle with one round and one square hole), `l_shape_hole.png`.
- [x] 7. Tests: `test_boundary` (hole count, orientation, small hole dropped, ring detected as fill), `test_triangulate` (no triangle inside a hole, area = outer − holes), `test_quadlayout` (every hole edge is a boundary edge of exactly one quad), `test_multipatch` (new images: min det J > 0, max boundary error ≤ tol, number of free boundaries in topology = boundary edges).
- [x] 8. `.claude/knowledges/region-to-patch.md`: loop convention, hole extraction, new auto-mode criterion; update Limitations.

### Deviations
- Step 1: threshold 0.15 on (black area / skeleton pixels) / √(largest enclosed white area), applied when that area is ≥ 20 % of the black area. Measured: `closed_curve` 0.030, `quad_outline` 0.036, `weihnachtsbaum` 0.029, 6 px ring 0.040 (outline); 40 px ring 0.42, plate with holes 0.72 (fill). The former "ambiguous" error (enclosed ratio 2–20 %) is gone: such regions are fills with holes. Small holes are not traced rather than filled in the image; a forced `--region fill` on an outline drawing now yields its interior as a hole. `extractBoundary` takes `minHoleArea` (negative: auto).
- Step 2: holes are inserted loop by loop, so an intersection error names the hole; hole orientation does not matter to CDT. `test_triangulate` part of step 7 done with it.
- Steps 3 and 4 together (the layout API change breaks `multipatch` otherwise). `QuadLayout::boundary` is one vertex list per loop; new `isForwardBoundaryEdge`. Single-loop overloads of `buildQuadLayout` and `buildMultiPatch` kept. Loops with 2 corners get the midpoint of the longer arc as third start vertex; 0 or 1 corner: thirds of the arc length from the corner (or index 0). `test_quadlayout` part of step 7 done (square and round hole, z 0 / 40; the former "< 3 corners throws" test now expects a valid layout). Samples unchanged (patch counts, errors, min det J for z 0 / 40 / 80).
- Step 5: corners are detected on every loop with the same options; the corner window stays derived from the outer loop.
- Corner detection (plan 008) changed, approved 2026-12-13: round holes of radius below about 60 px turned more than 30 degrees over L and got spurious corners. A corner now needs the turning over L minus the turning of the less curved flanking window of length L (same sign) above the angle, so constant curvature never gives a corner. All earlier samples keep their corners and results.
- Folded patches after step 6 (`plate_holes` z 0, `l_shape_hole` z 0 and z 80): the layout uses chords, the patches the curved boundary; hole arcs bulge into thin quads. Added (not in the original steps): Laplace smoothing keeps quads convex instead of area > 0; `buildRepairedMultiPatch` halves the boundary edges of folded patches and rebuilds (≤ 5 rounds, best result kept, edges < 8 points not split: splitting them made degenerate edges that crashed `gsCoonsPatch`); for holes at `-z 0` still folded, the layout is rebuilt with the largest hole's equivalent diameter as patch size (`plate_holes` z 0 → 82 px). `buildQuadLayout` takes optional extra boundary vertices for this. A polygon-level validity test (simple + convex with curved edges) was tried first: it caught 6 of 9 folds with 2 false alarms, dropped.
- Step 7 `test_multipatch`: the three hole images at z 0 / 40 / 80 through the main pipeline (`imageToPatches` now handles holes and uses the repair).

## Risks
| Risk | Mitigation |
|---|---|
| Thin bridge between a hole and the outer contour (or two holes) → triangles/quads squeezed, poor det J | Steiner points keep 0.6 h distance from all loops; test with `plate_holes` at several `-z`; report min det J |
| New auto-mode criterion changes the mode for existing samples | Measure stroke widths of all samples first; test that all existing `data/*.png` (incl. `weihnachtsbaum`) keep their mode |
| Round hole with only 3 start vertices and `-z 0` gives very few, badly shaped patches | Sagitta refinement adds vertices; if min det J ≤ 0 on `annulus`, use a minimum of 4 or derive count from `patchSize` |
| 8-connected black / 4-connected white touching diagonally → contour visits a pixel twice | Black is already 8-connected; trace holes in the 4-connected white component and verify loops are simple (CDT throws on intersections, message names the hole) |
| Refactor of the single-loop code breaks existing layouts | Existing tests must pass unchanged; compare patch counts and min scaled J of all samples before/after |

## Verification / Tests
- [x] `ctest --test-dir build --output-on-failure` passes, existing expectations unchanged.
- [x] `./build/pixel2spline --patch -i data/annulus.png -o out` → reports 2 loops / 1 hole, min det J > 0.
- [x] `./build/pixel2spline --patch -i data/plate_holes.png -z 40 -o out` → 2 holes, min det J > 0, max error ≤ tol.
- [x] Existing samples (`quad_filled`, `quad_outline`, `l_shape`, `pentagon`, `curved_region`, `weihnachtsbaum`, with and without `-z`) give the same patch counts and min det J as after plan 008.
- [x] Visual check of the XML output in ParaView/`gsView` for the new images.

## Open points
- `l_shape_hole` at `-z 0` is valid but poorly shaped (repair adds hole vertices, slivers fan out from the outer corner); with `-z 40`/`80` it is regular. Option: always use the automatic patch size for holes at `-z 0`.
- Stroke-width threshold 0.15 (step 1); a thick outline drawing could be mistaken for a filled ring (`--region outline` forces it).
