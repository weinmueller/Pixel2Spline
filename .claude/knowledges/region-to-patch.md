# Region to patch: image → B-spline patch

Background for `pixel2spline --patch`. Plan: `plans/002-pipeline-modules.md`. Curve fitting basics: `curve-fitting.md`.

## Pipeline

| Step | File | Method |
|---|---|---|
| Boundary | `src/boundary.cpp` | single region → closed counter-clockwise polyline |
| Corners | `src/boundary.cpp` | turning angle with non-maximum suppression |
| Sides | `src/fit.cpp` | adaptive fit with fixed ends, refit on shared knot vector |
| Patch | `src/multipatch.cpp` | `gsCoonsPatch`, optionally `gsBarrierPatch` |

## Boundary

- Keep the largest 8-connected black component. A second component larger than 20 % of it → error (ambiguous region).
- Input mode by the largest enclosed white area (4-connected, not touching the image border) relative to the black area `r`:
  - `r ≥ 0.2` → **outline**: skeleton + trace (`curve-fitting.md`); the boundary is the stroke's centreline and must be closed.
  - `r < 0.02` → **filled**: Moore neighbour tracing of the outer contour (pixel centres), Jacob's stopping criterion. Holes are ignored.
  - otherwise → error; `--region fill|outline` forces the mode.
- Orientation is made counter-clockwise (shoelace area > 0, y up).
- The filled contour runs through boundary pixel centres, so the region shrinks by half a pixel.

## Corners

- Turning angle at point `i`: angle between `p_i − p_{i−w}` and `p_{i+w} − p_i`, window `w = --corner-window` (default 8 points).
- Candidates above `--corner-angle` (default 30°); greedy non-maximum suppression: strongest first, at least `w` points apart.
- Smooth parts of the sample images turn < 25°; corners of curved quadrilaterals only 40–60°, hence the low default. Tight curves may give false corners.

## Sides and knot vectors

- Corners `c0..c3` counter-clockwise; piece `i` runs from `c_i` to `c_{i+1}`.
- Parametric orientation: south `c0→c1`, east `c1→c2`, north `c3→c2`, west `c0→c3` (north and west reversed). So origin and furthest corner agree for `gsCoonsPatch` and no flips are needed.
- Open sides interpolate their end points: least squares for the interior control points only. Corners therefore coincide exactly.
- `gsCoonsPatch` uses one side's knot vector per direction and only warns on a mismatch. Opposite sides are fitted adaptively, their breakpoints merged (gaps < 1e-3 collapsed), then both refitted on the merged knot vector.

## Patch

- `gsCoonsPatch` expects the boundary multipatch in the order west, east, south, north.
- `--barrier`: `gsBarrierPatch<2>(mp, false)` optimizes interior control points. `computeTopology()` must run before; without topology the boundary is not fixed and the result folds.
- Quality: minimum Jacobian determinant on a 10 × 10 grid; ≤ 0 → warning.

## Limitations

- Exactly four corners, simply connected regions; decomposition: plan 003.
- Fill/outline detection uses fixed thresholds.
