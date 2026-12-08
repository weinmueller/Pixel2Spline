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
- `--barrier`: `gsBarrierPatch` optimizes interior control points (see below). `computeTopology()` must run before; without topology the boundary is not fixed and the result folds.
- Quality: minimum Jacobian determinant on a 10 × 10 grid; ≤ 0 → warning.

## Multipatch layout (not 4 corners, or `--patch-size`)

Plan: `plans/003-triangulation-multipatch.md`. Files: `src/triangulate.*` (CDT wrapper), `src/quadlayout.*`, `buildMultiPatch` in `src/multipatch.cpp`.

1. **Boundary vertices**: corners; with `--patch-size h` each side split into `round(len/h)` equal arc-length pieces; pieces deviating from their chord by more than 0.2 × chord are halved recursively (curved sides).
2. **Steiner points** (only with `h > 0`): grid of spacing `h` inside the loop, at least `0.6 h` from it.
3. **Triangulation**: constrained Delaunay (vendored CDT 2.1.0, `external/CDT/`), outer triangles erased. G+Smo has no usable alternative (`gsSurfMeshTopology::triangulate` fans faces; `gsPlanarDomain::toMesh` is a partly disabled scan-line mesher).
4. **Pairing**: greedy by quad quality (worst corner angle deviation from 90°; non-convex quads rejected).
5. **Conforming split**: all edges of unpaired triangles are marked; marks propagate to the opposite edge of every quad until stable. Triangle → 3 quads (centroid + edge midpoints), quad → 2 or 4 quads. Boundary midpoints lie on the loop (half arc length).
6. **Smoothing**: Jacobi-Laplace on interior vertices; an iteration that makes any quad's area ≤ 0 is reverted.
7. **Curves**: edges opposite in a quad form classes (union-find); one knot vector per class = merge of the adaptive fits of its boundary edges, made **symmetric** (mirrored breakpoints), so reversing an edge keeps its knot vector. Boundary edges are refitted on it with fixed ends, interior edges are straight lines (control points at Greville abscissae).
8. **Patches**: one `gsCoonsPatch` per quad (west `v0→v3`, east `v1→v2`, south `v0→v1`, north `v3→v2`); shared edges use the same curve, so neighbours conform exactly.

Pentagon, no patch size: 3 triangles, 1 pair → 5 quads. With a patch size close to the region size, the pentagon gets 5 quads around the centre.

## Barrier optimization

`gsBarrierPatch<2>(mp, true)` (patch-wise, interfaces fixed). The global mode (`false`, free interfaces) mismatches interfaces between differently oriented sides (e.g. `east ↔ south`) in G+Smo (also in `as_parameterization_example --free`): two unit squares drop from det J = 1 to 0.28, real layouts diverge (det J ≈ −1e21).

## Limitations

- Simply connected regions with ≥ 3 corners; smooth regions without corners are rejected.
- Straight interior edges next to concave curved boundary edges can fold a patch (e.g. `curved_region.png` with `--patch-size 80`); patch-wise barrier cannot fix it because interfaces stay fixed.
- Leftover triangles cascade splits through quad strips: more patches than necessary.
- Fill/outline detection uses fixed thresholds.
