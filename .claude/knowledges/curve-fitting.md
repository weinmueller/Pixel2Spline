# Curve fitting: image → B-spline

Background for `src/`. Plan: `plans/001-curve-fitting-example.md`.

## Pipeline

| Step | File | Method |
|---|---|---|
| Load | `src/image.cpp` | `stb_image` (grey + alpha); pixel is curve if `grey < threshold` and opaque |
| Skeleton | `src/skeleton.cpp` | see below |
| Trace | `src/trace.cpp` | walk neighbour to neighbour, 4-neighbours first |
| Fit | `src/fit.cpp` | adaptive least squares with `gsCurveFitting` |

## Skeleton

1. Keep the largest 8-connected component (removes specks).
2. Fill enclosed holes (4-connected background) up to `spur²` pixels. Rasterized/scanned strokes contain pinholes; each one would become a loop in the skeleton.
3. Zhang–Suen thinning.
4. Remove redundant pixels: a pixel with ≥ 2 neighbours whose neighbours stay 8-connected without it (staircase corners). Afterwards every inner pixel has exactly 2 neighbours.
5. Prune spurs: branches from an endpoint to a junction with ≤ `spur` pixels. Repeat 4–5 until stable.

Topology after cleanup: 2 endpoints → open curve; 0 endpoints → closed; a pixel with > 2 neighbours → error (branching is not supported).

## Coordinates

Pixel centres, `x + 0.5`, `y = height − row − 0.5` (y up, image not mirrored). `--normalize` divides by `max(width, height)`.

## Fit

- Parameters: chord length in [0,1]; closed curves include the closing chord, so the last parameter is < 1.
- Knots from breakpoints `0 = b_0 < … < b_m = 1`:
  - open: clamped, `p+1`-fold end knots.
  - closed: periodic ghost knots `b_{m-i} − 1` and `1 + b_i`. `gsCurveFitting(..., closed=true)` then wraps the basis indices mod `m`, which gives `m` free control points and a C^(p−1) seam.
- Per refinement level: fit, then `paramIter` rounds of Newton projection of each point onto the curve (step kept only if the distance decreases) and refit.
- Error: distance of each point to the curve at its (projected) parameter ≈ closest-point distance.
- Refinement: spans with max error > `tol` and ≥ `2(p+1)` points get their midpoint inserted, worst first, within the `--max-ctrl` budget. Stops when no span qualifies.
- Closed result is clamped for output: insert knots 0 and 1 `p` times each, drop `p` ghost knots and control points on both sides, set last control point = first.

`gsFitting` is not used: `gsCurveFitting` covers open and closed curves with the same interface.

## Tolerance

The skeleton is quantized to pixel centres; its noise is about ±0.5–0.7 px. With `tol < 1` refinement mostly fits this noise (many control points, little visual gain). Default `tol = 1`.

## Limitations

- One simple curve per image; T/X junctions abort.
- Thinning shortens open ends by about half the stroke width.
- Very thick strokes (> 2·`spur`) can leave spurs longer than `spur`; raise `--spur`.
- Strokes touching themselves or the image border can merge into one blob.
