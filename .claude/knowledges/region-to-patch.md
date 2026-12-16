# Region to patch: image → B-spline patch

Background for `pixel2spline --patch`. Plan: `plans/002-pipeline-modules.md`. Curve fitting basics: `curve-fitting.md`.

## Pipeline

| Step | File | Method |
|---|---|---|
| Smoothing (optional) | `src/image.cpp` | Gaussian blur of the mask, threshold 0.5 |
| Boundary | `src/boundary.cpp` | single region → closed loops: outer counter-clockwise, holes clockwise |
| Corners | `src/boundary.cpp` | turning angle with non-maximum suppression |
| Sides | `src/fit.cpp` | adaptive fit with fixed ends, refit on shared knot vector |
| Patch | `src/multipatch.cpp` | `gsCoonsPatch`, optionally `gsBarrierPatch` |

## Preprocessing: mask smoothing

Plan 009, `--smooth σ` (pixels, default 0 = off; both modes): separable Gaussian blur of the 0/1 mask (radius 3σ, outside = background), keep values ≥ 0.5.

- **When**: pixel art and other staircase boundaries. Without it a region that touches itself diagonally in one pixel, or a one-pixel-wide part, makes the filled contour visit a pixel twice; tracing then stops with "touches itself … try --smooth". Staircases also give many corners and folded patches.
- **Effect of σ**: features narrower than ≈ 2σ vanish, diagonal single-pixel contacts open or merge, notches narrower than ≈ 2σ close, convex corners round with radius ≈ σ. Choose σ about half the art-pixel size or more. `wal.png` (art pixels ≈ 24 px, `-b 255` for the non-white mask): σ 10 keeps the tail notch but leaves a wavy boundary (min det J 41 in the prototype); σ 14 with `-z 80` gives 194 patches, min det J 14, max error 0.7 px.
- Cost O(pixels · σ): σ 14 takes 0.17 s on `wal.png` (980²), 0.42 s on `weihnachtsbaum.png` (1588²).

## Boundary

- Keep the largest 8-connected black component. A second component larger than 20 % of it → error (ambiguous region).
- Input mode (plan 006) from the largest enclosed white area `A` (4-connected, not touching the image border): **outline** if `A ≥ 0.2 ×` black area and the mean stroke width (black area / skeleton pixels) is below `0.15 √A`; otherwise **filled**. Measured: outline drawings 0.029–0.040 (`quad_outline`, `closed_curve`, `weihnachtsbaum`, 6 px ring), filled rings and plates 0.42–0.72. An absolute width fails (the tree's stroke is ≈ 20 px). `--region fill|outline` forces the mode.
  - **outline**: skeleton + trace (`curve-fitting.md`); the boundary is the stroke's centreline and must be closed; no holes.
  - **filled**: Moore neighbour tracing (pixel centres, Jacob's stopping criterion) of the outer contour and of the inner contour around every enclosed white component of at least `--min-hole` pixels (default 0.5 % of the black area, ≥ 10). A hole contour starts at the black pixel above the hole's first pixel, backtrack into the hole.
- **Loop convention**: the region lies left of every loop (y up): outer counter-clockwise, holes clockwise. `boundaryAngle`, inward normals and sagitta refinement then work unchanged on holes; every vertex of a round hole is reflex (> 180°).
- The filled contour runs through boundary pixel centres, so the region shrinks by half a pixel (holes grow by half a pixel).

## Corners

Plan 008 (`detectCornersOnSpline`, `src/boundary.cpp`); the pixel-window method `detectCorners` is kept for tests and comparison.

1. **Smooth fit**: closed B-spline of the loop, tolerance `--corner-fit-tol` (2 px).
2. **Turning** over arc length `L = --corner-scale` (32 px): tangent angle difference across `[s − L/2, s + L/2]` on a 0.5 px grid, minus the turning of the less curved flanking window of length `L` (if of the same sign; plan 006). Candidates: local maxima of this excess above `--corner-angle` (30°); greedy non-maximum suppression, at least `L` apart. Concave corners have negative turning. Without the flank term every circle of radius < 1.9 `L` (round holes) got corners.
3. **Rounding zone**: around the curvature maximum (same sign), where |κ| > ¼ max, at most `L/2` per side. The corner is the zone's middle, mapped to the loop point with least offset along the tangent (the nearest loop point would sit beside a cut corner). Nudging the corner to the largest pixel-scale turning was tried and dropped: at concave stroke corners the skeleton has a ≈ 3 px bulge, and the nudged corner left a hook that crossed the interior edge.
4. **Trim**: boundary data within the zone (`Corner::trim`, arc length) next to a corner is replaced by points on the chord from the corner to the first kept point (`trimmedPiece`), so the side fits run straight into the corner: a real kink. Dropping the points instead left the fit free there and short edges curled. Reported as `corner trim` (max distance of the original data to the curves; 2.5 px on `weihnachtsbaum.png`).

Scale: `L` from a scale measurement over all samples (plan 008): corner counts are stable for `L` = 22–45 px on every image, an absolute range; there is none relative to perimeter. Constant curvature gives no corner at any radius (flank term); a curve whose curvature changes still can.

`--corner-window` (default automatic, `max(8, round(n / 130))`, plan 007) remains only for boundary angles and edge turns in the layout.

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

Plans: `plans/003-triangulation-multipatch.md`, `plans/005-boundary-vertex-valence.md`, `plans/006-holes.md`, `plans/010-perfect-triangle-matching.md`, `plans/011-coarse-patch-layouts.md`. Files: `src/triangulate.*` (CDT wrapper), `src/matching.*`, `src/quadlayout.*`, `src/blocks.*`, `buildMultiPatch`, `buildBlockMultiPatch` and `buildRepairedMultiPatch` in `src/multipatch.cpp`. Every step works per loop (`LayoutVertex::loop`, `QuadLayout::boundary` per loop); a region with holes always uses the layout, never the single patch.

1. **Boundary vertices**: corners (a loop with < 3 corners is completed to 3 start vertices: thirds of the arc length, or the midpoint of the longer arc for 2 corners); with `--patch-size h` each side split into `round(len/h)` equal arc-length pieces; pieces deviating from their chord by more than 0.2 × chord, or whose end tangents (chords over `w` points into the piece) differ by more than `--max-edge-turn` (90°, catches hooks the sagitta misses), are halved recursively.
2. **Steiner points** (only with `h > 0`): grid of spacing `h` inside the outer loop and outside all holes, at least `0.6 h` from every loop.
3. **Triangulation**: constrained Delaunay (vendored CDT 2.1.0, `external/CDT/`), hole polygons inserted loop by loop (an intersection error names the hole), outer and hole triangles erased. G+Smo has no usable alternative (`gsSurfMeshTopology::triangulate` fans faces; `gsPlanarDomain::toMesh` is a partly disabled scan-line mesher).
4. **Pairing** (`--pairing`, see below): candidate quads are adjacent triangle pairs with quad quality > 0 (worst corner angle deviation from 90°; non-convex quads rejected), except quads whose two boundary edges meet at a steep boundary vertex (see below).
5. **Conforming split**: each unpaired triangle gets one split interior edge (→ 1 quad `a, m, b, c`; the 180° at `m` disappears in smoothing, which pulls `m` towards its neighbours `a`, `b` and the next chord vertex, away from `c`) or three (→ 3 quads around the centroid). Splits propagate to the opposite edge of every quad (a chord) until stable; a triangle hit on two edges gets the third as well. Quad → 2 or 4 quads. The chord per triangle is chosen to minimize the quad count: greedy (chords between two triangles first, or by split quads per triangle; the better one), then single changes while the count drops. Boundary midpoints lie on the loop (half arc length).
6. **Smoothing**: Jacobi-Laplace on interior vertices; an iteration that makes any quad non-convex is reverted (area > 0 was not enough: a non-convex straight quad folds).
7. **Curves**: edges opposite in a quad form classes (union-find); one knot vector per class = merge of the adaptive fits of its boundary edges, made **symmetric** (mirrored breakpoints), so reversing an edge keeps its knot vector. Boundary edges are refitted on it with fixed ends (a piece with fewer than 4 × coefficients points, or fewer than 4 per smallest span, is first resampled by arc length: otherwise the system is rank deficient and the QR solve returns wild control points, plan 007), interior edges are straight lines (control points at Greville abscissae). Merging and symmetrizing can miss the tolerance on a boundary edge (tree z0 with 11 patches: 1.06 px); then its class is fitted again with 0.7 × the tolerance, up to 5 rounds (plan 010).
8. **Patches**: one `gsCoonsPatch` per quad (west `v0→v3`, east `v1→v2`, south `v0→v1`, north `v3→v2`); shared edges use the same curve, so neighbours conform exactly.
9. **Fold repair** (`buildRepairedMultiPatch`, plan 006): the layout uses straight chords, the patches the curved boundary. On a concave boundary (holes) the arc bulges into the quad; a thin quad there folds. Every boundary edge (≥ 8 loop points) of a folded patch is halved and the layout rebuilt, up to 5 rounds; the best result is kept. If patches stay folded in a region with holes and `--patch-size` is 0 (slivers between holes and outer loop without Steiner points), the layout is rebuilt with the largest hole's equivalent diameter as patch size, reported in the `layout` line.

**Steep boundary vertices** (plan 005): the true corner angle of a quad at a boundary vertex whose two quad edges are both boundary edges is the loop's interior angle there (`boundaryAngle`, chords over `--corner-window` points), not the chord angle used by the quality. Smooth boundary points have ≈ 180° (concave: > 180°), so a single quad there has det J ≈ 0 or < 0 at that patch corner, fixed by the boundary: no barrier mode can repair it. Rule: a non-corner boundary vertex with angle > `--max-boundary-angle` (150°), or a detected corner with angle > 180°, lies in ≥ 2 quads (a corner below 180° may be a single-quad corner by choice). Ensured by the pairing rejection and, only where a vertex still ends in one quad (ear tip of the triangulation), by one inward Steiner point (0.5 × shorter adjacent boundary edge along the inward normal of the windowed tangent; skipped unless inside loop and chord polygon and away from both and from other inward points) and a retry; still failing → error. Unaffected layouts stay identical.

**Pairing by matching** (plan 010, default `--pairing matching`): maximum-cardinality matching of maximum total quality on the dual graph (port of van Rantwijk's `mwmatching`, Edmonds' blossom algorithm, O(n³); weights `1 + round(10⁶ · quality)`, doubled internally so the dual updates stay integer). 4000 triangles take 0.26 s. Additions:
- **Parity**: triangles = boundary vertices + 2 · interior vertices + 2 · holes − 2, so an odd number of boundary vertices gets one more at the arc-length middle of the longest boundary edge (pentagon: 6 boundary vertices, 4 triangles → 2 quads).
- **Refinement**: the unpaired triangles mostly come from the steep-vertex rule, not from the graph (the full dual graph had a perfect matching on all samples): two triangles meeting at a smooth boundary vertex cannot form a quad, so the boundary subdivisions must fit together, e.g. a ring needs about as many vertices inside as outside. For each unpaired triangle with a boundary edge, one boundary edge is split: its own, or, if its apex lies on a boundary, the apex's neighbouring edge nearer to it (that side is too coarse). Then the layout is rebuilt, up to `LayoutOptions::refineRounds` (6) rounds, stopping after two rounds without improvement. Splitting its own edge rarely helps (CDT creates new fans); the apex rule solves rings (annulus z40: 34 → 18 quads, no triangle left).
- The greedy layout is a candidate too; the layout with the fewest quads wins.

Patch counts (z = `--patch-size`; greedy with 3-split before plan 010 / greedy with chord split / matching):

| Sample | z | before | greedy | matching |
|---|---|---|---|---|
| plate_holes | 40 | 69 | 36 | 31 |
| l_shape_hole | 0 | 34 | 43 | 14 |
| annulus | 40 | 45 | 34 | 18 |
| weihnachtsbaum | 40 | 1775 | 830 | 741 |
| weihnachtsbaum | 80 | 446 | 235 | 194 |
| wal (`-b 255 --smooth 14`) | 80 | 194 | 105 | 78 |

The tree keeps 66 of 908 triangles unpaired at z40 (non-convex or steep pairs at the jagged outline); their chords cause most of the remaining patches. Min det J rose on all samples (fewer thin split quads).

## Coarsening (plan 011, `--coarsen blocks|chords|none`)

- **Chord collapse** (`chords`, also first step of `blocks`): a chord (quad strip through opposite edges) is removed by merging the two ends of every edge it crosses. Admissible if the strip does not cross itself, two pinned boundary vertices (corners, fold-repair vertices) are not merged, every loop keeps ≥ 3 boundary vertices, merged boundary edges obey the sagitta / edge-turn rules, and after smoothing all quads are convex, no more quads fall below quality 0.3, and the steep-vertex rule holds. Greedy, longest chord first, until none is admissible.
- **Base complex** (`blocks`, `buildBlocks`): singular vertices are interior ones with valence ≠ 4 and boundary ones with valence ≠ 3 or a detected corner (a corner in 2 quads must stay a patch corner: the side fit cannot follow its kink, and a 270° corner in 3 quads must cut, else the block is L-shaped). Separatrices run from every singular vertex along each interior edge straight through regular interior vertices to the boundary or the next singular vertex. Blocks are the quad components between separatrix and boundary edges; a block is accepted if its quads form a k × l grid without seam and each side lies wholly on the boundary or wholly inside. Otherwise it is cut along the middle chord of the placed part (a ring without singular vertices: first cut gives a strip with a seam, second cut two blocks), and as a last resort its quads become blocks. Every block side then matches exactly one neighbour side: no T-junctions.
- **Block patches** (`buildBlockMultiPatch`): the per-quad construction with block sides (vertex chains) instead of edges; `buildMultiPatch` is the special case of 1 × 1 blocks. Interior sides of more than one edge are fitted to the chain of layout vertices (8 points per edge, fixed ends, tolerance as the boundary) and add their knots to the class. A folded block is cut along its middle chord (the cut runs on through neighbouring blocks) for up to 5 rounds. `buildRepairedMultiPatch` keeps the block result only if it is valid and within max(tolerance, quad error); else the quads.

Patch counts (all valid, max error ≤ 1 px; `none` = plan 010):

| Sample | z | none | chords | blocks |
|---|---|---|---|---|
| curved_region | 40 / 80 | 41 / 10 | 2 / 2 | 1 / 1 |
| annulus | 0 / 40 / 80 | 6 / 18 / 10 | 6 / 6 / 8 | 2 / 2 / 2 |
| plate_holes | 0 / 40 / 80 | 12 / 31 / 12 | 12 / 19 / 12 | 11 / 18 / 11 |
| l_shape_hole | 0 / 40 / 80 | 14 / 29 / 11 | 11 / 10 / 10 | 10 / 8 / 8 |
| weihnachtsbaum | 0 / 40 / 80 | 11 / 741 / 194 | 8 / 97 / 32 | 8 / 97 / 32 |
| wal (`-b 255 --smooth 14`) | 80 | 78 | 62 | 62 |

After chord collapse the layouts of jagged outlines are already coarse and dense in singular vertices (wal z80: 43 of 85 vertices, among them 24 corners with valence ≠ 2 and 9 interior vertices of valence 3, 5, 6; tree z40: 45 of 118), so the base complex cuts every quad; ignoring the corner rule would only give 54 on the whale. Blocks pay off on regular regions (rings, holes). Fewer patches there need fewer singular vertices (moving or pairing valence-3/5 vertices) or T-junctions.

## Barrier optimization

`gsBarrierPatch<2>(mp, true)` (patch-wise, interfaces fixed). Global mode (`false`, free interfaces), see plan 004:
- Default `ParamMethod` 0 is `PDEPatch` (the only method without the optional module `gsHLBFGS`). Its `needPDEH1` stage depends on the parametric orientation and breaks interfaces between differently oriented sides; real layouts diverge even without that stage. Reproducer and upstream issue: `upstream/gismo-barrier-free-interfaces/`.
- `ParamMethod` 3 (`BarrierPatch`, needs `gsHLBFGS`) works globally but lowers the worst cell (min scaled J) and is 5–10× slower; not used.

## Limitations

- Holes in outline mode (nested strokes) are not supported. Contours that touch themselves in a single pixel or run through one-pixel-wide parts are rejected (plan 009); `--smooth` resolves them only by changing the shape.
- Fold repair only splits boundary edges; a fold away from the boundary or in a region without holes at `--patch-size 0` is reported, not repaired.
- The fold in `curved_region.png --patch-size 80` (plan 003) was attributed to a straight interior edge next to a concave boundary edge; the real cause was a steep boundary vertex in a single quad (fixed in plan 005).
- Block merging gains nothing on jagged outlines (tree, whale): too many singular vertices after chord collapse (see Coarsening).
- Fill/outline detection uses fixed thresholds (`0.2`, `0.15`); a thick outline drawing may be taken for a filled ring (`--region outline`).
- Rounded corners are cut to a kink (plan 008): the boundary deviates there by up to a few pixels (`corner trim`). Treating a rounded tip as smooth (≥ 2 quads, no deviation) is not implemented.
