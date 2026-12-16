# 011 – Coarse patch layouts: chord collapse and block merging

**Status:** Done

## Context
After plan 010 every layout quad is one Coons patch. Leftover triangles still add one chord each, and regular regions (whale body, rings, the plate) stay finely subdivided: `weihnachtsbaum -z 40` 741 patches, `wal -b 255 --smooth 14 -z 80` 78, `plate_holes -z 40` 31, `annulus -z 40` 18 (plan 010 follow-ups).

Goal: as few patches as possible, with the same accuracy (max error ≤ 1 px, min det J > 0) and conforming interfaces (no T-junctions). Two parts in sequence:
- **A – chord collapse**: remove whole quad strips from the layout where quality and the boundary rules allow it (fewer quads).
- **B – block merging**: merge the quads into the blocks of the base complex (regions bounded by separatrices from irregular vertices); each block of k × l quads becomes one tensor-product patch.

Non-goals: T-junctions or non-conforming interfaces; changes to triangulation or matching; global quad remeshing (field-guided, integer-grid maps).

## Steps
Part A – chord collapse
- [x] 1. `src/quadlayout.cpp`: chords of the final layout (quad strips via opposite edges); collapsing a chord merges the two end vertices of every edge it crosses and removes its quads. Admissible only if: the chord does not cross itself; no detected corner is merged with another layout vertex; every loop keeps ≥ 3 boundary vertices; merged boundary edges still meet the sagitta and edge-turn rules (`maxSagitta`, `maxEdgeTurn`); after smoothing all quads are strictly convex with quality ≥ `LayoutOptions::minCollapseQuality`, and the steep-vertex rule (plan 005) still holds. Merged boundary vertices stay on their loop; interior vertices are re-smoothed.
- [x] 2. `src/quadlayout.cpp`: collapse greedily (most removed quads first, then best resulting quality); retry until no chord is admissible. `buildRepairedMultiPatch` (fold repair) keeps working on the collapsed layout.

Checkpoint: measure patch counts and min det J on all samples, report, and confirm part B before starting it.

### Deviations (part A)
- Corners may absorb interior vertices (the corner keeps its position); only merging two pinned boundary vertices is refused. Pinned: detected corners and the `extra` vertices of the fold repair, so a collapse never undoes a repair split.
- Quality rule: quads below `minCollapseQuality` (default 0.3) must not become more, and the worst quality must stay ≥ min(threshold, worst before); the layout before the collapse may already have such quads at the boundary. 0.1 and 0.2 gave folded trees, 0.4 and 0.5 fewer collapses.
- Greedy order: the first admissible chord, longest first; no tie-break by quality.
- Done early from step 5/6: `LayoutOptions::coarsen` (`Chords` default, `None`) with `--coarsen chords|none`; tests for collapse (square → 1 quad, L-shape keeps its 6 corners, extra vertices stay) and both modes in `test_multipatch`; layout tests that check the uncollapsed layout use `None`.
- `buildRepairedMultiPatch`: with holes and `patchSize` 0, a coarsened layout also tries the hole-diameter patch size and keeps the valid result with fewer patches (`plate_holes -z 0` gave 45 instead of 12: the collapsed layout no longer folded, so the 12-patch layout was not tried).

### Checkpoint results (part A, `--coarsen chords`; plan 010 in brackets)
All samples at z 0 / 40 / 80: min det J > 0, max error ≤ 1 px; ctest 7/7.

| Sample | z 0 | z 40 | z 80 |
|---|---|---|---|
| quad_filled, quad_outline | 1 (1) | 1 (35) | 1 (10) |
| l_shape | 2 (2) | 3 (27) | 3 (7) |
| pentagon | 2 (2) | 2 (23) | 2 (5) |
| curved_region | 1 (1) | 2 (41) | 2 (10) |
| weihnachtsbaum | 8 (11) | 97 (741) | 32 (194) |
| annulus | 6 (6) | 6 (18) | 8 (10) |
| plate_holes | 12 (12) | 19 (31) | 12 (12) |
| l_shape_hole | 11 (14) | 10 (29) | 10 (11) |
| wal (`-b 255 --smooth 14 -z 80`) | | | 62 (78) |

Tree z 40 whole run 1.33 s. Remaining limits: chords ending in two detected corners (wal: 32 corners, its body grid ends between corners of the wavy outline), the edge-turn rule (annulus: two 60° arcs merge to 120° > `maxEdgeTurn`).

Part B – block merging (approved 2026-12-16 with the assumptions of the open points: Coons block patches, `--patch-size` only sets the triangulation density, part B stays in this plan)
- [x] 3. `src/blocks.{h,cpp}`: base complex of a `QuadLayout`. Irregular vertices: interior valence ≠ 4; boundary valence ≠ 3, except detected corners whose valence matches their angle (≈ 90° → 2, ≈ 270° → 4). Separatrices start at every irregular vertex along each edge and continue straight through regular vertices until they reach the boundary or an irregular vertex. Separatrix and boundary edges split the quads into blocks; each block is a k × l grid with 4 sides (chains of layout edges). A block without 4 corners (closed strip, e.g. a ring without irregular vertices) is cut along one chord.
- [x] 4. `src/multipatch.{h,cpp}`: one patch per block. Block sides form classes of opposite sides (union-find, as for edges); boundary sides are fitted to the concatenated loop pieces, interior sides (separatrices) to the chain of smoothed layout vertices, both with fixed ends and one symmetric knot vector per class; Coons patch per block. A block whose patch folds is split along its middle chord (the split continues through the neighbouring blocks, keeping interfaces conforming) and rebuilt, up to 5 rounds.
- [x] 5. `src/quadlayout.h`, `src/main.cpp`: `LayoutOptions::coarsen` (`Blocks` default: A and B; `Chords`: A only; `None`: as after plan 010) and CLI `--coarsen blocks|chords|none`; `layout` line reports quads after collapse and blocks.
- [x] 6. Tests: `test_quadlayout` (grid with one leftover chord collapses; a collapse that would merge a corner or break the steep rule is refused; layouts stay conforming and convex); new `test_blocks` (structured k × l grid → 1 block; L-shape → 3 blocks; ring → ≥ 2 blocks; every block side shared with exactly one neighbour side or on the boundary); `test_multipatch` (all samples at z 0 / 40 / 80 valid and conforming with `Blocks`; counts with `None` unchanged).
- [x] 7. `.claude/knowledges/region-to-patch.md`: chord collapse, base complex, block patches, measured patch counts per mode.

### Deviations (part B)
- Step 3: every detected corner is singular, also a 270° corner in 3 quads (the planned exception would leave an L-shaped block; the L-shape needs those cuts for its 3 blocks). A non-grid component (overlap, seam, hole inside, side half on the boundary) is cut along the middle chord of its placed quads, repeatedly; if a cut brings nothing new, its quads become blocks of their own.
- Step 4: `buildMultiPatch` is now the special case of 1 × 1 blocks (one code path). `buildRepairedMultiPatch` repairs folds on the quads as before and then keeps the block patches only if they are valid and within max(tolerance, quad error).
- Step 6: `test_quadlayout` unchanged (collapse tests came with part A). `test_blocks`: 3 × 2 grid → 1 block, middle-chord seed → 2; L-shape → 3 blocks of 2 × 2; valence-3 interior vertex → 3; smooth ring → ≥ 2 blocks without seam; sides shared exactly once. `test_multipatch`: `Blocks` on all samples (no more patches than `Chords`), on the hole samples (annulus ≤ 4) and on the whale.

### Results (part B, `--coarsen blocks`; `chords` in brackets)
All samples at z 0 / 40 / 80 valid (min det J > 0), max error ≤ 1 px, conforming; ctest 8/8. Tree z 40 whole run 2.0 s.

| Sample | z 0 | z 40 | z 80 |
|---|---|---|---|
| quad_filled, quad_outline, l_shape, pentagon | as chords | as chords | as chords |
| curved_region | 1 (1) | 1 (2) | 1 (2) |
| weihnachtsbaum | 8 (8) | 97 (97) | 32 (32) |
| annulus | 2 (6) | 2 (6) | 2 (8) |
| plate_holes | 11 (12) | 18 (19) | 11 (12) |
| l_shape_hole | 10 (11) | 8 (10) | 8 (10) |
| wal (`-b 255 --smooth 14 -z 80`) | | | 62 (62) |

Tree and whale gain nothing: after chord collapse about half of all vertices are singular (wal: 43 of 85 — 24 corners with valence ≠ 2, 9 interior vertices of valence 3/5/6), so separatrices cut every quad. Without the corner rule the whale would only drop to 54. The targets for the whale (≤ 30) and `plate_holes` (≤ 16) are not reachable with a base complex alone.

## Risks
| Risk | Mitigation |
|---|---|
| Collapsed layouts have worse quads, more folds | Quality threshold, convexity and steep rule checked after re-smoothing; fold repair stays; `--coarsen none` as fallback |
| Longer boundary sides miss the fit tolerance | Sagitta / edge-turn rules on merged edges; class refit with tighter tolerance (plan 010) |
| Coons patch of a large, curved block folds (interior layout vertices are no longer interpolated) | Split folded blocks along their middle chord (step 4); if frequent, fit the block to its grid of layout vertices (tensor-product least squares) instead of Coons |
| Separatrices spiral or run long (many irregular vertices at the jagged tree outline) → tiny blocks, little gain | Measure on `weihnachtsbaum`; part A first reduces irregular vertices |
| Rings / holes without irregular vertices give closed strips | Cut along one chord (step 3); test with `annulus` |
| `--patch-size` loses its meaning (patches grow beyond it) | Open point; documented in the CLI help |

## Verification / Tests
- [x] `ctest --test-dir build --output-on-failure` passes.
- [x] All samples (`quad_filled`, `quad_outline`, `l_shape`, `pentagon`, `curved_region`, `weihnachtsbaum`, `annulus`, `plate_holes`, `l_shape_hole`, `wal -b 255 --smooth 14`) at z 0 / 40 / 80 with every `--coarsen` mode: min det J > 0, max error ≤ 1 px, interfaces conforming.
- [x] Patch counts with `blocks` (after plan 010 in brackets; targets revised 2026-12-16 with the user, see results): `wal -z 80` ≤ 62 (78; first ≤ 30), `plate_holes -z 40` ≤ 18 (31; first ≤ 16), `annulus -z 40` ≤ 4 (18), `weihnachtsbaum -z 40` ≤ 350 (741). Reached: 62, 18, 2, 97.
- [x] `weihnachtsbaum -z 40` whole run ≤ 3 s (2.0 s).
- [x] Visual check of whale, tree and hole samples (2026-12-16, chords vs blocks: no folds, boundaries on the contour; whale body has regular-looking 4 × 4 regions cut by separatrices from boundary singularities).

## Open points
- Target counts are estimates; the tree target (≤ 350) is already met after part A. Whale and `plate_holes` targets lowered to the reached counts (2026-12-16); fewer singular vertices follow in plan 012.
- Decided at the checkpoint (2026-12-16): `--patch-size` only sets the triangulation density; block patches by Coons; part B stays in this plan.
