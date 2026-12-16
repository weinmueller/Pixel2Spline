# 012 – Fewer singular vertices for larger blocks

**Status:** Draft

## Context
Plan 011 gives one patch per block of the base complex. On jagged outlines it gains nothing: after chord collapse about half of all layout vertices are singular (wal `-b 255 --smooth 14 -z 80`: 43 of 85 — 24 corners with valence ≠ 2, 2 boundary vertices of valence 4, 9 interior vertices of valence 3/5/6; tree z 40: 45 of 118). Separatrices from boundary singularities cut through regular-looking regions (4 × 4 quads in the whale body). Counts with `--coarsen blocks`: wal z 80 62, `plate_holes` z 40 18, tree z 40 97.

Goal: fewer blocks with the same accuracy (max error ≤ 1 px, min det J > 0) and conforming interfaces, by changing the layout's connectivity locally so that singular vertices vanish, cancel in pairs or line up (separatrices end in each other instead of crossing the region).

Non-goals: T-junctions, motorcycle graphs or other non-conforming layouts; changes to triangulation, matching or corner detection; global remeshing (field-guided, integer-grid maps).

## Steps
- [ ] 1. `src/blocks.{h,cpp}`, `src/main.cpp`: statistics of singular vertices by kind (interior valence, boundary valence, corner valence); the `layout` line reports them and the block count. Measure all samples as the baseline.
- [ ] 2. `src/quadops.{h,cpp}` (new): local, conforming layout operations on a `QuadLayout`: edge rotation (re-connects the two quads of an interior edge; changes the valence of 4 vertices by ±1), diagonal collapse (merges two opposite vertices of an interior quad: removes a 3-3 pair), doublet removal (interior vertex of valence 2), boundary vertex shift (move a non-pinned boundary vertex to the neighbouring edge's arc-length middle; keeps its connectivity). Each returns the new layout or rejects; corners and fold-repair vertices stay pinned.
- [ ] 3. Admissibility as in the chord collapse (plan 011 step 1): after re-smoothing all quads convex, no more quads below `minCollapseQuality`, steep-vertex rule, sagitta and edge-turn rules on changed boundary edges. Factor the checks of `collapseStrip` (`src/quadlayout.cpp`) into a shared function.
- [ ] 4. `src/quadops.cpp`: greedy optimization after chord collapse (`Coarsen::Blocks` only): apply the admissible operation that lowers the block count (`buildBlocks`) most, ties by fewer singular vertices, then by better worst quality; repeat until none helps or a round limit (`LayoutOptions::maxSingularOps`) is hit. Fold repair and block fold splitting (plan 011) keep working on the result.
- [ ] 5. Tests: new `test_quadops` (each operation on small hand-built layouts: valences change as expected, layout stays conforming and convex, pinned vertices are kept, inadmissible operations are rejected); `test_blocks` (a 3-5 pair inside a grid: fewer blocks after optimization); `test_multipatch` (all samples with `blocks` valid, conforming, fitted, never more patches than in plan 011).
- [ ] 6. `.claude/knowledges/region-to-patch.md`: operations, objective, measured singular vertices and block counts.

## Risks
| Risk | Mitigation |
|---|---|
| Operations lower quad quality, patches fold | Same admissibility as chord collapse; block fold splitting and quad fallback of plan 011 stay |
| Block count is a poor greedy objective (plateaus, local minima) | Tie-breaks by singular vertex count; measure; if stuck, allow a bounded number of neutral moves |
| Runtime: `buildBlocks` per candidate operation on the tree | Evaluate only operations near singular vertices; incremental block count if needed; budget below |
| Most singularities are detected corners (wal: 24), which no operation may remove | Measure first (step 1); weak corners may need a corner-detection change (open point) |
| Larger blocks with curved interior sides fold | Middle-chord split of plan 011 |

## Verification / Tests
- [ ] `ctest --test-dir build --output-on-failure` passes.
- [ ] All samples (`quad_filled`, `quad_outline`, `l_shape`, `pentagon`, `curved_region`, `weihnachtsbaum`, `annulus`, `plate_holes`, `l_shape_hole`, `wal -b 255 --smooth 14`) at z 0 / 40 / 80 with `--coarsen blocks`: min det J > 0, max error ≤ 1 px, interfaces conforming, no more patches than after plan 011.
- [ ] Patch counts with `blocks` (plan 011 in brackets): `wal -z 80` ≤ 40 (62), `plate_holes -z 40` ≤ 14 (18), `weihnachtsbaum -z 40` ≤ 80 (97).
- [ ] `weihnachtsbaum -z 40` whole run ≤ 5 s.
- [ ] Visual check of whale, tree and hole samples.

## Open points
- Targets are estimates; revise them after the baseline of step 1.
- May weak corners (small turning angle, valence 3) be dropped as block corners if the side fit across them stays within the tolerance? Assumed no (corner detection unchanged).
- Optimization only in `Coarsen::Blocks` (assumed), or also for `chords`?
