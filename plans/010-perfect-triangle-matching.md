# 010 – Perfect triangle matching (Blossom-Quad) for fewer patches

**Status:** Draft

## Context
The layout pairs triangles greedily by quad quality (`src/quadlayout.cpp`, step 2). Every unpaired triangle is split into 3 quads and its edge splits propagate through quad strips, so most patches come from leftovers: whale (plan 009 prototype, σ 14, `-z 80`) 110 triangles, 45 pairs → 191 quads; `plate_holes -z 40` 44 → 69; `weihnachtsbaum -z 40` 907 → 1839. Plan 003 named maximum-weight matching ("Blossom-Quad", Remacle et al. 2012) as the intended method and listed it as an open point.

Goal: pair the triangles by a maximum-cardinality, maximum-quality matching on the dual graph, so a layout has about triangles / 2 quads and splits only where no perfect matching exists.

Non-goals: quad strip (chord) removal after pairing (possible follow-up); changing triangulation, Steiner spacing or the fold repair; Blossom V (research-only licence).

## Steps
- [ ] 1. `src/matching.{h,cpp}`: `maxWeightMatching(n, edges (u, v, w), maxCardinality)` → mate per vertex; port of Van Rantwijk's `mwmatching` (public domain, O(n³)); source and licence noted in the header.
- [ ] 2. `src/quadlayout.cpp`: dual graph of the triangulation; edge weight = `quadQuality` of the pair; pairs with quality ≤ 0 or two boundary edges at a steep vertex (plan 005) are left out. Pairs from the matching replace the greedy ones; unmatched triangles keep the existing conforming split.
- [ ] 3. `src/quadlayout.cpp`: parity: an odd triangle count cannot match perfectly; then add a boundary vertex at the arc-length middle of the longest boundary edge and retriangulate (once per attempt).
- [ ] 4. `src/quadlayout.h`, `src/main.cpp`: `LayoutOptions::pairing` (`Matching` default, `Greedy` kept for comparison), CLI `--pairing matching|greedy`; report unmatched triangles in the `layout` line.
- [ ] 5. Tests: `test_matching` (small graphs against brute force: cardinality and weight; odd cycle with blossom); `test_quadlayout` (pentagon, L-shape, holes: number of quads, no unmatched triangles where a perfect matching exists, layouts still conforming); `test_multipatch` (all samples z 0 / 40 / 80 valid; update count expectations that change).
- [ ] 6. `.claude/knowledges/region-to-patch.md`: pairing section, parity fix, measured patch counts before / after.

## Risks
| Risk | Mitigation |
|---|---|
| Matched quads are worse than greedy ones (cardinality first) → low min det J or folds | Weight by quality; leave out pairs with quality ≤ 0; fold repair (plan 006) stays; compare min det J of all samples before / after, `--pairing greedy` as fallback |
| No perfect matching (boundary triangles with forbidden pairs) | Leftovers use the existing split; report their number; measure on all samples |
| O(n³) too slow for large layouts (tree at small `-z`: thousands of triangles) | Measure on `weihnachtsbaum -z 20`; if > 2 s, match per connected component or fall back to greedy above a size limit |
| Parity vertex lands on a steep or trimmed spot | Longest boundary edge, middle by arc length; existing steep-vertex rule and retry apply |
| Porting errors in the blossom code | Brute-force comparison on random small graphs in `test_matching` |

## Verification / Tests
- [ ] `ctest --test-dir build --output-on-failure` passes.
- [ ] All samples (`quad_filled`, `quad_outline`, `l_shape`, `pentagon`, `curved_region`, `weihnachtsbaum`, `annulus`, `plate_holes`, `l_shape_hole`) at z 0 / 40 / 80: min det J > 0, max error ≤ 1 px.
- [ ] Patch counts drop: `plate_holes -z 40` ≤ 30 (was 69), `weihnachtsbaum -z 40` ≤ 700 (was 1839); whale after plan 009 ≤ 80 (was 191).
- [ ] `weihnachtsbaum -z 40` layout time ≤ 2 s.
- [ ] Visual check of the whale and the hole samples.

## Open points
- Matching as default, or opt-in via `--pairing` first? Assumed default (greedy kept as option).
- Follow-up: quad strip removal in regular regions (whale body) for further reduction.
