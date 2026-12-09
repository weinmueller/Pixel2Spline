# 005 – No degenerate patch corners at smooth boundary vertices

**Status:** Done

Approved by the user on 2026-12-09.

## Context
Plan 004 found the real cause of the fold in `curved_region.png -z 80` (min det J −65, not repairable by any barrier mode): a **non-corner boundary vertex covered by a single quad**. Both quad edges at that vertex are boundary curves; their tangents meet at ≈ 180° (concave: > 180°), so det J at that patch corner is ≈ 0 or negative and fixed by the boundary.

Analysis of all sample layouts (scratchpad experiment):

| Layout | non-corner boundary vertices with 1 quad | min scaled J (Coons) |
|---|---|---|
| `curved_region -z 80` | 1 (61.5, 98.5) | −0.04 (folded) |
| `curved_region` | 1 (58.5, 139.5) | 0.15 |
| `quad_filled -z 80`, `l_shape`, `l_shape -z 60`, `pentagon` | 0 | 0.56–0.71 |

Causes in `src/quadlayout.cpp`:
- Step 2 (pairing) rates quads by `quadQuality` on straight chords; at a boundary vertex whose two quad edges are both boundary edges, the true corner angle is the tangent angle of the loop, not the chord angle.
- Step 1 (triangulation) can make a non-corner boundary vertex an ear tip (no interior edge); splitting that triangle into 3 quads again leaves one quad with two boundary edges there.

Goal: every boundary vertex whose interior tangent angle exceeds a threshold `maxBoundaryAngle` (default 150°; always true for smooth points) is covered by at least two quads; the folded sample becomes valid. Non-goals: fewer patches, free interfaces (plan 004, rejected), concave corners with > 2 quads, holes.

## Steps
- [x] 1. `src/quadlayout.{h,cpp}`: helper `boundaryAngle(loop, loopIndex, window)`: interior tangent angle of the loop at a vertex (same window as corner detection).
- [x] 2. `src/quadlayout.cpp` step 1: one inward Steiner point per boundary vertex with angle > `maxBoundaryAngle` (offset ≈ 0.5 × shorter adjacent boundary edge along the inward normal; skipped if outside the region or too close to another point), so the vertex gets an interior edge.
- [x] 3. `src/quadlayout.cpp` step 2: reject a pair whose quad has two boundary edges meeting at a vertex with angle > `maxBoundaryAngle`.
- [x] 4. `src/quadlayout.cpp`: final check: count quads per boundary vertex; throw a clear error if a vertex with angle > `maxBoundaryAngle` still has only one quad (no silent folds).
- [x] 5. `LayoutOptions::maxBoundaryAngle`; CLI option `--max-boundary-angle` in `src/main.cpp`.
- [x] 6. Tests in `test_quadlayout` (synthetic region with a smooth concave side: no such vertex with one quad) and `test_multipatch` (`curved_region.png` with patch size 0 and 80: min det J > 0).
- [x] 7. `.claude/knowledges/region-to-patch.md`: rule "angle > threshold → ≥ 2 quads"; correct the wrong fold diagnosis from plan 003 there.

## Deviations
- Step 2: inward Steiner points are added **lazily**: only at boundary vertices that ended in a single quad after an attempt (then the layout is rebuilt), and only where the vertex is convex in the boundary polygon (reflex vertices cannot be ear tips). Adding them at every steep vertex up front turned `quad_filled -z 80` from 18 into 49 patches (min scaled J 0.68 → 0.42) without need. The offset direction uses the neighbouring loop points; grid Steiner points closer than the offset are dropped.
- Step 4: the check runs after each attempt; an error is thrown only if a retry adds no new inward point.
- Step 5: `LayoutOptions::angleWindow` is set from `--corner-window`.
- Step 6: the planned synthetic region (rectangle with a concave arc side) did not trigger the defect without the rule, so it would not test it. Replaced by two arc-sided triangles that do (1 and 2 degenerate vertices with the rule disabled, 0 with it).

## Review fixes (PR #6, user-selected)
- Detected corners count as steep only above `max(maxBoundaryAngle, 180°)`; before, `--corner-angle` < 30 or `--max-boundary-angle` < 150 forced extra patches or errors at valid corners. Test: 155° corner stays a single-quad corner (fails with the old rule).
- Inward points are also checked against the chord polygon given to CDT (inside, ≥ 0.25 d from chords) and against other inward points (≥ 0.5 × smaller offset); otherwise skipped and reported.
- Inward direction uses the tangent over `angleWindow` instead of the direct neighbours (pixel staircases skewed it by up to ≈ 22°), as the risk table planned.
- Error message also suggests `--max-boundary-angle`.
- Not changed (judged minor): linear `isBoundaryEdge` scans in pairing (only reached at steep boundary vertices), no validation of `window` in `boundaryAngle`.
- All sample results unchanged; `ctest` 6/6; no `-Wall -Wextra` warnings in `src/`, `tests/`.

## Results
| Layout | Patches before → after | min det J (Coons) before → after | min scaled J before → after |
|---|---|---|---|
| `curved_region -z 80` | 21 → 23 | −65 → 283 | −0.04 → 0.26 |
| `curved_region` | 2 → 8 | 2429 → 1091 | 0.15 → 0.45 |
| `quad_filled -z 80`, `l_shape`, `l_shape -z 60`, `pentagon`, `quad_*` (single patch) | unchanged | unchanged | unchanged |

`--barrier` (patch-wise) on `curved_region -z 80`: min det J 283. `-Wall -Wextra`: no warnings in `src/` and `tests/`. Visual check: isolines before/after (scratchpad image), no fold, interior edge at the former fold vertex.

## Risks
| Risk | Mitigation |
|---|---|
| Extra Steiner points near the boundary create thin triangles and more patches | Offset from local edge length; skip near existing points; report patch counts before/after |
| Rejected pairs leave more triangles → more 3-splits and propagation | Compare patch counts on all samples; accept a moderate increase |
| Tangent angle is noisy on pixel staircases | Use the smoothed window of corner detection |
| Concave corners (> 180°, e.g. L-shape) change behaviour | Already ≥ 2 quads in all samples; test L-shape unchanged |

## Verification / Tests
- [x] `ctest --test-dir build --output-on-failure` passes
- [x] `./build/pixel2spline --patch -i data/curved_region.png -z 80 --barrier -o out` → min det J > 0
- [x] `curved_region.png` with default settings: min scaled J clearly above 0.15
- [x] All sample images: no boundary vertex with angle > threshold covered by one quad; patch counts reported, others' min det J not worse
- [x] Visual check of the curved region layout with isolines

## Open points
- Default `maxBoundaryAngle` 150° kept (smooth points ≈ 180°, sample corners 77–139°); revisit if real corners between 150° and 180° appear.
- `curved_region` without patch size now has 8 instead of 2 patches; fewer patches remain a non-goal here (plan 003 open point).
