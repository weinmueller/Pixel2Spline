# 004 – Free interfaces in barrier optimization

**Status:** Rejected

Reason (user decision, 2026-12-09): free interfaces do not repair the motivating fold. It sits at a patch corner between two boundary edges (layout problem, see results), and global `BarrierPatch` worsens the worst cell (min scaled J) and is 5–10× slower. Steps 3–7 are not implemented. The fold is addressed in plan 005; global mode may come back later as an opt-in.

## Context
Plan 003 runs `gsBarrierPatch<2>` patch-wise: interfaces stay fixed because G+Smo's global mode (`patchWise = false`) breaks layouts. As a result `curved_region.png` with `--patch-size 80 --barrier` keeps one folded patch: a straight interior edge next to a concave curved boundary edge. Patch-wise optimization cannot repair it (min det J −65 before and after).

Goal: optimize interior layout vertices and interface curves together with the patch interiors, so that the fold disappears; outer boundary stays fixed.

Findings (2026-12-09, G+Smo `61548b6e7` without optional modules):
- Default `ParamMethod` is `0 = PDEPatch` (the G+Smo comment says "Barrier patch"); the variational methods (`3 = BarrierPatch`: foldover elimination + quality improvement) need the optional module `gsHLBFGS`, whose sources ship in `gismo/external/HLBFGS`.
- `PDEPatch` in global mode: the mapper is correct, but stage 2 (`needPDEH1`) depends on the parametric orientation (non-zero residual at the exact solution across rotated interfaces). Reproducer and issue: `upstream/gismo-barrier-free-interfaces/` (submitted by the user).
- Experiment on the sample layouts (scratchpad, Coons multipatch → `gsBarrierPatch`):

| Layout | Coons | patch-wise | global | global, `needPDEH1` off |
|---|---|---|---|---|
| `l_shape` (2 patches) | 13198 | 13291 | −4·10²¹ | 9552 |
| `pentagon` (5) | 2699 | 2699 | −9·10⁹⁰ | −7·10⁸ |
| `curved_region -z 80` (21) | −65 | −65 | −1·10²⁰ | −3·10¹⁶ |
| `l_shape -z 60` (30) | 320 | 320 | −5·10²⁰ | −1·10²⁰ |

  (min det J; boundary unchanged and interfaces conforming in all runs.) `PDEPatch` in global mode is not usable, also without `needPDEH1`.
- Hypothesis: `BarrierPatch` uses energies invariant under rotation of the parameter domain (`tr(JᵀJ)/det J`, `det J²`) and should therefore work with free interfaces.

Non-goals: fewer patches, medial-axis or cross-field layouts, holes, changes to the layout topology, patching G+Smo sources.

## Steps
- [x] 1. G+Smo build with `-DGISMO_OPTIONAL="gsHLBFGS"` (location per open point 1); rebuild this project against it.
- [x] 2. Rerun the experiment with `ParamMethod = 3` in global and patch-wise mode on all sample layouts and on the two-square cases of the reproducer; record results here. If global mode fails as well: stop and decide on the fallback (open point 2).
- [ ] 3. `src/multipatch.{h,cpp}`: `PatchOptions` gets `freeInterfaces`; `finish()` runs global `BarrierPatch` when `gsHLBFGS_ENABLED`, otherwise patch-wise with a warning; on failure or min det J worse than patch-wise, keep the patch-wise result.
- [ ] 4. `src/main.cpp`: option `--barrier-mode patch|global` (default `global` if available).
- [ ] 5. `CMakeLists.txt`: report at configure time whether G+Smo has `gsHLBFGS`; tests that need it are skipped otherwise.
- [ ] 6. Tests in `test_multipatch`: curved region with patch size 80 in global mode → det J > 0; boundary control points unchanged; interfaces conforming.
- [ ] 7. `.claude/knowledges/region-to-patch.md`, `README.md`, `CLAUDE.md` (G+Smo build requirement; `upstream/` in the structure table).

## Results of step 2 (2026-12-09)
`~/dev/gismo/build` reconfigured with `gsHLBFGS` (`gsHLBFGS_ENABLED`); project and `ctest` unchanged (6/6).

| Layout | Mode | min scaled J | mean Winslow | time |
|---|---|---|---|---|
| `l_shape` (2) | patch-wise / global | 0.67 / 0.52 | 1.355 / 1.252 | 0.04 / 0.06 s |
| `pentagon` (5) | patch-wise / global | 0.70 / 0.53 | 1.176 / 1.098 | 0.08 / 0.20 s |
| `curved_region` (2) | patch-wise / global | 0.18 / 0.18 | 1.119 / 1.095 | 0.06 / 0.06 s |
| `quad_filled -z 80` (18) | patch-wise / global | 0.68 / 0.47 | 1.094 / 1.053 | 0.35 / 4.2 s |
| `l_shape -z 60` (30) | patch-wise / global | 0.71 / 0.19 | 1.092 / 1.041 | 0.58 / 4.4 s |
| `curved_region -z 80` (21) | both | folded | – | 0.5 / 6.8 s |

Two-square reproducer cases A–D with `ParamMethod = 3`, global: min det J = 1 in all cases.

(`ParamMethod = 3`; boundary unchanged and interfaces conforming in all runs; Winslow 1 = ideal.)
- Global `BarrierPatch` works with free interfaces: always valid, better mean Winslow (its objective), but worse worst-case cells (min scaled J) and 5–10× slower on larger layouts.
- **The fold is not an interface problem.** It sits at corner (1,1) of patch 19, where two boundary sides of the same patch meet at a concave boundary point (x = 61.5, 98.5). det J there depends only on the fixed boundary tangents, so no interior optimization can repair it. Cause: the quad layout puts two consecutive boundary edges into one quad at a vertex with interior angle > 180°. The diagnosis in plan 003 ("straight interior edge next to a concave edge") is wrong.
- Gate reached: stopped for a decision (open points).

## Risks
| Risk | Mitigation |
|---|---|
| `BarrierPatch` global mode also fails on our layouts | Step 2 is a gate; fallback per open point 2 |
| Users without `gsHLBFGS` lose nothing but gain nothing | Compile-time switch, patch-wise fallback, documented requirement |
| Global optimization slow for many patches | Measure in step 2; keep `patch` mode |
| Foldover elimination cannot untangle the folded Coons initial guess | Try `InitialMethod` 1/2 (spring, cross-approximation) for interior DOFs |

## Verification / Tests
- [ ] `ctest --test-dir build --output-on-failure` passes (with and without `gsHLBFGS`)
- [ ] `./build/pixel2spline --patch -i data/curved_region.png -z 80 --barrier -o out` → min det J > 0
- [ ] All sample images: boundary unchanged, interfaces conforming, min det J not worse than patch-wise
- [x] Two-square reproducer cases A–D with `ParamMethod = 3`, global: min det J ≥ 0.99
- [ ] Visual check of the curved region with isolines

## Open points
- Resolved: closed after step 2; layout fix in plan 005 (user).

Resolved (user, 2026-12-09): reconfigure the existing `~/dev/gismo/build` with `gsHLBFGS`; if step 2 fails, stop and decide together (own interface optimization or accept the limitation). Approved by the user on 2026-12-09.
