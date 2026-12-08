# 003 – Multipatch decomposition via triangulation

**Status:** Done

## Context
Plan 002 delivers boundary extraction, corner detection, boundary fitting with shared knot vectors, one Coons patch per quadrilateral region and optional `gsBarrierPatch` optimization. Goal: decompose a simply connected region with any number of corners (≥ 3) into a conforming quadrilateral multipatch.

Approach (agreed with the user):
1. Constrained Delaunay triangulation of the corner polygon plus a few interior Steiner points (size from region width / curvature).
2. Pair adjacent triangles into quads (maximum-weight matching on the dual graph, weight = quad quality, "Blossom-Quad"); split only unmatched triangles into 3 quads (centroid + edge midpoints).
3. Laplacian smoothing of interior vertices.
4. Boundary edges: fitted curve pieces between boundary vertices; interior edges: straight B-splines; shared knot vectors on each interface.
5. One Coons patch per quad as initial guess; global `gsBarrierPatch<2>` with `patchWise = false`, boundary fixed.
6. Output: `gsMultiPatch` with computed topology (`computeTopology`).

G+Smo has no usable constrained triangulation: `gsSurfMeshTopology::triangulate` fans a face (convex faces only); `gsPlanarDomain::toMesh` is a structured scan-line mesher for fine meshes, partly disabled. Decision (user): vendor a library.

Approved by the user on 2026-12-08.

Non-goals: holes (multiply connected regions), medial-axis or cross-field layouts, adaptive patch refinement.

## Steps
- [x] 1. Vendor the header-only library CDT (github.com/artem-ogre/CDT, MPL-2.0 like G+Smo, robust predicates) to `external/CDT/`, pinned to a fixed release; include path in `CMakeLists.txt` as SYSTEM.
- [x] 1b. `src/triangulate.{h,cpp}`: thin wrapper around CDT: corner polygon as constrained edges, interior Steiner points inserted as vertices, triangles outside the polygon erased.
- [x] 2. `src/quadlayout.{h,cpp}`: triangle pairing, splitting of leftovers, smoothing → quad layout (vertices, quads, edge → boundary curve segment).
- [x] 3. `src/multipatch.{h,cpp}`: build boundary/interface curves with shared knot vectors, Coons patches, topology, barrier optimization.
- [x] 4. `src/main.cpp`: `--patch` uses the quad layout for corner counts ≠ 4.
- [x] 5. Tests: `test_triangulate`, `test_quadlayout`; extend `test_multipatch` (L-shape, pentagon).
- [x] 6. `data/`: `l_shape.png`, `pentagon.png`, a curved non-convex region.
- [x] 7. `.claude/knowledges/region-to-patch.md`: triangulation and quad layout.

## Deviations
- Step 1: CDT 2.1.0 (latest release, 2026-11-16), header-only, no Boost needed with C++11.
- Step 2: an unpaired triangle's midpoints would leave T-junctions in neighbouring quads, so split marks propagate to the opposite edge of every quad until stable (triangle → 3 quads, quad → 2 or 4). Boundary sides are additionally halved where they deviate from their chord by more than 0.2 × chord.
- Step 3: one **symmetric** knot vector per class of opposite edges (mirrored breakpoints), so an edge used in both directions keeps its knot vector. Barrier optimization runs **patch-wise** (interfaces fixed): the global mode of `gsBarrierPatch` mismatches interfaces between differently oriented sides (e.g. `east ↔ south`), also in G+Smo's `as_parameterization_example --free`; two unit squares degrade from det J = 1 to 0.28, our layouts diverge.
- Step 4: the layout is also used for 4 corners when `-z, --patch-size` > 0 (new option). `fitCurve` uses fewer initial spans for short open pieces.
- Step 6: `curved_region.png` has 3 detected corners: two of its 5 drawn vertices are smooth joints (< 30°).
- Known limitation: `curved_region.png` with `--patch-size 80` folds one patch (straight interior edge next to a concave curved boundary edge); fixed interfaces prevent the barrier step from repairing it. Default settings give valid patches for all sample images.

## Risks
| Risk | Mitigation |
|---|---|
| Straight interior edges leave the region for strongly curved non-convex boundaries | Steiner points near concave parts; barrier optimization |
| Valence-3 vertices give poor angles | Prefer matching; smoothing; barrier optimization |
| Vendored CDT API differs between versions | Pin one release; wrapper `src/triangulate.*` isolates it |
| Interface knot vectors must match across patches | Assign one knot vector per layout edge, used by both neighbours |

## Verification / Tests
- [x] `ctest --test-dir build` passes
- [x] L-shape and pentagon → conforming multipatch, `computeTopology` finds all interfaces, Jacobian determinant > 0 on every patch
- [x] Number of patches lower than with "every triangle → 3 quads" (L-shape 2 vs 12, pentagon 5 vs 9)
- [x] Visual check of the layout over the image

## Open points
- Free interfaces: report the `gsBarrierPatch` global-mode issue upstream, or optimize interior layout edges ourselves (would fix the fold above).
- Fewer patches: exact maximum-weight matching or strip-aware splitting.
- Medial-axis and cross-field layouts as later alternatives.
