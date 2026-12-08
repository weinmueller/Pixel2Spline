# 003 – Multipatch decomposition via triangulation

**Status:** Draft

## Context
Plan 002 delivers boundary extraction, corner detection, boundary fitting with shared knot vectors, one Coons patch per quadrilateral region and optional `gsBarrierPatch` optimization. Goal: decompose a simply connected region with any number of corners (≥ 3) into a conforming quadrilateral multipatch.

Approach (agreed with the user):
1. Constrained Delaunay triangulation of the corner polygon plus a few interior Steiner points (size from region width / curvature).
2. Pair adjacent triangles into quads (maximum-weight matching on the dual graph, weight = quad quality, "Blossom-Quad"); split only unmatched triangles into 3 quads (centroid + edge midpoints).
3. Laplacian smoothing of interior vertices.
4. Boundary edges: fitted curve pieces between boundary vertices; interior edges: straight B-splines; shared knot vectors on each interface.
5. One Coons patch per quad as initial guess; global `gsBarrierPatch<2>` with `patchWise = false`, boundary fixed.
6. Output: `gsMultiPatch` with computed topology (`computeTopology`).

Non-goals: holes (multiply connected regions), medial-axis or cross-field layouts, adaptive patch refinement.

## Steps
- [ ] 1. `src/triangulate.{h,cpp}`: constrained Delaunay triangulation (own implementation or vendored header-only library, to be decided) of a polygon with Steiner points.
- [ ] 2. `src/quadlayout.{h,cpp}`: triangle pairing, splitting of leftovers, smoothing → quad layout (vertices, quads, edge → boundary curve segment).
- [ ] 3. `src/multipatch.{h,cpp}`: build boundary/interface curves with shared knot vectors, Coons patches, topology, barrier optimization.
- [ ] 4. `src/main.cpp`: `--patch` uses the quad layout for corner counts ≠ 4.
- [ ] 5. Tests: `test_triangulate`, `test_quadlayout`; extend `test_multipatch` (L-shape, pentagon).
- [ ] 6. `data/`: `l_shape.png`, `pentagon.png`, a curved non-convex region.
- [ ] 7. `.claude/knowledges/region-to-patch.md`: triangulation and quad layout.

## Risks
| Risk | Mitigation |
|---|---|
| Straight interior edges leave the region for strongly curved non-convex boundaries | Steiner points near concave parts; barrier optimization |
| Valence-3 vertices give poor angles | Prefer matching; smoothing; barrier optimization |
| Own CDT implementation is error-prone | Consider a small vendored library; robust predicates |
| Interface knot vectors must match across patches | Assign one knot vector per layout edge, used by both neighbours |

## Verification / Tests
- [ ] `ctest --test-dir build` passes
- [ ] L-shape and pentagon → conforming multipatch, `computeTopology` finds all interfaces, Jacobian determinant > 0 on every patch
- [ ] Number of patches lower than with "every triangle → 3 quads"
- [ ] Visual check of the layout over the image

## Open points
- Own CDT implementation or vendored library (e.g. a header-only CDT)?
- Medial-axis and cross-field layouts as later alternatives.
