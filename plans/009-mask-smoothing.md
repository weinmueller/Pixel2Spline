# 009 – Mask smoothing for pixelated images

**Status:** Done

## Context
Pixel-art images such as `data/wal.png` (980 × 980, art pixels ≈ 24 px, coloured) fail in `--patch`: the region touches itself diagonally in single pixels (tail), the traced contour visits a pixel twice and CDT reports a duplicate vertex. The staircase boundary also yields many corners and folded patches. A prototype outside the code (non-white mask via `-b 255`, Gaussian blur σ = 14 px, threshold at 50 %) gave a valid multipatch: `-z 80`, 191 patches, min det J 117, max error < 1 px; σ = 10 kept the tail notch but left a wavy boundary (min det J 41). The user chose σ = 14 for the whale.

Goal: `pixel2spline --patch -i data/wal.png -b 255 --smooth 14 -z 80 -o wal` gives a valid multipatch in one command.

Non-goals: colour segmentation (inner colours, eye, belly as separate regions); automatic choice of σ; resolving non-manifold contours without smoothing.

## Steps
- [x] 1. `src/image.{h,cpp}`: `smoothBinaryImage(BinaryImage &, double sigma)`: separable Gaussian blur of the 0/1 mask (kernel radius 3σ, border = background), keep pixels with value ≥ 0.5; σ ≤ 0 leaves the image unchanged.
- [x] 2. `src/main.cpp`: option `--smooth <sigma>` (pixels, default 0), applied right after loading in both modes (curve and patch).
- [x] 3. `src/boundary.cpp`: if a traced contour visits a pixel twice, throw "region touches itself in a single pixel at (x, y); try --smooth" instead of the CDT duplicate-vertex error.
- [x] 4. `data/wal.png`: add the user's sample.
- [x] 5. Tests: `test_image` (blur keeps a large square's area within 1 %, removes a 1-pixel diagonal bridge, σ = 0 is the identity); `test_boundary` (diagonal pinch throws the new message); `test_multipatch` (`wal.png` with `-b 255`, σ 14, z 80: min det J > 0, max error ≤ tol).
- [x] 6. `.claude/knowledges/region-to-patch.md`: preprocessing section (when to smooth, effect of σ on detail vs. patch quality).

## Risks
| Risk | Mitigation |
|---|---|
| Large σ merges thin features or closes notches (whale tail at σ 14) | Default 0; document the trade-off; σ is user-chosen |
| Blur on large images is slow | Separable kernel, O(pixels · σ); measure on `wal.png` and `weihnachtsbaum.png` |
| Smoothing shrinks thin strokes in outline/curve mode until they break | Threshold at 0.5 keeps strokes wider than ≈ 2σ; test the curve samples with small σ |
| `test_multipatch` on the whale is slow | Measure; if > 10 s use a smaller z or a downscaled copy |

## Verification / Tests
- [x] `ctest --test-dir build --output-on-failure` passes.
- [x] `./build/pixel2spline --patch -i data/wal.png -b 255 --smooth 14 -z 80 -o wal` → min det J > 0, max error ≤ 1 px.
- [x] Without `--smooth`, `wal.png` fails with the new "touches itself" message.
- [x] All other samples give unchanged results with the default `--smooth 0`.
- [x] Visual check of the whale multipatch.

## Deviations
- Step 3: the message is "region touches itself or is one pixel wide at pixel (x, y); try --smooth": a one-pixel-wide part (spur, neck) also makes Moore tracing revisit a pixel and gave the same CDT error.
- Step 5: `test_image` uses a one-pixel diagonal chain between two squares. Two squares touching at one corner (first draft) are symmetric: the corner pixels blur to exactly 0.5 and stay. `test_multipatch` also checks that `wal.png` without smoothing throws; the whale adds ≈ 0.7 s.
- Result differs slightly from the prototype: 194 patches (113 triangles, 48 pairs), min det J 14.2 (prototype 191, 117), max error 0.70 px; presumably differences in kernel/border handling. Visual check: smooth outline, no folds; small patches at the notch below the belly.
- Blur time at σ 14: 0.17 s (`wal.png`), 0.42 s (`weihnachtsbaum.png`).

## Open points
- Should `--smooth` also be offered in units of the image size (e.g. relative σ)? Assumed no: pixels, like the other options.
