# Shape classification: what an image shows

Background for `src/classify.cpp` and `measureStroke` / `isOutline` in `src/boundary.cpp`. Plan: `plans/013-python-module-and-classification.md`.

## Rule

Figures of the largest black region (`StrokeFigures`): black area `A`, largest enclosed white area `E` (4-connected, not touching the border), centreline length `L` (pixels after `skeletonize`), mean stroke width `w = A / L`.

1. **Closed curve** if `isOutline`: `E ≥ 0.2 A` and `w < 0.15 √E` (the outline rule of plan 006; `extractBoundary` with `RegionInput::Auto` uses the same function).
2. **Open curve** if `w < 0.15 L` (`kMaxOpenStrokeRatio`) and the centreline is one open path (`traceSkeleton` succeeds and is not closed).
3. **Region** otherwise.

The path test is needed: regions with holes (rings, nets) and long, branched regions have a long skeleton and pass the width test alone.

## Measured figures

`w/L` and `w/√E` (0: no enclosed area); `path`: centreline is one open path (only checked for thin strokes).

| Sample | Class | w (px) | w/L | w/√E | path |
|---|---|---|---|---|---|
| `open_curve` | open | 7.7 | 0.017 | – | yes |
| `drawn_open` | open | 9.8 | 0.018 | – | yes |
| `drawn_spiral` | open | 9.0 | 0.007 | – | yes |
| `closed_curve` | closed | 6.4 | 0.008 | 0.030 | – |
| `quad_outline` | closed | 8.1 | 0.010 | 0.036 | – |
| `drawn_closed` | closed | 8.8 | 0.008 | 0.029 | – |
| `weihnachtsbaum` | closed (outline) | 23.9 | 0.006 | 0.029 | – |
| `annulus` | region | 44.6 | 0.098 | 0.416 | no (ring) |
| `plate_holes` | region | 51.7 | 0.061 | 0.720 | no |
| `wal` (`-b 255`) | region | 105.7 | 0.032 | – | no (branches) |
| `l_shape_hole` | region | 94.9 | 0.203 | 1.511 | – |
| `curved_region` | region | 132.4 | 0.380 | – | – |
| `l_shape` | region | 143.3 | 0.470 | – | – |
| `drawn_filled` | region | 256.8 | 0.808 | – | – |
| `quad_filled` | region | 350.2 | 2.259 | – | – |

Borderline cases (generated, not in `data/`): a short thick stroke (24 px brush, 120 px long, `w/L` 0.28) is a region; a loop with a 3 % gap is an open curve; a 50 px thick ring is a region.

## Drawn samples

`drawn_*.png` imitate a canvas drawing: round brush of 8 px, antialiased, black on a transparent background (grey + alpha PNG, 600 × 400). Transparent pixels are background (`loadBinaryImage`).
