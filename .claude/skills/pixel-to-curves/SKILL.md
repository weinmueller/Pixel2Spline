---
name: pixel-to-curves
description: Converts a raster image (PNG, JPG, BMP) containing one black curve into a G+Smo B-spline curve (XML) via pixel-to-curves.sh. Use when the user wants to fit, vectorize or convert a pixel image, drawing or sketch to a spline or curve. Not for multi-curve or branching drawings, and not for changing the fitting code.
---

# pixel-to-curves

## Inputs

- Image path (required). One dark, non-branching curve on a light or transparent background; open or closed.
- Output path (optional, default: image path with `.xml`).
- Options (optional): `-t` tolerance in px (default 1), `-d` degree (3), `-m` max control points (200), `-b` threshold (128), `-s` spur length (10), `-n` normalize to [0,1].

## Steps

1. Check that the image exists; otherwise ask for the path.
2. Run `.claude/skills/pixel-to-curves/pixel-to-curves.sh <image> [output.xml] [options]` from the repository root. If `build/` is not configured, the script needs `GISMO_DIR`; ask the user for the G+Smo build directory.
3. Read the summary: open/closed, control points, max and mean error.
4. On `Error: curve branches …`: tell the user the image has a junction or several touching curves; suggest raising `-s` if the junction is a short stray branch, otherwise stop.
5. On `Warning: Tolerance … not reached`: rerun once with a higher `-m`, or report that `-t` below ~1 px fits pixel noise.
6. If the user wants a visual check, plot the curve over the image with a script in the scratchpad, not in the repository.

## Output

- Path of the XML file (`<Geometry type="BSpline">`, coordinates in pixels, y up, unless `-n`).
- Summary: open/closed, degree, control points, max/mean error.

## Checks

- Exit code 0 and the XML file exists.
- Max error ≤ tolerance, or the warning is reported to the user.
- Method and limitations: `.claude/knowledges/curve-fitting.md`.
