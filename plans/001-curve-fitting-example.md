# 001 – Fit a black curve in a PNG with a B-spline

**Status:** Done

## Context
First pipeline example. Input: a PNG/JPG/BMP image (black curve on white background, stroke several pixels wide, open or closed). Output: a G+Smo XML file with the fitted 2D B-spline curve. A Bash skill wraps the program.

Decisions (from the user): image loading via `stb_image.h`; open **and** closed curves; adaptive refinement up to a tolerance; Bash script for the skill. Code comments stay short; background explanations go into `.claude/knowledges/`.

Non-goals: several curves per image, branching curves (T/X junctions), multipatch construction, colour images beyond a grey threshold.

## Steps
- [x] 1. Vendor `stb_image.h` (public domain / MIT) to `external/stb/stb_image.h`; include path in `CMakeLists.txt`.
- [x] 2. `src/image.{h,cpp}`: load the image, convert to grey, binarize with a threshold (default 128) → `gsMatrix<index_t>` or `std::vector<bool>`.
- [x] 3. `src/skeleton.{h,cpp}`: Zhang–Suen thinning → 1-pixel centreline; keep the largest 8-connected component.
- [x] 4. `src/trace.{h,cpp}`: order the skeleton pixels into a polyline. Endpoints (1 neighbour) → open curve, start at one endpoint; no endpoints → closed curve. Abort with an error message on junctions (> 2 neighbours after cleanup).
- [x] 5. `src/fit.{h,cpp}`: chord-length parameters in [0,1]; flip y so the image is not upside down; scale to pixel coordinates (optionally to [0,1] via `--normalize`).
  - Open: `gsFitting` with a uniform knot vector, degree p.
  - Closed: `gsCurveFitting(..., closed=true)`; first point = last point.
  - Adaptive: start with few control points; while max point error > `--tol` (pixels, default 0.5) and below `--max-ctrl`, refine knots (insert into the spans with the largest error, otherwise uniform), refit; optionally `parameterCorrection`.
- [x] 6. `src/main.cpp`: replace the smoke test with a CLI (`gsCmdLine`): `-i input.png -o out.xml -d degree -t tol --threshold --max-ctrl`. Output: `gsWrite` of the `gsBSpline` (+ max/mean error on stdout).
- [x] 7. `CMakeLists.txt`: add the new sources.
- [x] 8. Test images in `data/` (generated with ImageMagick): `open_curve.png` (sine-like stroke), `closed_curve.png` (ellipse/circle).
- [x] 9. `.claude/knowledges/curve-fitting.md`: pipeline, algorithms (thinning, tracing, parameterization, refinement), known limitations.
- [x] 10. Skill `.claude/skills/pixel-to-curves/` with `SKILL.md` and `pixel-to-curves.sh` (checks input, builds `build/` if needed, calls `pixel2spline`, prints the path and error).
- [x] 11. Update `CLAUDE.md` (structure table: `.claude/knowledges/`, `external/`, `data/`; build/run commands) and `README.md` (usage). Remove `square.xml`, or keep it? → see open points.

## Deviations
- Step 1: pinned to stb commit `6b5799b` (no release tags upstream).
- Step 2: alpha channel is read too; transparent pixels count as background.
- Step 3: added hole filling before thinning (pinholes in the stroke produced skeleton loops), plus staircase removal and spur pruning (`--spur`).
- Step 5: `gsCurveFitting` is used for open **and** closed curves (`gsFitting` not needed); closed curves use periodic ghost knots and are clamped for output. Parameter correction is a custom Newton projection. Default `tol` is 1 px instead of 0.5: below that the fit chases pixel noise of the skeleton.
- Step 8: test images generated with Python/PIL instead of ImageMagick.
- Steps 6/11: `square.xml` and the smoke test removed (user consent).

## Risks
| Risk | Mitigation |
|---|---|
| G+Smo source (`~/Coding/gismo`) and build (`~/dev/gismo/build`) can differ in API | Build against `~/dev/gismo/build`, check the headers used there |
| `gsCurveFitting` closed mode does not guarantee C^(p-1) continuity at the seam | Check it; if needed, fall back to `compute_periodic` or append a periodic knot vector, documented in knowledges |
| Skeleton spurs (short branches) produce false junctions | Prune branches shorter than N pixels before tracing |
| Downloading `stb_image.h` from GitHub | Pin a fixed release tag; include the licence header |
| y-axis orientation of the image vs. the geometry | Flip y explicitly; document it |

## Verification / Tests
- [x] `cmake -S . -B build -Dgismo_DIR=$HOME/dev/gismo/build && cmake --build build` builds without warnings in `src/` (G+Smo headers included as SYSTEM)
- [x] `./build/pixel2spline -i data/open_curve.png -o out_open` → open curve, 14 ctrl points, max error 0.86 px ≤ 1
- [x] `./build/pixel2spline -i data/closed_curve.png -o out_closed` → closed curve, 23 ctrl points, max error 0.95 px ≤ 1; c(0) = c(1), tangent gap 2e-11
- [x] The XML can be read back by G+Smo (`gsReadFile`)
- [x] Visual check: fitted curve over the image (Python/matplotlib script in the scratchpad, not in the repo)
- [x] `.claude/skills/pixel-to-curves/pixel-to-curves.sh data/open_curve.png` works
- [x] Skill checklist from `.claude/rules/skills.md` is met

## Open points
- No automated tests yet; the manual checks above could become CTest cases.
