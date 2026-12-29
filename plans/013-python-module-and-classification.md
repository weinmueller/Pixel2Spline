# 013 – Python module and shape classification

**Status:** Done

## Context
The website (private repo, step 3 of its plan) runs Pixel2Spline on uploaded images and on drawings from a canvas (sent as PNG). It needs the pipeline as a Python module, not as a CLI call, and must decide by itself what the image shows: an open stroke becomes a curve, a filled region a patch, a thin closed line a patch by default with a "as curve / as patch" switch on the result. The decision belongs in the library so that the CLI and the website decide the same way.

Today the whole pipeline lives in `src/main.cpp`; `extractBoundary` already tells fill from outline (`RegionInput::Auto`, plan 006), but nothing tells an open stroke from a region.

Goal:
- `classifyShape`: open curve, closed curve (thin closed line) or region (filled, possibly with holes).
- Curve and patch pipelines as library functions; the CLI becomes a thin wrapper with unchanged results.
- Optional pybind11 module that takes encoded image bytes and returns G+Smo XML plus key figures.

Non-goals: several curves or regions per image (largest component only, as now); closing small gaps in nearly closed strokes; packaging for pip or Docker (website repo); changes to fitting, corner detection or layouts.

## Steps
- [x] 1. `src/image.{h,cpp}`: `decodeBinaryImage(const unsigned char *, size_t, threshold)` via `stbi_load_from_memory`; `loadBinaryImage` reads the file and calls it.
- [x] 2. `src/boundary.{h,cpp}`: factor the outline rule of `RegionInput::Auto` (enclosed white ≥ 20 % of black, relative stroke width < 0.15) into one function used by both `extractBoundary` and step 3, so they cannot diverge.
- [x] 3. `src/classify.{h,cpp}` (new): `enum class Shape { OpenCurve, ClosedCurve, Region }` and `ShapeInfo classifyShape(const BinaryImage &, int maxSpurLength)` with the figures it used (black area, enclosed area, mean stroke width, skeleton length). Rule: outline rule (step 2) → `ClosedCurve`; else stroke width / skeleton length below a threshold (start 0.15) → `OpenCurve`; else `Region`. Measure all samples and the new ones of step 7 first, then fix the threshold.
- [x] 4. `src/pipeline.{h,cpp}` (new): `RunOptions` (all CLI options), `CurveRun runCurve(BinaryImage, const RunOptions &)` and `PatchRun runPatch(BinaryImage, const RunOptions &)`, moved from `main.cpp` (smoothing, skeleton, fit; boundary, corners, layout, repair, scaling) and returning the geometry plus the figures the CLI prints. `toXml(...)`: G+Smo XML as a string (`gsFileData` into an `std::ostringstream`).
- [x] 5. `src/main.cpp`: uses step 4; new switch `--auto` classifies first (open curve → curve, otherwise patch with `--region auto`); without it, behaviour is unchanged. Prints the class.
- [x] 6. `python/module.cpp` (new), `CMakeLists.txt`: option `P2S_PYTHON` (default OFF), `find_package(pybind11 CONFIG REQUIRED)`, module `pixel2spline` linking `p2s` (`POSITION_INDEPENDENT_CODE ON`, RPATH to G+Smo). Functions, all taking encoded image bytes and keyword options with the CLI defaults, releasing the GIL while computing, raising `ValueError` for unusable images:
  - `classify(image, threshold=128, smooth=0, spur=10)` → `{"shape": "open_curve" | "closed_curve" | "region", ...figures}`
  - `fit_curve(image, ...)` → `{"xml", "closed", "control_points", "max_error", "mean_error", "converged"}`
  - `build_patch(image, region="auto", ...)` → `{"xml", "patches", "holes", "corners", "max_error", "min_det_j"}`
- [x] 7. `data/`: hand-drawn samples like the canvas produces (round brush, about 8 px, antialiased): `drawn_open.png`, `drawn_closed.png`, `drawn_filled.png`, `drawn_spiral.png` (open, but long and curled).
- [x] 8. Tests: `tests/test_classify.cpp` (every sample gets its expected class, table in the test); `tests/test_pipeline.cpp` (`runCurve` / `runPatch` give the same figures as before the refactor on `open_curve`, `closed_curve`, `quad_filled`, `annulus`; `toXml` reads back with `gsFileData`); `tests/python/test_module.py` (unittest, run by CTest when `P2S_PYTHON` is on: each function on PNG bytes, bad bytes raise `ValueError`).
- [x] 9. `README.md`, `CLAUDE.md`: `--auto`, Python module build (`-DP2S_PYTHON=ON -Dpybind11_DIR=$(python3 -m pybind11 --cmakedir)`), function list; README status (holes are supported since plan 006). `.claude/knowledges/`: classification rule and measured figures.

### Deviations
- Step 1: `loadBinaryImage` keeps `stbi_load` (file path in the error message); both functions share the binarization.
- Step 3: width / length alone classified `annulus`, `plate_holes` and `wal` as open curves (long skeletons). An open curve now also needs a centreline that is one open path (`traceSkeleton` succeeds, not closed); `ShapeInfo::openPath` reports it. The threshold stays 0.15; open strokes measure ≤ 0.018. Figures in `.claude/knowledges/shape-classification.md`.
- Verification: `weihnachtsbaum` is drawn as an outline, so its expected class is closed curve (the plan said region).
- Step 4: the CLI option parsers (`parseRegionInput`, `parsePairing`, `parseCoarsen`) moved to `src/pipeline.cpp` for the Python module; they throw `std::invalid_argument`, and the CLI message for an unknown region now reads "unknown region" (was "unknown --input").
- Step 6: `std::runtime_error` and `std::invalid_argument` become `ValueError`; the module lands in `build-python/python/` (`LIBRARY_OUTPUT_DIRECTORY`). `.gitignore`: `build-python/`, `.venv/`.
- Step 7: the drawn samples are generated by a script (numpy, not committed): round brush, grey + alpha PNG with transparent background.
- Step 8: `toXml` is read back through a file, since `gsFileData::readGismoXmlStream` is protected.

## Results
- ctest: 10/10 with `P2S_PYTHON` OFF, 11/11 with ON (new: `classify`, `pipeline`, `python`).
- XML of 36 CLI runs (curves; all region samples at z 0 / 40 / 80; whale `-b 255 --smooth 14`; outline forced; chords; barrier) byte-identical before and after; logs differ only in a G+Smo timing line.
- `fit_curve(open_curve.png)`: 14 control points, read by SplineLab `read_curves` with identical points. `build_patch`: `quad_filled` 0.08 s, `annulus` 0.11 s, `drawn_closed` 0.13 s, `plate_holes` 0.50 s.
- Follow-up: the smooth drawn ellipse (`drawn_closed`, 0 corners) becomes 18 patches; layouts are not part of this plan.

## Risks
| Risk | Mitigation |
|---|---|
| Hand-drawn input misclassified (thick brush, short strokes, spirals) | Measure before fixing thresholds (step 3); drawn samples in the test table; the website offers the switch anyway |
| Refactor changes CLI results | Before step 4, write the XML of all samples with the current CLI; diff afterwards |
| Two G+Smo copies in one process (pygismo of the editor and this module) | The website runs each tool in its own worker process; noted in README |
| Module built for one Python version only | Built where it runs (Docker, Python 3.14); not this plan |
| `gsWarn` output of the library (barrier) clutters the web log | Only one place; leave it, mention in README |

## Verification / Tests
- [x] `ctest --test-dir build --output-on-failure` passes, with `P2S_PYTHON` OFF and ON.
- [x] XML of every sample with the CLI options used in plans 006–011 is identical before and after the refactor (`diff`).
- [x] `classifyShape` gives the expected class for all samples (`open_curve` open; `closed_curve`, `quad_outline` closed; `quad_filled`, `l_shape`, `pentagon`, `curved_region`, `annulus`, `plate_holes`, `l_shape_hole`, `weihnachtsbaum`, `wal` region; drawn samples as named).
- [x] `fit_curve` XML of `open_curve.png` is read by SplineLab's `import-xml` (curve with the same control points).
- [x] One `build_patch` call on `quad_filled.png` takes under 1 s.

## Open points
- Name of the Python module: `pixel2spline` assumed (the C++ target `p2s` already exists).
- CLI: classification only with `--auto` (assumed, keeps today's default), or `--auto` as the new default?
- Strokes that are almost closed (gap of a few pixels): treated as open for now; close gaps later?
