# Pixel2Spline

From black-and-white images to 2D spline multipatch geometries, built on [G+Smo](https://github.com/gismo/gismo).

The goal is to help users create new geometries using G+Smo.

> **Status:** early stage. A single black curve in an image can be fitted with a B-spline, and a region (also with holes) can be turned into a conforming B-spline multipatch. The program can tell by itself which of the two an image shows, and a Python module offers the same pipelines.

## Planned pipeline

1. Detect boundaries in a black-and-white image.
2. Approximate the boundaries with splines.
3. Construct a 2D multipatch geometry from the spline curves.

## Requirements

- CMake 3.16 or newer
- A C++ compiler
- A built copy of G+Smo

G+Smo is used as an external library; it is not included as a submodule.

## Building

Build G+Smo first, if you have not done so already:

```bash
git clone https://github.com/gismo/gismo.git
cmake -S gismo -B gismo/build -DCMAKE_BUILD_TYPE=Release
cmake --build gismo/build --parallel
```

Then build Pixel2Spline, pointing CMake to the G+Smo build directory:

```bash
git clone https://github.com/weinmueller/Pixel2Spline.git
cd Pixel2Spline
cmake -S . -B build -Dgismo_DIR=/path/to/gismo/build
cmake --build build
```

## Running

```bash
./build/pixel2spline -i data/closed_curve.png -o closed_curve
```

The program reads an image (PNG, JPG, BMP, ...) containing one dark, non-branching curve, open or closed, reduces the stroke to its centreline, fits a B-spline adaptively until the maximum distance is below the tolerance, and writes the curve as G+Smo XML (`closed_curve.xml`). Coordinates are in pixels with the y axis pointing up.

| Option | Default | Meaning |
|---|---|---|
| `-t, --tol` | 1 | Max point distance in pixels |
| `-d, --degree` | 3 | Spline degree |
| `-m, --max-ctrl` | 200 | Max number of control points |
| `-b, --threshold` | 128 | Grey value below which a pixel counts as black |
| `-s, --spur` | 10 | Max length of skeleton side branches to prune |
| `-n, --normalize` | off | Scale coordinates by 1/max(width, height) |

### Patch mode

```bash
./build/pixel2spline --patch -i data/quad_filled.png -o quad
```

With `--patch` the program reads a single region, either filled black or drawn as a closed outline (detected automatically), and detects its corners. A region with four corners becomes one Coons patch. Any other region (at least three corners), or any region when `--patch-size` is given, is triangulated, the triangles are paired into quadrilaterals, and every quadrilateral becomes a Coons patch; neighbouring patches share their edge curves exactly. The result is written as a G+Smo multipatch (`quad.xml`). The options above apply, plus:

| Option | Default | Meaning |
|---|---|---|
| `-p, --patch` | off | Build a patch instead of fitting a curve |
| `-r, --region` | auto | Region drawn as `auto`, `fill` or `outline` |
| `-a, --corner-angle` | 30 | Min turning angle of a corner in degrees |
| `-w, --corner-window` | 8 | Corner detection window in boundary points |
| `--barrier` | off | Optimize patch interiors with `gsBarrierPatch` (interfaces fixed) |
| `-z, --patch-size` | 0 | Target patch size in pixels; 0: as few patches as the corners allow |
| `--max-boundary-angle` | 150 | Boundary points (not corners) with a larger interior angle (degrees) are shared by at least two patches, so no patch corner degenerates on a smooth boundary |

### Automatic mode

```bash
./build/pixel2spline --auto -i data/drawn_closed.png -o shape
```

With `--auto` the program first classifies the image: an open stroke is fitted as a curve; a thin closed line (outline) or a filled region becomes a patch (`--region auto`). The class is printed as `shape`. Without `--auto` nothing changes: curve by default, patch with `--patch`. The rule is described in `.claude/knowledges/shape-classification.md`.

## Python module

The optional CMake target `pixel2spline` builds a Python module with pybind11:

```bash
python3 -m venv .venv && .venv/bin/pip install pybind11
cmake -S . -B build-python -Dgismo_DIR=/path/to/gismo/build -DCMAKE_BUILD_TYPE=Release \
      -DP2S_PYTHON=ON -DPython_EXECUTABLE=$PWD/.venv/bin/python \
      -Dpybind11_DIR=$(.venv/bin/python -m pybind11 --cmakedir)
cmake --build build-python
PYTHONPATH=build-python/python .venv/bin/python -c "import pixel2spline; help(pixel2spline)"
```

All functions take the encoded image (PNG, JPG, ...) as `bytes`, options as keyword arguments with the defaults of the command line, and raise `ValueError` for images they cannot use. They release the GIL while computing.

| Function | Returns (dict) |
|---|---|
| `classify(image, threshold=128, smooth=0, spur=10)` | `shape` (`open_curve`, `closed_curve`, `region`), `width`, `height`, `black`, `enclosed`, `skeleton`, `stroke_width` |
| `fit_curve(image, ..., degree=3, tol=1, max_ctrl=200, normalize=False)` | `xml` (one `BSpline`), `closed`, `points`, `control_points`, `max_error`, `mean_error`, `converged` |
| `build_patch(image, ..., region="auto", patch_size=0, coarsen="blocks", ...)` | `xml` (`MultiPatch`), `patches`, `region` (`filled`, `outline`), `holes`, `corners`, `max_error`, `min_det_j`, `barrier_applied` |

`build_patch` accepts every patch option of the command line in snake case (`min_hole`, `corner_angle`, `corner_scale`, `corner_fit_tol`, `corner_window`, `barrier`, `max_boundary_angle`, `max_edge_turn`, `pairing`). The module links its own G+Smo; do not import it in the same process as `pygismo`. Barrier optimization failures are reported on stderr (`gsWarn`).

## Tests

```bash
ctest --test-dir build --output-on-failure
```

With `P2S_PYTHON` on, CTest also runs the Python tests in `tests/python/`.

The wrapper `.claude/skills/pixel-to-curves/pixel-to-curves.sh <image> [output.xml]` builds the program if needed and runs it.

## Project structure

```
.
├── CMakeLists.txt     # Build configuration
├── data/              # Sample images
├── external/stb/      # stb_image.h (image loading)
├── external/CDT/      # CDT (constrained Delaunay triangulation)
├── src/               # Library p2s and the executable
│   ├── main.cpp       # Command line interface
│   ├── pipeline.*     # Curve and patch pipelines, XML output (CLI and Python)
│   ├── classify.*     # Open curve, closed curve or region
│   ├── image.*        # Load and binarize the image
│   ├── skeleton.*     # Thinning to a 1-pixel centreline
│   ├── trace.*        # Order the pixels into a polyline
│   ├── boundary.*     # Region boundary and corner detection
│   ├── fit.*          # Adaptive B-spline fit
│   ├── triangulate.*  # Constrained Delaunay triangulation (CDT wrapper)
│   ├── quadlayout.*   # Triangles to a conforming quad layout
│   └── multipatch.*   # Coons patches from boundary and layout curves
├── python/            # Python module (pybind11, optional)
└── tests/             # One test per module (CTest), Python tests in tests/python/
```

## Contributing

Please write code comments and commit messages in English.
