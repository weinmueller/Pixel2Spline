# Pixel2Spline

From black-and-white images to 2D spline multipatch geometries, built on [G+Smo](https://github.com/gismo/gismo).

The goal is to help users create new geometries using G+Smo.

> **Status:** early stage. A single black curve in an image can be fitted with a B-spline, and a region with four corners can be turned into one B-spline patch; decomposition into several patches is not implemented yet.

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

With `--patch` the program reads a single region, either filled black or drawn as a closed outline (detected automatically), detects its corners, fits the four sides with B-splines and builds a Coons patch, written as a G+Smo multipatch (`quad.xml`). The region must have exactly four corners. The options above apply, plus:

| Option | Default | Meaning |
|---|---|---|
| `-p, --patch` | off | Build a patch instead of fitting a curve |
| `-r, --region` | auto | Region drawn as `auto`, `fill` or `outline` |
| `-a, --corner-angle` | 30 | Min turning angle of a corner in degrees |
| `-w, --corner-window` | 8 | Corner detection window in boundary points |
| `--barrier` | off | Optimize the interior with `gsBarrierPatch` |

## Tests

```bash
ctest --test-dir build --output-on-failure
```

The wrapper `.claude/skills/pixel-to-curves/pixel-to-curves.sh <image> [output.xml]` builds the program if needed and runs it.

## Project structure

```
.
├── CMakeLists.txt     # Build configuration
├── data/              # Sample images
├── external/stb/      # stb_image.h (image loading)
├── src/               # Library p2s and the executable
│   ├── main.cpp       # Command line interface
│   ├── image.*        # Load and binarize the image
│   ├── skeleton.*     # Thinning to a 1-pixel centreline
│   ├── trace.*        # Order the pixels into a polyline
│   ├── boundary.*     # Region boundary and corner detection
│   ├── fit.*          # Adaptive B-spline fit
│   └── multipatch.*   # Coons patch from four boundary curves
└── tests/             # One test per module (CTest)
```

## Contributing

Please write code comments and commit messages in English.
