# Pixel2Spline

From black-and-white images to 2D spline multipatch geometries, built on [G+Smo](https://github.com/gismo/gismo).

The goal is to help users create new geometries using G+Smo.

> **Status:** early project skeleton. So far it contains only a G+Smo smoke test; the image-to-multipatch pipeline is not implemented yet.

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
./build/pixel2spline
```

The current program creates a B-spline unit square as a multipatch, prints it, and writes it to `square.xml` in the working directory.

## Project structure

```
.
├── CMakeLists.txt   # Build configuration
├── square.xml       # Sample output of the smoke test
└── src/
    └── main.cpp     # G+Smo smoke test
```

## Contributing

Please write code comments and commit messages in English.
