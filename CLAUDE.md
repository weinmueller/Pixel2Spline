# CLAUDE.md
 
## Overview
 
Pixel2Spline aims to turn black-and-white images into 2D spline multipatch geometries: boundary detection, spline approximation, multipatch construction. It is written in C++, built with CMake (3.16 or newer) and uses G+Smo as an external library. Implemented so far: fitting one black curve in an image with a B-spline (`pixel2spline`), a conforming Coons multipatch for a region with or without holes (`pixel2spline --patch`), classification of what an image shows (`--auto`) and an optional Python module (`python/`, `-DP2S_PYTHON=ON`).
 
## Build and test
 
Local G+Smo build: `~/dev/gismo/build`.

```bash
cmake -S . -B build -Dgismo_DIR=/path/to/gismo/build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/pixel2spline -i data/open_curve.png -o out   # writes out.xml
./build/pixel2spline --patch -i data/quad_filled.png -o patch
ctest --test-dir build --output-on-failure
# Python module: see README.md (build dir build-python, venv .venv with pybind11)
```

- Tests: one executable per module in `tests/` (CTest, helpers in `tests/check.h`); visual check with `data/*.png`
- Lint: TODO (none configured)
 
## Structure
 
| Path | Content |
|---|---|
| `src/` | C++ sources, built as library `p2s` |
| `tests/` | Module tests; `tests/python/` for the Python module |
| `python/` | pybind11 module `pixel2spline` (optional target) |
| `external/stb/` | Vendored `stb_image.h` (v2.34) |
| `external/CDT/` | Vendored CDT 2.1.0 (constrained Delaunay, MPL-2.0) |
| `data/` | Sample images |
| `CMakeLists.txt` | Build configuration |
| `.claude/knowledges/` | Background on algorithms; code comments stay short |
| `.claude/rules/` | Binding rules per artifact type |
| `.claude/skills/<kebab-name>/SKILL.md` | Skills |
| `.claude/agents/<kebab-name>.md` | Subagents |
| `plans/NNN-<kebab-name>.md` | Implementation plans |
 
## Workflow: plan first, then implement
 
1. Clarify the task; briefly ask about open points.
2. Create a plan under `plans/` or update an existing one.
3. Present the plan and wait for approval.
4. Implement step by step; record deviations in the plan.
5. Verify and set the status.
 
Only trivial changes without any effect on behavior (typos, formatting, single links) may skip the plan.
 
## Rules
 
- Skills: `.claude/rules/skills.md`
- Subagents: `.claude/rules/agents.md`
- Plans: `.claude/rules/plans.md`
 
New artifacts are created by the `create-artifact` skill.
 
## Conventions
 
- Rules, skills, agents and plans: English, concise, precise, non-redundant; file names in kebab-case.
- Code follows the existing conventions of this project.
- Each rule lives in exactly one place; reference it elsewhere.
- CLAUDE.md stays under 150 lines; details belong in rules or skills.
- Never overwrite existing files without asking.
