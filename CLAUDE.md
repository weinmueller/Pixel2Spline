# CLAUDE.md
 
## Overview
 
Pixel2Spline aims to turn black-and-white images into 2D spline multipatch geometries: boundary detection, spline approximation, multipatch construction. It is written in C++, built with CMake (3.16 or newer) and uses G+Smo as an external library. The pipeline is not implemented yet; `src/main.cpp` is a G+Smo smoke test and `square.xml` is its sample output.
 
## Build and test
 
Taken from `README.md` and `CMakeLists.txt`; TODO: verify by running them against a built G+Smo.

```bash
cmake -S . -B build -Dgismo_DIR=/path/to/gismo/build
cmake --build build
./build/pixel2spline
```

- Tests: TODO (none configured)
- Lint: TODO (none configured)
 
## Structure
 
| Path | Content |
|---|---|
| `src/` | C++ sources |
| `CMakeLists.txt` | Build configuration |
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
