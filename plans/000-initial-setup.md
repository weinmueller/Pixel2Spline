# 000 – Initial Claude Code setup

**Status:** Done

## Context
The repository had no `CLAUDE.md`, `.claude/` or `plans/`. Goal: install the meta setup (rules, `create-artifact` skill, plans). Non-goals: changes to source code or build configuration.

## Steps
- [x] 1. Inspect the repository
- [x] 2. Create `CLAUDE.md` and fill its placeholders
- [x] 3. Create `.claude/rules/{skills,agents,plans}.md`
- [x] 4. Create `.claude/skills/create-artifact/SKILL.md`
- [x] 5. Create this plan

## Risks
| Risk | Mitigation |
|---|---|
| Build commands in `CLAUDE.md` are untested | Marked `TODO` until run against a built G+Smo |

## Verification / Tests
- [x] `CLAUDE.md` is under 150 lines
- [x] All referenced paths exist (`.claude/agents/` is created with the first agent)
- [x] Frontmatter is valid
- [x] Build commands run successfully (verified 2026-12-09: build, both examples, ctest 6/6)

## Open points
- Resolved: build commands verified.
- Tests exist (CTest, plan 002); lint still TODO in `CLAUDE.md`.
