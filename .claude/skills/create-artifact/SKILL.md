---
name: create-artifact
description: Creates a new skill, subagent or implementation plan according to the project rules. Use when the user wants to create, add or draft a skill, agent or plan. Not for changes to existing artifacts.
---
 
# create-artifact
 
## Inputs
 
| Type | Rule file | Required information |
|---|---|---|
| Skill | `.claude/rules/skills.md` | Purpose, triggers, procedure, output |
| Agent | `.claude/rules/agents.md` | Role, triggers, tools, return format |
| Plan | `.claude/rules/plans.md` | Goal, scope, verification |
 
## Steps
 
1. Derive the type from the request; ask if ambiguous.
2. Read the matching rule file.
3. Check existing artifacts for overlap and name conflicts. If found, propose extending; overwrite nothing.
4. Resolve missing required information in at most three short questions, asked together. Do not ask about what can be inferred; state it as an assumption.
5. Choose a kebab-case name; for plans, pick the next free number.
6. Create the file according to the rule file. A request for a plan permits only drafting it, not implementing it.
7. For skills and agents, follow the workflow in `CLAUDE.md`: if more than one file is affected, create a plan first.
8. Compare against the rule file's checklist or layout and fix defects.
 
## Output
 
- Path of the new file
- Assumptions made
- Open points
