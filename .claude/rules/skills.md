# Rules for skills
 
## Location
 
- `.claude/skills/<kebab-name>/SKILL.md`
- Folder name and `name` field are identical.
- Supporting files (scripts, templates, references) live in the skill folder.
 
## Frontmatter
 
```yaml
---
name: <kebab-name>
description: <What the skill does>. Use when <concrete triggers>.
---
```
 
- `description` drives activation: state the purpose and typical user phrasings.
- If confusion is likely, state when the skill does **not** apply.
 
## Content
 
- Sections: Inputs, Steps, Output, Checks.
- Numbered steps in the imperative, each unambiguously executable.
- Name the conditions for aborting or asking back.
- Move long references into separate files and link them.
 
## Boundaries
 
- Do not repeat content from `CLAUDE.md` or `.claude/rules/`; reference it.
- One skill, one task.
- Before creating a skill, check whether an existing one can be extended.
 
## Checklist
 
- [ ] Path and `name` match
- [ ] `description` contains purpose and triggers
- [ ] Steps are executable without extra knowledge
- [ ] No duplication
