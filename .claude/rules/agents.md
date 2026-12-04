# Rules for subagents
 
## Location
 
- `.claude/agents/<kebab-name>.md`
- File name and `name` field are identical.
 
## Frontmatter
 
```yaml
---
name: <kebab-name>
description: <Role>. Use when <triggers>.
tools: Read, Grep, Glob
---
```
 
- Always list `tools` explicitly; without the field the agent inherits all tools.
- Grant only the minimum. Justify `Write`, `Edit` and `Bash` in the body.
 
## System prompt
 
- **Role:** exactly one clearly bounded responsibility.
- **Task:** expected inputs and approach.
- **Limits:** what the agent does not do.
- The agent does not know the conversation history; name the context it needs.
 
## Return format
 
```markdown
## Result
<key statement>
 
## Findings
- <file:line> – <finding>
 
## Open points
- <question or risk, otherwise "none">
```
 
Other formats are allowed but must be defined in the agent file.
 
## Checklist
 
- [ ] Path and `name` match
- [ ] Role can be described in one sentence
- [ ] Tool list is minimal
- [ ] Return format is defined
