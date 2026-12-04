# Rules for plans
 
## Location
 
- `plans/NNN-<kebab-name>.md`
- `NNN`: sequential, three digits; never reuse numbers.
 
## Layout
 
```markdown
# NNN – <Title>
 
**Status:** Draft
 
## Context
Starting point, goal, non-goals.
 
## Steps
- [ ] 1. <step with affected files>
 
## Risks
| Risk | Mitigation |
|---|---|
 
## Verification / Tests
- [ ] <testable criterion, command if applicable>
 
## Open points
```
 
## Status
 
`Draft` → `Approved` → `In progress` → `Done`; possible at any time: `Rejected` (with reason).
 
- `Approved` requires the user's consent.
- `Done` only once all verification items are met.
- Tick off completed steps immediately.
- Significant changes to goal or approach require new approval.
