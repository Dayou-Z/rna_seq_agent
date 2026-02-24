# Skills Index (Aligned with AGENT.md)

This folder contains reusable local skills aligned with `AGENT.md`.

## Skills
- `rnaseq-governance/`
  - Agent behavior, approval gate, minimal-change policy, execution safety.
- `rnaseq-contracts/`
  - Manifest/sample-sheet/reference/output/schema contracts.
- `rnaseq-run-workflow/`
  - End-to-end run workflow: create run, execute pipeline, produce figures.
- `rnaseq-plotting/`
  - Figure generation workflow and input/output assumptions.
- `rnaseq-audit-migration/`
  - Logging/audit policy, pitfalls, migration checklist.

## Usage
When a task matches one of the above scopes, open the corresponding `SKILL.md` first and follow it as the primary local procedure.

## Trigger Matrix
Use this matrix to select the primary skill by task type.

| Task Type | Primary Skill | Secondary Skill (Optional) |
|---|---|---|
| Approval-gated execution, safety checks, minimal-change edits | `rnaseq-governance` | `rnaseq-audit-migration` |
| Manifest/sample_sheet validation, output/schema/path contracts | `rnaseq-contracts` | `rnaseq-governance` |
| New run creation, run command construction, end-to-end run procedure | `rnaseq-run-workflow` | `rnaseq-contracts` |
| Figure generation, plotting input checks, figure output troubleshooting | `rnaseq-plotting` | `rnaseq-contracts` |
| Change logging, run summary policy, migration readiness review | `rnaseq-audit-migration` | `rnaseq-governance` |

### Selection Rule
1. Pick one primary skill based on the dominant task objective.
2. Add at most one secondary skill only if needed.
3. If task scope changes mid-way, explicitly switch skill and state why.
