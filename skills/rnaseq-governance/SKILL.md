# Skill: RNA-seq Governance

## Purpose
Apply agent operating rules defined in `AGENT.md` Section F.

## Rules
1. Before edits or executions, provide:
   - Plan
   - Commands to run
   - Files to change
2. Wait for explicit approval (`Approved`) before write/execute phases when user requests gated execution.
3. Keep changes minimal and targeted.
4. Avoid modifying unrelated files.
5. Avoid heavy compute/download unless explicitly requested.
6. For high-impact actions (mass delete, mass move, compression), state scope first.
7. Preserve reproducibility by writing change logs.

## Default Output Style
- Concise, factual, actionable.
- Include file paths and exact command intent.
