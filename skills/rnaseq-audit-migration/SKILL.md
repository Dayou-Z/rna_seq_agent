# Skill: RNA-seq Audit & Migration

## Purpose
Apply logging, audit, and migration checks from `AGENT.md` Sections G/H/I/J.

## Audit Logging
- Run summaries: `runs/<RUN_NAME>/logs/run_summary.md`
- Code/refactor logs: `logs/changes/YYYY-MM-DD_<topic>.md`
- Traces archive: `logs/traces/`
- Nextflow history: `logs/nextflow_history/`

## Pitfall Checklist
1. MultiQC output dir naming may vary.
2. tx2gene and Salmon IDs may mismatch unless normalized.
3. Ensure `qc/qc_metrics.tsv` is present for plotting.
4. Keep raw FASTQ outside run folder.
5. Monitor long-running compression/download jobs.

## Migration Checklist (10)
1. `main.nf` and `nextflow.config` exist.
2. Process names unchanged.
3. Flat+nested params parsing works.
4. Sample sheet contract enforced.
5. Reference path validation present.
6. `input_data/` strategy present.
7. `runs/template` usable.
8. Plot scripts and contracts aligned.
9. Audit directories present.
10. README and AGENT policy consistent with implementation.

## External Prompt Archival (if prompts not in repo)
Store in:
- `logs/prompts/YYYY-MM-DD_<topic>.md`
Include:
- timestamp, actor, prompt purpose, decision, linked run/change logs.
