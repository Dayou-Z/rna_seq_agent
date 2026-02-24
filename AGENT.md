# A. Purpose & Scope
This document defines the operational contract for the RNA-seq agent in this repository and as a migration baseline for new repositories.

Scope:
- Local, paired-end RNA-seq workflow orchestration with Nextflow.
- Run setup, execution guidance, plotting workflow, and audit logging standards.
- Agent interaction rules for safe, minimal, and reviewable changes.

Baseline note:
- Legacy baseline file `agent.md` is missing in this repo.
- `AGENTS.md` is treated as the effective old baseline for KEEP/UPDATE/DROP classification.

# B. Architecture Overview
Core components:
- Pipeline: `main.nf` (DSL2), `nextflow.config`.
- Analysis scripts:
  - `scripts/merge_salmon.py`
  - `scripts/tximport.R`
  - `scripts/de.R`
  - `scripts/qc_metrics_from_multiqc.py`
- Plot scripts:
  - `analysis/plots/fig_01_qc_overview.py`
  - `analysis/plots/fig_02_pca.py`
  - `analysis/plots/fig_03_volcano.py`
- Environments:
  - `envs/nf_base.yaml`
  - `envs/r_analysis.yaml`
  - `envs/py_plots.yaml`

High-level flow:
1. Validate inputs (`FQ_VALIDATE`, `REF_VALIDATE`).
2. QC (`QC_FASTQC`, `QC_MULTIQC`).
3. Quantification (`QUANT_SALMON`).
4. Matrix aggregation (`QUANT_MERGE_GENE_COUNTS`, `QUANT_MERGE_GENE_TPM`).
5. Expression downstream (`EXP_TXIMPORT`, `EXP_DE`).
6. Metadata (`META_VERSIONS`, `META_RUN_SEED`).

# C. Contracts
## Manifest Contract
Required keys (nested form):
- `run.run_id`
- `run.seed`
- `paths.outdir`
- `paths.sample_sheet`
- `references.salmon_index`
- `references.tx2gene`
- `analysis.de_method`
- `analysis.contrast`

Recommended key:
- `run.project_id`

Resolution behavior in `main.nf`:
- Flat params are supported and take precedence.
- Nested params are fallback.
- If `run.project_id` is missing, it is inferred from `dirname(paths.outdir)`.

## Sample Sheet Contract
TSV with required non-empty columns:
- `id`
- `condition`
- `replicate`
- `fastq_1`
- `fastq_2`

## Reference Contract
- `references.salmon_index` must exist and be readable.
- `references.tx2gene` must exist and be non-empty.

## Output Contract
Under `<OUTDIR>`:
- `qc/fastqc/`
- `qc/multiqc/`
- `qc/qc_metrics.tsv`
- `quant/<sample_id>/quant.sf`
- `matrices/gene_counts.tsv`
- `matrices/gene_tpm.tsv`
- `downstream/tximport/txi.rds`
- `downstream/de/de_results.tsv`
- `versions/seed.txt`
- `versions/versions.txt`

## Filename / Schema Contracts
- DE results columns: `gene, log2FC, pvalue, padj, baseMean`
- QC metrics columns: `sample_id, total_sequences, gc_percent, duplication_percent, mean_sequence_length, fastqc_overall`
- Figure outputs:
  - `FIG_01_QC_OVERVIEW.png`
  - `FIG_02_PCA.png`
  - `FIG_03_VOLCANO.png`

# D. Process Naming & Resource Policy
Process names are fixed and must not be renamed:
- `FQ_VALIDATE`
- `REF_VALIDATE`
- `QUANT_SALMON`
- `QUANT_MERGE_GENE_COUNTS`
- `QUANT_MERGE_GENE_TPM`
- `QC_FASTQC`
- `QC_MULTIQC`
- `EXP_TXIMPORT`
- `EXP_DE`
- `META_VERSIONS`
- `META_RUN_SEED`

Resource policy source of truth:
- `nextflow.config` `profile local` + per-process `withName` overrides.

# E. Workflow Usage
## 1) Create a Run
- Copy `runs/template/` to `runs/<RUN_NAME>/`.
- Edit:
  - `runs/<RUN_NAME>/manifest.yaml`
  - `runs/<RUN_NAME>/sample_sheet.tsv`
- Keep sequencing payload outside run directory:
  - `input_data/<PROJECT_ID>/fastq/*.fastq.gz`

## 2) Run Pipeline
Example:
```bash
nextflow run main.nf -profile local -params-file runs/<RUN_NAME>/manifest.yaml
```

Recommended explicit reports:
```bash
nextflow run main.nf -profile local \
  -params-file runs/<RUN_NAME>/manifest.yaml \
  -with-trace runs/<RUN_NAME>/logs/trace.tsv \
  -with-report runs/<RUN_NAME>/logs/report.html \
  -with-timeline runs/<RUN_NAME>/logs/timeline.html
```

## 3) Generate Figures
```bash
python analysis/plots/fig_01_qc_overview.py --outdir <OUTDIR> --sample_sheet <SAMPLE_SHEET> --seed <SEED>
python analysis/plots/fig_02_pca.py --outdir <OUTDIR> --sample_sheet <SAMPLE_SHEET> --seed <SEED>
python analysis/plots/fig_03_volcano.py --outdir <OUTDIR> --sample_sheet <SAMPLE_SHEET> --seed <SEED>
```

# F. Agent Operating Rules
## Approval Gate
Before any write/execute phase, agent should provide:
- Plan
- Commands to run
- Files to change
Then wait for explicit approval (`Approved`).

## Change Policy
- Minimal, targeted changes only.
- Do not modify unrelated files.
- Do not run heavy compute/data-download unless explicitly approved.
- Prefer read-only inspection commands for audits.

## Execution Safety
- For high-impact actions (run deletion, mass move, compression), state intent and scope before execution.
- Preserve reproducibility: record key commands and outputs in logs.

# G. Logging & Audit
## Per-run human-readable log
Required at run completion:
- Chat summary
- `runs/<RUN_NAME>/logs/run_summary.md`

Minimum fields:
- run id
- project id
- manifest path
- sample sheet path
- environment/tools
- success/failure and failing step (if any)
- key outputs
- warnings/fixes

## Code/refactor change log
- Location: `logs/changes/`
- Filename: `YYYY-MM-DD_HHMMSS_<topic>.md` (24h local time)
- Required sections:
  - changed files
  - what changed
  - why changed
  - impact/risk

## Trace/history storage
- Traces: `logs/traces/`
- Nextflow historic logs: `logs/nextflow_history/`

# H. Lessons Learned / Pitfalls
1. MultiQC output dir naming may vary (`multiqc_data` vs `multiqc_report_data`); pipeline must handle both.
2. Salmon transcript IDs and tx2gene IDs may mismatch unless normalized (`ignoreAfterBar`, version stripping).
3. QC metrics path mismatch caused plotting failures historically; now pipeline publishes both `qc/multiqc/qc_metrics.tsv` and `qc/qc_metrics.tsv`.
4. Keeping raw FASTQ inside run directories creates bloat and weakens run isolation; centralized `input_data/` is preferred.
5. Long-running compression/download tasks should be treated as background jobs and monitored explicitly.

## KEEP / UPDATE / DROP from old baseline (`AGENTS.md`)
### KEEP
- Keep root clean and auditable.
- Keep source/tool folders at root-level logical locations.
- Require per-run chat summary and human-readable run summary file.
- Require change logs under `logs/changes/`.
- Store traces outside root clutter.

### UPDATE
- Replaced old run pattern `runs/<dataset>/<run_id>/...` with operationally simpler `runs/<RUN_NAME>/...` + centralized `input_data/`.
- Updated manifest contract to explicitly include `run.project_id` with fallback inference from `paths.outdir` parent.
- Updated QC contract: pipeline now directly publishes `qc/qc_metrics.tsv` (in addition to `qc/multiqc/qc_metrics.tsv`) to match plotting contract.

### DROP
- Any requirement to keep payload FASTQ/SRA inside run directory is deprecated.
- Legacy placeholder script assumptions are deprecated (`de_placeholder.R`, `tximport_placeholder.R` removed).

# I. Migration Checklist
1. Confirm pipeline entry files exist: `main.nf`, `nextflow.config`.
2. Confirm fixed process names unchanged.
3. Confirm manifest parser supports nested + flat params.
4. Confirm sample sheet contract enforced (`id, condition, replicate, fastq_1, fastq_2`).
5. Confirm reference paths are externalized and validated.
6. Confirm `input_data/` strategy for FASTQ/SRA/refs.
7. Confirm run template exists and is usable (`runs/template`).
8. Confirm plotting scripts and expected input/output contracts.
9. Confirm logging/audit directories (`logs/changes`, `logs/traces`, `logs/nextflow_history`).
10. Confirm README and agent policy do not conflict with implementation.

# J. Appendix
## Common Commands
```bash
# preview
nextflow run main.nf -preview -params-file runs/<RUN_NAME>/manifest.yaml

# full local run
nextflow run main.nf -profile local -params-file runs/<RUN_NAME>/manifest.yaml

# figures
python analysis/plots/fig_01_qc_overview.py --outdir <OUTDIR> --sample_sheet <SHEET> --seed <SEED>
python analysis/plots/fig_02_pca.py --outdir <OUTDIR> --sample_sheet <SHEET> --seed <SEED>
python analysis/plots/fig_03_volcano.py --outdir <OUTDIR> --sample_sheet <SHEET> --seed <SEED>
```

## External prompts archival recommendation
If prompt history is not stored in-repo, store in:
- `logs/prompts/YYYY-MM-DD_<topic>.md`
with minimal metadata:
- timestamp, actor, prompt purpose, decision, linked run/change logs.

## Known Documentation-Implementation Risks
- README still contains legacy wording around "Step2 placeholders" that no longer reflects current real tximport/DE implementation.
- README still references removed placeholder script concept in matrix/de sections.
- Template `sample_sheet.tsv` uses host-specific absolute example path (`/home/USER/...`) and should be generalized to placeholders in future doc cleanup.
