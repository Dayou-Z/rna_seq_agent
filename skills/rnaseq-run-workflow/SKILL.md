# Skill: RNA-seq Run Workflow

## Purpose
Execute standard run workflow from `AGENT.md` Section E.

## Step 1: Create Run
1. Copy `runs/template/` -> `runs/<RUN_NAME>/`.
2. Edit:
   - `runs/<RUN_NAME>/manifest.yaml`
   - `runs/<RUN_NAME>/sample_sheet.tsv`
3. Keep sequencing payload in:
   - `input_data/<PROJECT_ID>/fastq/*.fastq.gz`

## Step 2: Run Pipeline
Example:
```bash
nextflow run main.nf -profile local -params-file runs/<RUN_NAME>/manifest.yaml
```

Recommended with explicit reports:
```bash
nextflow run main.nf -profile local \
  -params-file runs/<RUN_NAME>/manifest.yaml \
  -with-trace runs/<RUN_NAME>/logs/trace.tsv \
  -with-report runs/<RUN_NAME>/logs/report.html \
  -with-timeline runs/<RUN_NAME>/logs/timeline.html
```

## Step 3: Post-run Summary
Create:
- `runs/<RUN_NAME>/logs/run_summary.md`

Minimum fields:
- run id
- project id
- manifest path
- sample sheet path
- environment/tools
- success/failure and failing step
- key outputs
- warnings/fixes
