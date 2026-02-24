# RNA-seq Agent (Salmon-only, PE-only)

## Repository Layout (Operational)
- Source code and tool configs stay at root-level folders:
  - `analysis/`, `scripts/`, `envs/`, `conf/`
- Sequencing input data is centralized at:
  - `input_data/<project_id>/fastq/`
  - optional: `input_data/<project_id>/sra_cache/`
- Runtime data and outputs:
  - `runs/` for independent run folders (manifest/sample_sheet/logs/out)
  - `runs/template/` as the scaffold for new runs
  - `work/` and `.nextflow/` for Nextflow runtime cache
  - `logs/traces/` for archived trace files
  - `logs/changes/` for human-readable code/refactor change logs
- New run layout preference:
  - `runs/<run_folder>/manifest.yaml`
  - `runs/<run_folder>/sample_sheet.tsv`
  - `runs/<run_folder>/logs/`
  - `runs/<run_folder>/out/`

## Run Logging Convention
- At the end of each run, produce:
  - chat summary
  - `runs/<...>/<run_id>/logs/run_summary.md`
- For code/refactor updates, add one human-readable entry under:
  - `logs/changes/YYYY-MM-DD_<topic>.md`

## Implementation Status
Pipeline wiring and core analysis steps are implemented and runnable for local runs:
- QC via FastQC + MultiQC
- Quantification via Salmon
- Gene-level matrix aggregation via tx2gene
- tximport-based summarization
- Differential expression via DESeq2 / edgeR / limma
- Standalone plotting scripts for QC/PCA/Volcano

## Required Process Names
Implemented with exact names:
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

## Manifest-driven Runs
Each run is defined by one YAML manifest (Nextflow `-params-file`).

Template file:
- `runs/template/manifest.yaml`

Required minimal fields:
```yaml
run:
  run_id: "YYYY-MM-DD_batchXXX"
  project_id: "run_folder_name"
  seed: 123456
paths:
  outdir: "runs/run_folder_name/out"
  sample_sheet: "runs/run_folder_name/sample_sheet.tsv"
references:
  salmon_index: "/ABS/PATH/TO/SALMON_INDEX/"
  tx2gene: "/ABS/PATH/TO/tx2gene.tsv"
analysis:
  de_method: "DESeq2"   # edgeR | DESeq2 | limma
  contrast: ["treated", "control"]
```

## Parameter Entry Modes
`main.nf` supports two equivalent parameter entry modes:

1. CLI flat parameters
```bash
nextflow run main.nf -preview \
  --run_id tmp \
  --seed 1 \
  --outdir /tmp/rna_seq_agent_step25/out \
  --sample_sheet /tmp/rna_seq_agent_step25/sample_sheet.tsv \
  --salmon_index /tmp/rna_seq_agent_step25/salmon_index \
  --tx2gene /tmp/rna_seq_agent_step25/refs/tx2gene.tsv \
  --de_method DESeq2 \
  --contrast treated,control
```

2. Nested params-file manifest (`run/paths/references/analysis`)
```bash
nextflow run main.nf -preview \
  -params-file runs/template/manifest.yaml
```

The pipeline resolves flat keys first, then falls back to nested keys:
- `run_id` -> `run.run_id`
- `project_id` -> `run.project_id` (if missing, inferred from `dirname(paths.outdir)`)
- `seed` -> `run.seed`
- `outdir` -> `paths.outdir`
- `sample_sheet` -> `paths.sample_sheet`
- `salmon_index` -> `references.salmon_index`
- `tx2gene` -> `references.tx2gene`
- `de_method` -> `analysis.de_method`
- `contrast` -> `analysis.contrast`

## Sample Sheet Spec (PE-only)
TSV required columns:
- `id`
- `condition`
- `replicate`
- `fastq_1`
- `fastq_2`

Example template:
- `runs/template/sample_sheet.tsv`

## Output Layout
`paths.outdir` controls the run output root, typically `runs/<run_folder>/out`.

Pipeline writes:
- `outdir/qc/fastqc/`
- `outdir/qc/multiqc/`
- `outdir/qc/qc_metrics.tsv`
- `outdir/qc/multiqc/qc_metrics.tsv`
- `outdir/quant/<sample_id>/quant.sf`
- `outdir/matrices/gene_counts.tsv`
- `outdir/matrices/gene_tpm.tsv`
- `outdir/downstream/tximport/`
- `outdir/downstream/de/`
- `outdir/versions/seed.txt`
- `outdir/versions/versions.txt`

## Plotting (Step4.1)
Three standalone plotting scripts are provided for iterative figure tuning:
- `analysis/plots/fig_01_qc_overview.py`
- `analysis/plots/fig_02_pca.py`
- `analysis/plots/fig_03_volcano.py`

Common CLI:
```bash
python analysis/plots/<script>.py --outdir <OUTDIR> --sample_sheet <sample_sheet.tsv> --seed 1
```

Volcano extra CLI options:
```bash
python analysis/plots/fig_03_volcano.py \
  --outdir <OUTDIR> \
  --sample_sheet <sample_sheet.tsv> \
  --seed 1 \
  --padj 0.05 \
  --lfc 1.0 \
  --label_top_n 15
```

Input file conventions (read from `OUTDIR`):
- QC metrics: `OUTDIR/qc/qc_metrics.tsv`
- TPM matrix: `OUTDIR/matrices/gene_tpm.tsv` (`gene_id` rows, `sample_id` columns)
- DE results: `OUTDIR/downstream/de/de_results.tsv` (`gene, log2FC, pvalue, padj, baseMean`)
- Sample metadata: `--sample_sheet` (must include at least `id, condition`)

Output figures (fixed names):
- `OUTDIR/figures/FIG_01_QC_OVERVIEW.png`
- `OUTDIR/figures/FIG_02_PCA.png`
- `OUTDIR/figures/FIG_03_VOLCANO.png`

Notes:
- `FIG_01_QC_OVERVIEW` skips all-NA metrics and annotates `metric missing` in the figure.
- `FIG_02_PCA` uses `log1p(TPM)`, removes all-zero genes, then selects top variance genes (up to 2000) before PCA.
- `FIG_03_VOLCANO` uses `x=log2FC`, `y=-log10(padj)`, and replaces non-positive `padj` with `1e-300`.

## QC Metrics Table
- `qc_metrics.tsv` is generated from MultiQC data files under:
  - `outdir/qc/multiqc/multiqc_data/multiqc_general_stats.txt` (preferred)
  - `outdir/qc/multiqc/multiqc_data/multiqc_data.json` (fallback)
- Fixed output schema (tab-separated):
  - `sample_id, total_sequences, gc_percent, duplication_percent, mean_sequence_length, fastqc_overall`
- Missing metrics or unavailable modules are filled with `NA`.

## Matrix Aggregation
- `scripts/merge_salmon.py` performs gene-level aggregation using `tx2gene`.
- Required `tx2gene` input must provide transcript-to-gene mapping (at least two columns).
- Unmapped transcripts are dropped and reported in script logs.

## TXIMPORT
- `EXP_TXIMPORT` now runs real `tximport` via `scripts/tximport.R` (pure R).
- Input quant files are expected at `OUTDIR/quant/<sample_id>/quant.sf`.
- `tx2gene` is required for transcript-to-gene summarization.
- Outputs:
  - `OUTDIR/downstream/tximport/txi.rds`
  - `OUTDIR/downstream/tximport/tximport_summary.tsv`

## Differential Expression
- `EXP_DE` runs real differential expression via `scripts/de.R`.
- Supported methods: `DESeq2`, `edgeR`, `limma` (voom).
- Output table schema is fixed:
  - `gene, log2FC, pvalue, padj, baseMean`
- `baseMean` behavior:
  - `DESeq2`: real `baseMean`
  - `edgeR` / `limma`: `NA` (to keep column meaning consistent across methods)

## Dry-run / Syntax Check
Set Nextflow version target if needed:
```bash
export NXF_VER=25.10.4
```

Preview graph / parse check (no real execution):
```bash
nextflow run main.nf -preview -params-file runs/template/manifest.yaml
```

For local dry run you must replace template manifest paths with existing local files/dirs.
