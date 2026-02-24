# Skill: RNA-seq Contracts

## Purpose
Enforce repository contracts from `AGENT.md` Section C.

## Manifest Contract
Required:
- `run.run_id`
- `run.seed`
- `paths.outdir`
- `paths.sample_sheet`
- `references.salmon_index`
- `references.tx2gene`
- `analysis.de_method`
- `analysis.contrast`

Recommended:
- `run.project_id`

Resolution behavior:
- Flat params supported and take precedence.
- Nested params as fallback.
- `run.project_id` fallback inferred from `dirname(paths.outdir)`.

## Sample Sheet Contract
Required non-empty TSV columns:
- `id`, `condition`, `replicate`, `fastq_1`, `fastq_2`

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

## Schema Contract
- DE columns: `gene, log2FC, pvalue, padj, baseMean`
- QC columns: `sample_id, total_sequences, gc_percent, duplication_percent, mean_sequence_length, fastqc_overall`
