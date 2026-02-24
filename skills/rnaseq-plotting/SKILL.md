# Skill: RNA-seq Plotting

## Purpose
Generate standard figures aligned to `AGENT.md` and `README.md`.

## Inputs
- `OUTDIR/qc/qc_metrics.tsv`
- `OUTDIR/matrices/gene_tpm.tsv`
- `OUTDIR/downstream/de/de_results.tsv`
- sample sheet with at least `id, condition`

## Commands
```bash
python analysis/plots/fig_01_qc_overview.py --outdir <OUTDIR> --sample_sheet <SHEET> --seed <SEED>
python analysis/plots/fig_02_pca.py --outdir <OUTDIR> --sample_sheet <SHEET> --seed <SEED>
python analysis/plots/fig_03_volcano.py --outdir <OUTDIR> --sample_sheet <SHEET> --seed <SEED>
```

## Outputs
- `OUTDIR/figures/FIG_01_QC_OVERVIEW.png`
- `OUTDIR/figures/FIG_02_PCA.png`
- `OUTDIR/figures/FIG_03_VOLCANO.png`

## Notes
- If QC columns are partially missing, figure 1 should annotate missing metrics.
- Volcano assumes `gene/log2FC/padj` columns exist.
