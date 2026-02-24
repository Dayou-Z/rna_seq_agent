#!/usr/bin/env python3
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", required=True)
    p.add_argument("--sample_sheet", required=True)
    p.add_argument("--seed", required=True, type=int)
    args = p.parse_args()

    np.random.seed(args.seed)

    tpm_path = os.path.join(args.outdir, "matrices", "gene_tpm.tsv")
    fig_dir = os.path.join(args.outdir, "figures")
    out_png = os.path.join(fig_dir, "FIG_02_PCA.png")

    meta = pd.read_csv(args.sample_sheet, sep="\t")
    if "id" not in meta.columns or "condition" not in meta.columns:
        raise ValueError("sample_sheet must contain columns: id, condition")

    tpm = pd.read_csv(tpm_path, sep="\t")
    gene_col = tpm.columns[0]
    expr = tpm.set_index(gene_col)

    common_samples = [s for s in expr.columns if s in set(meta["id"].astype(str))]
    if len(common_samples) < 2:
        raise ValueError("Need at least 2 overlapping samples between gene_tpm.tsv columns and sample_sheet id")

    expr = expr[common_samples].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    log_expr = np.log1p(expr)

    keep_nonzero = (log_expr.sum(axis=1) > 0)
    filtered = log_expr.loc[keep_nonzero]
    if filtered.shape[0] == 0:
        raise ValueError("No non-zero genes after filtering")

    variances = filtered.var(axis=1)
    top_n = min(2000, filtered.shape[0])
    selected = filtered.loc[variances.sort_values(ascending=False).head(top_n).index]

    X = selected.T.values
    X = X - X.mean(axis=0, keepdims=True)

    U, S, Vt = np.linalg.svd(X, full_matrices=False)
    scores = U[:, :2] * S[:2]

    ev = (S ** 2) / max(1, (X.shape[0] - 1))
    evr = ev / ev.sum() if ev.sum() > 0 else np.zeros_like(ev)
    pc1_var = float(evr[0] * 100) if evr.size > 0 else 0.0
    pc2_var = float(evr[1] * 100) if evr.size > 1 else 0.0

    plot_df = pd.DataFrame({"id": common_samples, "PC1": scores[:, 0], "PC2": scores[:, 1]})
    plot_df = plot_df.merge(meta[["id", "condition"]], on="id", how="left")
    plot_df["condition"] = plot_df["condition"].fillna("Unknown").astype(str)

    conds = sorted(plot_df["condition"].unique())
    cmap = plt.get_cmap("tab10")
    color_map = {c: cmap(i % 10) for i, c in enumerate(conds)}

    fig, ax = plt.subplots(figsize=(8, 6))
    for c in conds:
        sub = plot_df[plot_df["condition"] == c]
        ax.scatter(sub["PC1"], sub["PC2"], s=60, label=c, color=color_map[c], alpha=0.9)
        for _, r in sub.iterrows():
            ax.text(r["PC1"], r["PC2"], str(r["id"]), fontsize=8, alpha=0.8)

    ax.set_xlabel(f"PC1 ({pc1_var:.1f}% var)")
    ax.set_ylabel(f"PC2 ({pc2_var:.1f}% var)")
    ax.set_title("FIG_02_PCA")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, title="condition")

    fig.tight_layout()
    os.makedirs(fig_dir, exist_ok=True)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
