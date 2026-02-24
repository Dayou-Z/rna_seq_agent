#!/usr/bin/env python3
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


EPS = 1e-300


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", required=True)
    p.add_argument("--sample_sheet", required=True)
    p.add_argument("--seed", required=True, type=int)
    p.add_argument("--padj", type=float, default=0.05)
    p.add_argument("--lfc", type=float, default=1.0)
    p.add_argument("--label_top_n", type=int, default=15)
    args = p.parse_args()

    np.random.seed(args.seed)

    de_path = os.path.join(args.outdir, "downstream", "de", "de_results.tsv")
    fig_dir = os.path.join(args.outdir, "figures")
    out_png = os.path.join(fig_dir, "FIG_03_VOLCANO.png")

    de = pd.read_csv(de_path, sep="\t")
    required = ["gene", "log2FC", "padj"]
    missing = [c for c in required if c not in de.columns]
    if missing:
        raise ValueError(f"de_results.tsv missing required columns: {missing}")

    de["log2FC"] = pd.to_numeric(de["log2FC"], errors="coerce")
    de["padj"] = pd.to_numeric(de["padj"], errors="coerce")

    de = de.dropna(subset=["log2FC", "padj"]).copy()
    if de.empty:
        raise ValueError("No valid rows for volcano plot after numeric conversion")

    de.loc[de["padj"] <= 0, "padj"] = EPS
    de["neglog10_padj"] = -np.log10(de["padj"])

    sig = (de["padj"] <= args.padj) & (de["log2FC"].abs() >= args.lfc)
    up = sig & (de["log2FC"] > 0)
    down = sig & (de["log2FC"] < 0)
    other = ~sig

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(de.loc[other, "log2FC"], de.loc[other, "neglog10_padj"], s=12, color="#bdbdbd", alpha=0.7, label="not_significant")
    ax.scatter(de.loc[up, "log2FC"], de.loc[up, "neglog10_padj"], s=14, color="#d73027", alpha=0.85, label="up")
    ax.scatter(de.loc[down, "log2FC"], de.loc[down, "neglog10_padj"], s=14, color="#4575b4", alpha=0.85, label="down")

    ax.axhline(-np.log10(max(args.padj, EPS)), color="black", linestyle="--", linewidth=1)
    ax.axvline(args.lfc, color="black", linestyle="--", linewidth=1)
    ax.axvline(-args.lfc, color="black", linestyle="--", linewidth=1)

    rank_df = de.copy()
    rank_df["abs_log2FC"] = rank_df["log2FC"].abs()
    rank_df = rank_df.sort_values(["padj", "abs_log2FC"], ascending=[True, False])
    top = rank_df.head(max(0, args.label_top_n))
    for _, r in top.iterrows():
        ax.text(r["log2FC"], r["neglog10_padj"], str(r["gene"]), fontsize=7, alpha=0.9)

    ax.set_xlabel("log2FC")
    ax.set_ylabel("-log10(padj)")
    ax.set_title("FIG_03_VOLCANO")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)

    fig.tight_layout()
    os.makedirs(fig_dir, exist_ok=True)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
