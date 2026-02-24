#!/usr/bin/env python3
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


EXPECTED_COLS = [
    "sample_id",
    "total_sequences",
    "gc_percent",
    "duplication_percent",
    "mean_sequence_length",
    "fastqc_overall",
]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", required=True)
    p.add_argument("--sample_sheet", required=True)
    p.add_argument("--seed", required=True, type=int)
    args = p.parse_args()

    np.random.seed(args.seed)

    qc_path = os.path.join(args.outdir, "qc", "qc_metrics.tsv")
    fig_dir = os.path.join(args.outdir, "figures")
    out_png = os.path.join(fig_dir, "FIG_01_QC_OVERVIEW.png")

    qc = pd.read_csv(qc_path, sep="\t")
    meta = pd.read_csv(args.sample_sheet, sep="\t")

    if "id" not in meta.columns or "condition" not in meta.columns:
        raise ValueError("sample_sheet must contain columns: id, condition")

    for col in EXPECTED_COLS:
        if col not in qc.columns:
            qc[col] = pd.NA

    merged = qc.merge(meta[["id", "condition"]], left_on="sample_id", right_on="id", how="left")

    numeric_metrics = ["total_sequences", "gc_percent", "duplication_percent", "mean_sequence_length"]
    status_metric = "fastqc_overall"

    for c in numeric_metrics:
        merged[c] = pd.to_numeric(merged[c], errors="coerce")

    conditions = merged["condition"].fillna("Unknown").astype(str)
    unique_cond = sorted(conditions.unique())
    cmap = plt.get_cmap("tab10")
    color_map = {c: cmap(i % 10) for i, c in enumerate(unique_cond)}

    fig, axes = plt.subplots(2, 3, figsize=(16, 8))
    axes = axes.ravel()

    missing_notes = []
    x = np.arange(len(merged))

    for i, metric in enumerate(numeric_metrics):
        ax = axes[i]
        series = merged[metric]
        if series.notna().sum() == 0:
            ax.axis("off")
            ax.text(0.5, 0.5, f"{metric}\nmetric missing", ha="center", va="center", fontsize=10)
            missing_notes.append(metric)
            continue

        for cond in unique_cond:
            idx = conditions == cond
            ax.scatter(x[idx], series[idx], s=40, label=cond, color=color_map[cond], alpha=0.9)

        ax.set_title(metric)
        ax.set_xticks(x)
        ax.set_xticklabels(merged["sample_id"].astype(str), rotation=45, ha="right")
        ax.grid(alpha=0.3)

    ax_status = axes[4]
    status = merged[status_metric].fillna("NA").astype(str)
    status_counts = status.value_counts(dropna=False)
    if status.replace("NA", "").str.strip().eq("").all() or status.eq("NA").all():
        ax_status.axis("off")
        ax_status.text(0.5, 0.5, "fastqc_overall\nmetric missing", ha="center", va="center", fontsize=10)
        missing_notes.append(status_metric)
    else:
        ax_status.bar(status_counts.index, status_counts.values, color="#4C72B0")
        ax_status.set_title("fastqc_overall")
        ax_status.set_ylabel("count")
        ax_status.tick_params(axis="x", rotation=30)

    ax_legend = axes[5]
    ax_legend.axis("off")
    y0 = 1.0
    for cond in unique_cond:
        ax_legend.scatter([], [], color=color_map[cond], label=cond)
    ax_legend.legend(loc="upper left", frameon=False, title="condition")

    title = "FIG_01_QC_OVERVIEW"
    if missing_notes:
        title += f" | metric missing: {', '.join(missing_notes)}"
    fig.suptitle(title, fontsize=14)
    fig.tight_layout(rect=[0, 0, 1, 0.95])

    os.makedirs(fig_dir, exist_ok=True)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
