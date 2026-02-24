#!/usr/bin/env python3
import argparse
import csv
import os
import sys
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser(description="Gene-level aggregation from Salmon quant.sf files.")
    p.add_argument("--outdir", required=True, help="Run output directory containing quant/<sample_id>/quant.sf")
    p.add_argument("--tx2gene", required=True, help="tx2gene TSV with at least transcript_id and gene_id")
    p.add_argument("--sample_sheet", required=True, help="sample sheet TSV with required column: id")
    return p.parse_args()


def detect_columns(header):
    lower = [h.strip().lower() for h in header]

    tx_alias = {"transcript_id", "transcript", "tx", "tx_id", "target_id", "name"}
    gene_alias = {"gene_id", "gene", "gene_name"}

    tx_idx = None
    gene_idx = None
    for i, col in enumerate(lower):
        if tx_idx is None and col in tx_alias:
            tx_idx = i
        if gene_idx is None and col in gene_alias:
            gene_idx = i

    if tx_idx is not None and gene_idx is not None:
        return tx_idx, gene_idx, True

    # Fallback: treat as no-header two-column file.
    return 0, 1, False


def load_tx2gene(path):
    tx2gene = {}
    with open(path, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        rows = [row for row in reader if row and any(c.strip() for c in row)]

    if not rows:
        raise ValueError("tx2gene is empty")

    first = rows[0]
    if len(first) < 2:
        raise ValueError("tx2gene must have at least 2 columns")

    tx_idx, gene_idx, has_header = detect_columns(first)
    data_rows = rows[1:] if has_header else rows

    for row in data_rows:
        if len(row) <= max(tx_idx, gene_idx):
            continue
        tx = row[tx_idx].strip()
        gene = row[gene_idx].strip()
        if tx and gene:
            tx2gene[tx] = gene

    if not tx2gene:
        raise ValueError("No valid transcript->gene mappings found in tx2gene")

    return tx2gene


def load_samples(sample_sheet):
    with open(sample_sheet, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames is None or "id" not in reader.fieldnames:
            raise ValueError("sample_sheet must include column: id")
        samples = [row["id"].strip() for row in reader if row.get("id", "").strip()]

    if not samples:
        raise ValueError("No samples found in sample_sheet")

    return samples


def read_quant(quant_path):
    with open(quant_path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        needed = {"Name", "TPM", "NumReads"}
        if reader.fieldnames is None or not needed.issubset(set(reader.fieldnames)):
            raise ValueError(f"quant.sf missing required columns in {quant_path}; need Name,TPM,NumReads")

        rows = []
        for row in reader:
            tx_name = row["Name"].split("|", 1)[0].strip()
            rows.append((tx_name, float(row["TPM"]), float(row["NumReads"])))
    return rows


def fmt(v):
    return f"{v:.6f}".rstrip("0").rstrip(".") if isinstance(v, float) else str(v)


def write_matrix(path, genes, samples, data):
    with open(path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["gene_id"] + samples)
        for gene in genes:
            writer.writerow([gene] + [fmt(data[s].get(gene, 0.0)) for s in samples])


def main():
    args = parse_args()

    tx2gene = load_tx2gene(args.tx2gene)
    samples = load_samples(args.sample_sheet)

    matrices_dir = os.path.join(args.outdir, "matrices")
    os.makedirs(matrices_dir, exist_ok=True)

    counts_by_sample = {}
    tpm_by_sample = {}
    all_genes = set()

    for sid in samples:
        quant_path = os.path.join(args.outdir, "quant", sid, "quant.sf")
        if not os.path.exists(quant_path):
            raise FileNotFoundError(f"quant.sf not found for sample {sid}: {quant_path}")

        counts = defaultdict(float)
        tpm = defaultdict(float)

        sum_tx_reads = 0.0
        sum_gene_counts = 0.0
        dropped_tx_count = 0
        dropped_tx_reads = 0.0
        mapped_tx = 0
        total_tx = 0

        for tx, tx_tpm, tx_reads in read_quant(quant_path):
            total_tx += 1
            sum_tx_reads += tx_reads
            gene = tx2gene.get(tx)
            if gene is None:
                dropped_tx_count += 1
                dropped_tx_reads += tx_reads
                continue
            mapped_tx += 1
            counts[gene] += tx_reads
            tpm[gene] += tx_tpm

        sum_gene_counts = sum(counts.values())
        diff = sum_tx_reads - sum_gene_counts

        counts_by_sample[sid] = dict(counts)
        tpm_by_sample[sid] = dict(tpm)
        all_genes.update(counts.keys())
        all_genes.update(tpm.keys())

        coverage = (mapped_tx / total_tx) if total_tx else 0.0
        print(
            f"sample={sid} sum_tx_reads={sum_tx_reads:.6f} "
            f"sum_gene_counts={sum_gene_counts:.6f} diff={diff:.6f} "
            f"dropped_tx_reads={dropped_tx_reads:.6f} dropped_tx_count={dropped_tx_count} "
            f"mapped_tx={mapped_tx} total_tx={total_tx} coverage={coverage:.4f}"
        )
        print(
            f"[drop-log] sample={sid} dropped_tx_count={dropped_tx_count}",
            file=sys.stderr,
        )

    genes = sorted(all_genes)

    counts_out = os.path.join(matrices_dir, "gene_counts.tsv")
    tpm_out = os.path.join(matrices_dir, "gene_tpm.tsv")

    write_matrix(counts_out, genes, samples, counts_by_sample)
    write_matrix(tpm_out, genes, samples, tpm_by_sample)

    print(f"matrix=gene_counts.tsv dims={len(genes)}x{len(samples)}")
    print(f"matrix=gene_tpm.tsv dims={len(genes)}x{len(samples)}")


if __name__ == "__main__":
    main()
