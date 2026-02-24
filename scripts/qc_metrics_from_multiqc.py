#!/usr/bin/env python3
"""Build a fixed-schema qc_metrics.tsv from MultiQC data files."""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
from collections import defaultdict
from typing import Dict, Iterable, List, Optional, Tuple

SCHEMA = [
    "sample_id",
    "total_sequences",
    "gc_percent",
    "duplication_percent",
    "mean_sequence_length",
    "fastqc_overall",
]

ALIAS_MAP = {
    "total_sequences": [
        "total_sequences",
        "totalsequences",
        "totalreads",
        "reads",
        "sequences",
        "fastqctotal_sequences",
        "fastqctotalsequences",
    ],
    "gc_percent": [
        "gc_percent",
        "gc",
        "percentgc",
        "gcpct",
        "gccontent",
    ],
    "duplication_percent": [
        "duplication_percent",
        "duplication",
        "dups",
        "pctdups",
        "percentdups",
        "percentduplicates",
        "duplicatepercent",
        "sequenceduplicationlevels",
        "fastqcpercent_duplicates",
    ],
    "mean_sequence_length": [
        "mean_sequence_length",
        "avg_sequence_length",
        "averagesequencelength",
        "sequencelength",
        "meanlength",
    ],
    "fastqc_overall": [
        "fastqc_overall",
        "fastqcoverall",
        "fastqcstatus",
        "overall_fastqc",
        "overallstatus",
    ],
}


def norm(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", name.lower())


def metric_candidates(headers: Iterable[str]) -> Dict[str, Optional[str]]:
    by_norm = {norm(h): h for h in headers if h}
    out: Dict[str, Optional[str]] = {}
    for metric, aliases in ALIAS_MAP.items():
        found = None
        for alias in aliases:
            if alias in by_norm:
                found = by_norm[alias]
                break
        if found is None:
            for h in headers:
                hn = norm(h)
                if metric == "fastqc_overall" and "fastqc" in hn and (
                    "overall" in hn or "status" in hn
                ):
                    found = h
                    break
                if metric == "duplication_percent" and "duplicat" in hn and (
                    "percent" in hn or "pct" in hn
                ):
                    found = h
                    break
                if metric == "gc_percent" and (hn == "gc" or ("gc" in hn and "percent" in hn)):
                    found = h
                    break
                if metric == "total_sequences" and (
                    ("total" in hn and ("sequence" in hn or "read" in hn))
                    or hn in {"reads", "sequences"}
                ):
                    found = h
                    break
                if metric == "mean_sequence_length" and "length" in hn and (
                    "mean" in hn or "average" in hn or "sequence" in hn
                ):
                    found = h
                    break
        out[metric] = found
    return out


def parse_general_stats(path: str) -> Tuple[List[str], List[Dict[str, str]]]:
    with open(path, "r", encoding="utf-8") as fh:
        raw_lines = [ln.rstrip("\n") for ln in fh if ln.strip()]

    if not raw_lines:
        return [], []

    lines = [ln for ln in raw_lines if not ln.startswith("##")]
    if not lines:
        return [], []

    header_idx = None
    for i, ln in enumerate(lines):
        if "sample" in ln.lower() and ("\t" in ln or "," in ln):
            header_idx = i
            break
    if header_idx is None:
        for i, ln in enumerate(lines):
            if not ln.startswith("#") and ("\t" in ln or "," in ln):
                header_idx = i
                break
    if header_idx is None:
        return [], []

    content = lines[header_idx:]
    delim = "\t" if "\t" in content[0] else ","
    reader = csv.DictReader(content, delimiter=delim)
    headers = reader.fieldnames or []
    rows = [{(k or "").strip(): (v or "").strip() for k, v in row.items()} for row in reader]
    return headers, rows


def parse_multiqc_json(path: str) -> Dict[str, Dict[str, str]]:
    with open(path, "r", encoding="utf-8") as fh:
        data = json.load(fh)

    merged: Dict[str, Dict[str, str]] = defaultdict(dict)
    sections = data.get("report_general_stats_data", [])
    if isinstance(sections, list):
        for section in sections:
            if not isinstance(section, dict):
                continue
            for sample_id, metrics in section.items():
                if isinstance(metrics, dict):
                    for k, v in metrics.items():
                        merged[str(sample_id)][str(k)] = "" if v is None else str(v)

    return merged


def value_or_na(value: Optional[str]) -> str:
    if value is None:
        return "NA"
    v = str(value).strip()
    if not v:
        return "NA"
    return v


def build_rows_from_general(headers: List[str], rows: List[Dict[str, str]]) -> List[Dict[str, str]]:
    if not headers or not rows:
        return []

    sample_col = None
    priority = ["Sample", "sample", "sample_name", "Sample Name", "id"]
    for col in priority:
        if col in headers:
            sample_col = col
            break
    if sample_col is None and headers:
        sample_col = headers[0]

    cands = metric_candidates(headers)

    out_rows: List[Dict[str, str]] = []
    for row in rows:
        sid = value_or_na(row.get(sample_col, ""))
        if sid == "NA":
            continue
        out = {"sample_id": sid}
        for metric in SCHEMA[1:]:
            col = cands.get(metric)
            out[metric] = value_or_na(row.get(col, "") if col else None)
        out_rows.append(out)
    return out_rows


def build_rows_from_json(merged: Dict[str, Dict[str, str]]) -> List[Dict[str, str]]:
    if not merged:
        return []

    all_headers = set()
    for metrics in merged.values():
        all_headers.update(metrics.keys())

    cands = metric_candidates(all_headers)

    out_rows: List[Dict[str, str]] = []
    for sid in sorted(merged.keys()):
        metrics = merged[sid]
        out = {"sample_id": value_or_na(sid)}
        for metric in SCHEMA[1:]:
            key = cands.get(metric)
            out[metric] = value_or_na(metrics.get(key, "") if key else None)
        out_rows.append(out)
    return out_rows


def write_tsv(out_path: str, rows: List[Dict[str, str]]) -> None:
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=SCHEMA, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: value_or_na(row.get(k)) for k in SCHEMA})


def main() -> int:
    ap = argparse.ArgumentParser(description="Generate qc_metrics.tsv from MultiQC data files")
    ap.add_argument("--outdir", required=True, help="Pipeline output directory root")
    args = ap.parse_args()

    outdir = os.path.abspath(args.outdir)
    data_dir = os.path.join(outdir, "qc", "multiqc", "multiqc_data")
    out_path = os.path.join(outdir, "qc", "qc_metrics.tsv")

    rows: List[Dict[str, str]] = []

    gs_path = os.path.join(data_dir, "multiqc_general_stats.txt")
    json_path = os.path.join(data_dir, "multiqc_data.json")

    if os.path.exists(gs_path):
        headers, parsed_rows = parse_general_stats(gs_path)
        rows = build_rows_from_general(headers, parsed_rows)
    elif os.path.exists(json_path):
        merged = parse_multiqc_json(json_path)
        rows = build_rows_from_json(merged)

    write_tsv(out_path, rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
