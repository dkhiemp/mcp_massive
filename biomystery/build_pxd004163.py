#!/usr/bin/env python3
"""Build and audit an anonymized PXD004163 protein matrix.

This script runs only in the temporary BioMystery build branch. Solver-facing
files contain no original treatment names, TMT labels, accessions, or source
filenames.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
import urllib.request

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent
WORK = ROOT / "work"
OUT = ROOT / "out"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

SOURCE_URL = (
    "https://ftp.ebi.ac.uk/pride-archive/2016/06/PXD004163/"
    "Yan_miR_Protein_table.flatprottable.txt"
)
SOURCE_FILE = WORK / "protein_source.txt"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def download(url: str, path: Path) -> None:
    req = urllib.request.Request(url, headers={"User-Agent": "BioMystery-audit/1.0"})
    with urllib.request.urlopen(req, timeout=300) as response, path.open("wb") as out:
        while True:
            chunk = response.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)


def main() -> None:
    if not SOURCE_FILE.exists():
        download(SOURCE_URL, SOURCE_FILE)

    source_size = SOURCE_FILE.stat().st_size
    source_sha256 = sha256(SOURCE_FILE)
    df = pd.read_csv(SOURCE_FILE, sep="\t", low_memory=False)

    # The DEqMS vignette defines the ten reporter channels as R columns
    # seq(15, 33, 2), i.e. these zero-based positions in pandas.
    quant_cols = list(df.columns[14:33:2])
    if len(quant_cols) != 10:
        raise RuntimeError(f"Expected ten reporter columns, found {len(quant_cols)}")

    q_candidates = [c for c in df.columns if c == "miR.FASP_q.value"]
    if len(q_candidates) != 1:
        raise RuntimeError(f"Cannot resolve protein-level FDR column: {q_candidates}")
    q_col = q_candidates[0]

    gene_candidates = [c for c in df.columns if c == "Protein.accession"]
    if len(gene_candidates) != 1:
        raise RuntimeError(f"Cannot resolve protein/gene identifier column: {gene_candidates}")
    gene_col = gene_candidates[0]

    # Find a PSM-count column for quality-aware secondary analyses without
    # carrying the original study prefix into the final file.
    psm_candidates = [
        c for c in df.columns
        if "psm" in c.lower() and "q.value" not in c.lower()
    ]

    q = pd.to_numeric(df[q_col], errors="coerce")
    keep = q < 0.01
    sub = df.loc[keep, [gene_col] + quant_cols].copy()
    for c in quant_cols:
        sub[c] = pd.to_numeric(sub[c], errors="coerce")
        sub.loc[sub[c] <= 0, c] = np.nan
    sub = sub.dropna(subset=quant_cols)
    sub[gene_col] = sub[gene_col].astype(str).str.strip()
    sub = sub[sub[gene_col].ne("") & sub[gene_col].ne("nan")]
    sub = sub.drop_duplicates(subset=[gene_col], keep="first")

    # Preserve the channel order documented by the experimental design, but
    # replace all identifying labels with neutral sample IDs.
    sample_ids = [f"sample{i:02d}" for i in range(1, 11)]
    anonymous_groups = [
        "control",          # original channel 1
        "perturbation_1",   # original channel 2
        "perturbation_2",   # original channel 3
        "perturbation_3",   # original channel 4
        "control",          # original channel 5
        "perturbation_2",   # original channel 6
        "perturbation_3",   # original channel 7
        "control",          # original channel 8
        "perturbation_1",   # original channel 9
        "perturbation_2",   # original channel 10
    ]

    raw = sub.set_index(gene_col)[quant_cols].copy()
    raw.columns = sample_ids
    log2 = np.log2(raw)

    # Protein table values are already channel-median centered in the source
    # workflow; retain that representation and report medians as an audit.
    medians = log2.median(axis=0).to_dict()

    group_map = pd.DataFrame({"sample_id": sample_ids, "group": anonymous_groups})
    groups = sorted(g for g in set(anonymous_groups) if g != "control")
    control_cols = group_map.loc[group_map.group == "control", "sample_id"].tolist()
    control_mean = log2[control_cols].mean(axis=1)
    logfc = {}
    for group in groups:
        cols = group_map.loc[group_map.group == group, "sample_id"].tolist()
        logfc[group] = log2[cols].mean(axis=1) - control_mean
    logfc_df = pd.DataFrame(logfc)

    pearson = logfc_df.corr(method="pearson")
    spearman = logfc_df.corr(method="spearman")

    # Rank-overlap controls: compare the most down-regulated proteins at
    # several cutoffs so the inferred pair is not an artifact of one threshold.
    overlap = {}
    for n in (100, 250, 500, 1000):
        sets = {g: set(logfc_df[g].nsmallest(min(n, len(logfc_df))).index) for g in groups}
        rows = []
        for i, a in enumerate(groups):
            for b in groups[i + 1:]:
                inter = len(sets[a] & sets[b])
                union = len(sets[a] | sets[b])
                rows.append({
                    "group_a": a,
                    "group_b": b,
                    "n": n,
                    "intersection": inter,
                    "jaccard": inter / union if union else None,
                })
        overlap[str(n)] = rows

    # Write solver-facing files.
    final_matrix = raw.reset_index().rename(columns={gene_col: "gene_symbol"})
    final_matrix.to_csv(OUT / "protein_matrix.tsv", sep="\t", index=False, float_format="%.8g")
    group_map.to_csv(OUT / "sample_groups.tsv", sep="\t", index=False)

    # Internal-only evidence and provenance.
    logfc_df.to_csv(OUT / "internal_logfc.tsv", sep="\t", index_label="gene_symbol")
    pearson.to_csv(OUT / "internal_pearson.tsv", sep="\t")
    spearman.to_csv(OUT / "internal_spearman.tsv", sep="\t")

    diagnostics = {
        "source_url": SOURCE_URL,
        "source_filename": SOURCE_FILE.name,
        "source_size_bytes": source_size,
        "source_sha256": source_sha256,
        "dataframe_shape_original": list(df.shape),
        "all_columns": list(df.columns),
        "quant_columns_original": quant_cols,
        "protein_fdr_column": q_col,
        "gene_column": gene_col,
        "psm_column_candidates": psm_candidates,
        "filtered_unique_complete_proteins": int(len(raw)),
        "sample_median_log2": medians,
        "pearson_logfc": pearson.to_dict(),
        "spearman_logfc": spearman.to_dict(),
        "top_downregulated_overlap": overlap,
        "solver_files": {
            "protein_matrix.tsv": {
                "size_bytes": (OUT / "protein_matrix.tsv").stat().st_size,
                "sha256": sha256(OUT / "protein_matrix.tsv"),
            },
            "sample_groups.tsv": {
                "size_bytes": (OUT / "sample_groups.tsv").stat().st_size,
                "sha256": sha256(OUT / "sample_groups.tsv"),
            },
        },
    }
    (OUT / "diagnostics.json").write_text(json.dumps(diagnostics, indent=2), encoding="utf-8")

    print(json.dumps({
        "source_size_bytes": source_size,
        "source_sha256": source_sha256,
        "original_shape": list(df.shape),
        "filtered_proteins": len(raw),
        "quant_columns": quant_cols,
        "pearson": pearson.round(4).to_dict(),
        "spearman": spearman.round(4).to_dict(),
        "overlap": overlap,
    }, indent=2))


if __name__ == "__main__":
    main()
