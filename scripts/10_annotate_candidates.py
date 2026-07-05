#!/usr/bin/env python3
"""Map lead/significant SNPs to genes within a fixed window using a GFF3 file."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys
from urllib.parse import unquote

import pandas as pd


def parse_attributes(attr: str) -> dict[str, str]:
    values = {}
    for part in attr.split(";"):
        if "=" not in part:
            continue
        key, value = part.split("=", 1)
        values[key] = unquote(value)
    return values


def read_gff(path: Path) -> pd.DataFrame:
    rows = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            chrom, source, feature, start, end, score, strand_score, strand, attrs = fields
            if feature != "gene":
                continue
            parsed = parse_attributes(attrs)
            gene_id = parsed.get("ID") or parsed.get("gene_id") or parsed.get("Name") or ""
            gene_symbol = parsed.get("Name") or parsed.get("gene") or gene_id
            product = parsed.get("product") or parsed.get("description") or ""
            rows.append(
                {
                    "gene_chrom": chrom,
                    "gene_start": int(start),
                    "gene_end": int(end),
                    "strand": strand,
                    "gene_id": gene_id,
                    "gene_symbol": gene_symbol,
                    "product": product,
                    "attributes": attrs,
                }
            )
    return pd.DataFrame(rows)


def snp_position_columns(df: pd.DataFrame) -> tuple[str, str]:
    chrom_candidates = ["CHROM", "#CHROM", "chrom", "top_chrom"]
    pos_candidates = ["POS", "pos", "top_pos"]
    chrom_col = next((c for c in chrom_candidates if c in df.columns), None)
    pos_col = next((c for c in pos_candidates if c in df.columns), None)
    if chrom_col is None or pos_col is None:
        raise SystemExit("SNP table must contain CHROM/POS or top_chrom/top_pos columns")
    return chrom_col, pos_col


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snps", required=True, help="significant_snps.tsv or top-hit table")
    parser.add_argument("--gff", required=True, help="GFF3 gene annotation")
    parser.add_argument("--window-bp", type=int, default=100000)
    parser.add_argument("--de-table", default="", help="Optional DE table with gene_symbol column")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    snps = pd.read_csv(args.snps, sep="\t", dtype=str)
    genes = read_gff(Path(args.gff))
    chrom_col, pos_col = snp_position_columns(snps)
    snps[pos_col] = pd.to_numeric(snps[pos_col], errors="coerce")

    rows = []
    for _, snp in snps.dropna(subset=[pos_col]).iterrows():
        chrom = str(snp[chrom_col])
        pos = int(snp[pos_col])
        nearby = genes.loc[
            (genes["gene_chrom"] == chrom)
            & (genes["gene_end"] >= pos - args.window_bp)
            & (genes["gene_start"] <= pos + args.window_bp)
        ].copy()
        for _, gene in nearby.iterrows():
            if gene["gene_start"] <= pos <= gene["gene_end"]:
                distance = 0
                relation = "inside_gene"
            elif pos < gene["gene_start"]:
                distance = gene["gene_start"] - pos
                relation = "upstream_or_left_window"
            else:
                distance = pos - gene["gene_end"]
                relation = "downstream_or_right_window"
            row = snp.to_dict()
            row.update(gene.to_dict())
            row["distance_bp"] = distance
            row["relation_to_snp"] = relation
            rows.append(row)

    out = pd.DataFrame(rows)
    if args.de_table and Path(args.de_table).exists() and not out.empty:
        de = pd.read_csv(args.de_table, sep="\t", dtype=str)
        if "gene_symbol" in de.columns:
            out = out.merge(de, on="gene_symbol", how="left", suffixes=("", "_de"))

    output_path = Path(args.out)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(output_path, sep="\t", index=False)
    print(f"[done] Wrote {output_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

