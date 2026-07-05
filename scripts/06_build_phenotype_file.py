#!/usr/bin/env python3
"""Build a PLINK phenotype file from a .fam file, samples.tsv, and phenotypes.tsv."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import pandas as pd


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fam", required=True, help="PLINK .fam file after sample QC")
    parser.add_argument("--samples", required=True, help="samples.tsv")
    parser.add_argument("--phenotypes", required=True, help="phenotypes.tsv")
    parser.add_argument("--traits", required=True, help="Comma-separated trait names")
    parser.add_argument("--out", required=True, help="Output phenotype TSV")
    args = parser.parse_args()

    traits = [t.strip() for t in args.traits.split(",") if t.strip()]
    if not traits:
        raise SystemExit("No traits provided")

    fam = pd.read_csv(
        args.fam,
        sep=r"\s+",
        names=["FID", "IID", "PAT", "MAT", "SEX", "PHENO"],
        dtype=str,
    )
    samples = pd.read_csv(args.samples, sep="\t", dtype=str).fillna("")
    phenotypes = pd.read_csv(args.phenotypes, sep="\t", dtype=str).fillna("NA")

    missing_trait_cols = sorted(set(traits) - set(phenotypes.columns))
    if missing_trait_cols:
        raise SystemExit(f"Phenotype table missing trait columns: {', '.join(missing_trait_cols)}")

    merged = fam[["FID", "IID"]].merge(
        samples[["sample_id", "phenotype_id"]],
        left_on="IID",
        right_on="sample_id",
        how="left",
    ).merge(
        phenotypes[["phenotype_id"] + traits],
        on="phenotype_id",
        how="left",
    )

    out = merged[["FID", "IID"] + traits].fillna("NA")
    for trait in traits:
        out[trait] = pd.to_numeric(out[trait], errors="coerce")
    out = out.where(pd.notnull(out), "NA")

    output_path = Path(args.out)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(output_path, sep="\t", index=False)

    coverage = ["Phenotype coverage"]
    coverage.append(f"n_samples_in_fam: {len(fam)}")
    for trait in traits:
        coverage.append(f"{trait}_nonmissing: {(out[trait] != 'NA').sum()}")
    (output_path.with_suffix(".coverage.txt")).write_text("\n".join(coverage) + "\n", encoding="utf-8")

    print(f"[done] Wrote {output_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

