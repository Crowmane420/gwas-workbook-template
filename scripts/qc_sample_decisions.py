#!/usr/bin/env python3
"""Combine PLINK missingness, heterozygosity, and KING relatedness into sample QC decisions."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import pandas as pd


def read_plink_table(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep=r"\s+", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    return df


def sample_key(fid: str, iid: str) -> str:
    return f"{fid}\t{iid}"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smiss", required=True)
    parser.add_argument("--het", required=True)
    parser.add_argument("--kin0", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--missingness-threshold", type=float, default=0.10)
    parser.add_argument("--het-sd", type=float, default=3.0)
    parser.add_argument("--kinship-threshold", type=float, default=0.177)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    smiss = read_plink_table(Path(args.smiss))
    het = read_plink_table(Path(args.het))
    kin = read_plink_table(Path(args.kin0)) if Path(args.kin0).stat().st_size else pd.DataFrame()

    smiss["FID"] = smiss["FID"].astype(str)
    smiss["IID"] = smiss["IID"].astype(str)
    smiss["F_MISS"] = pd.to_numeric(smiss["F_MISS"], errors="coerce")
    smiss["key"] = [sample_key(f, i) for f, i in zip(smiss["FID"], smiss["IID"])]

    het["FID"] = het["FID"].astype(str)
    het["IID"] = het["IID"].astype(str)
    het["F"] = pd.to_numeric(het["F"], errors="coerce")
    het["key"] = [sample_key(f, i) for f, i in zip(het["FID"], het["IID"])]

    qc = smiss[["FID", "IID", "key", "F_MISS"]].merge(het[["key", "F"]], on="key", how="left")
    qc["FAIL_MISSINGNESS"] = qc["F_MISS"] > args.missingness_threshold

    eligible_het = qc.loc[~qc["FAIL_MISSINGNESS"], "F"].dropna()
    het_mean = float(eligible_het.mean()) if len(eligible_het) else float("nan")
    het_sd = float(eligible_het.std(ddof=1)) if len(eligible_het) > 1 else float("nan")
    lower = het_mean - args.het_sd * het_sd
    upper = het_mean + args.het_sd * het_sd
    qc["FAIL_HET"] = (qc["F"] < lower) | (qc["F"] > upper)

    miss_by_key = dict(zip(qc["key"], qc["F_MISS"]))
    fail_related: set[str] = set()
    related_rows = []

    if not kin.empty:
        kin.columns = [c.lstrip("#") for c in kin.columns]
        kin["KINSHIP"] = pd.to_numeric(kin["KINSHIP"], errors="coerce")
        for _, row in kin.sort_values("KINSHIP", ascending=False).iterrows():
            if row["KINSHIP"] <= args.kinship_threshold:
                continue
            k1 = sample_key(str(row["FID1"]), str(row["IID1"]))
            k2 = sample_key(str(row["FID2"]), str(row["IID2"]))
            related_rows.append(row)
            if k1 in fail_related or k2 in fail_related:
                continue
            m1 = miss_by_key.get(k1, 0.0)
            m2 = miss_by_key.get(k2, 0.0)
            fail_related.add(k1 if m1 >= m2 else k2)

    qc["FAIL_RELATEDNESS"] = qc["key"].isin(fail_related)
    qc["FAIL_ANY"] = qc["FAIL_MISSINGNESS"] | qc["FAIL_HET"] | qc["FAIL_RELATEDNESS"]

    qc.drop(columns=["key"]).to_csv(out_dir / "sample_qc_summary.tsv", sep="\t", index=False)

    fail_any = qc.loc[qc["FAIL_ANY"], ["FID", "IID"]]
    pass_any = qc.loc[~qc["FAIL_ANY"], ["FID", "IID"]]
    fail_any.to_csv(out_dir / "samples_fail_any.txt", sep="\t", index=False, header=False)
    pass_any.to_csv(out_dir / "samples_pass_qc.txt", sep="\t", index=False, header=False)

    if related_rows:
        pd.DataFrame(related_rows).to_csv(out_dir / "related_pairs_over_threshold.tsv", sep="\t", index=False)

    report = [
        "Sample-level QC decisions",
        f"missingness_threshold: {args.missingness_threshold}",
        f"heterozygosity_rule: mean +/- {args.het_sd} SD among missingness-pass samples",
        f"kinship_threshold: {args.kinship_threshold}",
        f"n_samples_total: {len(qc)}",
        f"fail_missingness: {int(qc['FAIL_MISSINGNESS'].sum())}",
        f"fail_heterozygosity: {int(qc['FAIL_HET'].sum())}",
        f"fail_relatedness: {int(qc['FAIL_RELATEDNESS'].sum())}",
        f"fail_any: {int(qc['FAIL_ANY'].sum())}",
        f"pass_all: {int((~qc['FAIL_ANY']).sum())}",
        f"het_mean: {het_mean}",
        f"het_sd: {het_sd}",
        f"het_lower_bound: {lower}",
        f"het_upper_bound: {upper}",
    ]
    (out_dir / "sample_qc_decisions.txt").write_text("\n".join(report) + "\n", encoding="utf-8")
    print(f"[done] Wrote sample QC outputs to {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

