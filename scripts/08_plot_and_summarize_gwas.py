#!/usr/bin/env python3
"""Create Manhattan/QQ plots and summary tables from PLINK2 .glm.linear files."""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2


def read_gwas(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep=r"\s+")
    df.columns = [c.lstrip("#") for c in df.columns]
    if "TEST" in df.columns:
        df = df.loc[df["TEST"] == "ADD"].copy()
    df["P"] = pd.to_numeric(df["P"], errors="coerce")
    df["POS"] = pd.to_numeric(df["POS"], errors="coerce")
    return df.dropna(subset=["P", "POS"])


def infer_trait(path: Path) -> str:
    match = re.search(r"\.([^./]+)\.glm\.linear$", path.name)
    return match.group(1) if match else path.stem


def infer_dataset(path: Path) -> str:
    name = path.name.lower()
    if "strict" in name:
        return "strict"
    if "primary" in name:
        return "primary"
    return "unknown"


def genomic_lambda(p_values: pd.Series) -> float:
    p = p_values[(p_values > 0) & (p_values <= 1)].astype(float)
    if len(p) == 0:
        return float("nan")
    chisq = chi2.isf(p, 1)
    return float(np.nanmedian(chisq) / 0.454936423119572)


def manhattan(df: pd.DataFrame, title: str, output: Path, bonf: float, gws: float) -> None:
    plot_df = df[["CHROM", "POS", "P"]].dropna().copy()
    plot_df = plot_df[(plot_df["P"] > 0) & (plot_df["P"] <= 1)]
    chroms = list(dict.fromkeys(plot_df["CHROM"].astype(str)))
    offsets = {}
    cursor = 0
    ticks = []
    labels = []
    xs = []
    colors = []
    palette = ["#2f4b7c", "#a05195"]
    for idx, chrom in enumerate(chroms):
        chrom_df = plot_df.loc[plot_df["CHROM"].astype(str) == chrom]
        offsets[chrom] = cursor
        xs.extend((chrom_df["POS"] + cursor).tolist())
        colors.extend([palette[idx % 2]] * len(chrom_df))
        ticks.append(cursor + chrom_df["POS"].max() / 2)
        labels.append(chrom)
        cursor += int(chrom_df["POS"].max()) + 1_000_000
    y = -np.log10(plot_df["P"].to_numpy())

    fig, ax = plt.subplots(figsize=(12, 5))
    ax.scatter(xs, y, s=3, c=colors, alpha=0.65, linewidths=0)
    ax.axhline(-np.log10(bonf), color="#c43c39", linewidth=1, label="Bonferroni")
    ax.axhline(-np.log10(gws), color="#4f7f3f", linewidth=1, linestyle="--", label="p < 5e-8")
    ax.set_title(title)
    ax.set_xlabel("Chromosome/scaffold")
    ax.set_ylabel("-log10(P)")
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, rotation=90, fontsize=7)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(output, dpi=200)
    plt.close(fig)


def qqplot(p_values: pd.Series, title: str, output: Path) -> None:
    p = np.sort(p_values[(p_values > 0) & (p_values <= 1)].astype(float).to_numpy())
    expected = -np.log10(np.arange(1, len(p) + 1) / (len(p) + 1))
    observed = -np.log10(p)
    lim = max(expected.max(), observed.max()) * 1.02

    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(expected, observed, s=5, alpha=0.55)
    ax.plot([0, lim], [0, lim], color="#333333", linewidth=1)
    ax.set_title(title)
    ax.set_xlabel("Expected -log10(P)")
    ax.set_ylabel("Observed -log10(P)")
    fig.tight_layout()
    fig.savefig(output, dpi=200)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gwas-dir", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--gws-threshold", type=float, default=5e-8)
    args = parser.parse_args()

    gwas_dir = Path(args.gwas_dir)
    out_dir = Path(args.out_dir)
    plot_dir = out_dir / "plots"
    sig_dir = out_dir / "significant_snps"
    plot_dir.mkdir(parents=True, exist_ok=True)
    sig_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    top_rows = []
    significant_frames = []

    for path in sorted(gwas_dir.glob("*.glm.linear")):
        df = read_gwas(path)
        if df.empty:
            continue
        trait = infer_trait(path)
        dataset = infer_dataset(path)
        n_tests = int(df["P"].notna().sum())
        bonf = args.alpha / n_tests
        fdr_cutoff = "NA"
        top = df.loc[df["P"].idxmin()]

        sig = df.loc[(df["P"] <= bonf) | (df["P"] <= args.gws_threshold)].copy()
        if not sig.empty:
            sig.insert(0, "trait", trait)
            sig.insert(0, "dataset", dataset)
            sig.insert(0, "result_file", path.name)
            sig["bonf_threshold"] = bonf
            sig["signif_bonf"] = sig["P"] <= bonf
            sig["signif_gws_5e_8"] = sig["P"] <= args.gws_threshold
            sig.to_csv(sig_dir / f"{path.stem}.significant.tsv", sep="\t", index=False)
            significant_frames.append(sig)

        manhattan_path = plot_dir / f"{path.stem}.manhattan.png"
        qq_path = plot_dir / f"{path.stem}.qq.png"
        manhattan(df, f"{dataset} {trait}", manhattan_path, bonf, args.gws_threshold)
        qqplot(df["P"], f"{dataset} {trait}", qq_path)

        rows.append(
            {
                "result_file": path.name,
                "dataset": dataset,
                "trait": trait,
                "n_tests": n_tests,
                "bonf_threshold": bonf,
                "lambda_gc": genomic_lambda(df["P"]),
                "bonf_hits": int((df["P"] <= bonf).sum()),
                "hits_p_lt_5e_8": int((df["P"] <= args.gws_threshold).sum()),
                "top_p": float(top["P"]),
                "manhattan_plot": str(manhattan_path),
                "qq_plot": str(qq_path),
            }
        )
        top_rows.append(
            {
                "result_file": path.name,
                "dataset": dataset,
                "trait": trait,
                "top_chrom": top["CHROM"],
                "top_pos": int(top["POS"]),
                "top_id": top.get("ID", "NA"),
                "top_a1": top.get("A1", "NA"),
                "top_obs_ct": top.get("OBS_CT", "NA"),
                "top_beta": top.get("BETA", "NA"),
                "top_se": top.get("SE", "NA"),
                "top_p": float(top["P"]),
            }
        )

    pd.DataFrame(rows).to_csv(out_dir / "gwas_summary.tsv", sep="\t", index=False)
    pd.DataFrame(top_rows).to_csv(out_dir / "gwas_top_hits.tsv", sep="\t", index=False)
    if significant_frames:
        pd.concat(significant_frames, ignore_index=True).to_csv(
            out_dir / "significant_snps.tsv", sep="\t", index=False
        )
    print(f"[done] Wrote summaries and plots to {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

