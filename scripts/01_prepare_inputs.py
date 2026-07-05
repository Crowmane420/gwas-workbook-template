#!/usr/bin/env python3
"""Validate project inputs and create analysis manifests.

Inputs:
  - config/project.yaml
  - samples.tsv with sample_id, fastq_r1, fastq_r2, phenotype_id, include
  - phenotypes.tsv with phenotype_id and one or more trait columns

Outputs:
  - results/metadata/alignment_manifest.tsv
  - results/metadata/sample_phenotype_map.tsv
  - results/metadata/input_validation_report.txt
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import pandas as pd
import yaml


REQUIRED_SAMPLE_COLUMNS = {"sample_id", "fastq_r1", "fastq_r2", "phenotype_id", "include"}
REQUIRED_PHENO_COLUMNS = {"phenotype_id"}


def read_config(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def as_bool(value: object) -> bool:
    return str(value).strip().lower() not in {"0", "false", "no", "n", ""}


def require_columns(table: pd.DataFrame, required: set[str], table_name: str) -> None:
    missing = sorted(required - set(table.columns))
    if missing:
        raise SystemExit(f"{table_name} is missing required columns: {', '.join(missing)}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/project.yaml", help="Project YAML config")
    parser.add_argument("--check-files", action="store_true", help="Fail if FASTQs/reference are missing")
    args = parser.parse_args()

    config_path = Path(args.config)
    cfg = read_config(config_path)
    paths = cfg["paths"]

    samples_path = Path(paths["samples_tsv"])
    phenotypes_path = Path(paths["phenotypes_tsv"])
    reference_fasta = Path(paths["reference_fasta"])
    output_dir = Path(paths["output_dir"])
    metadata_dir = output_dir / "metadata"
    metadata_dir.mkdir(parents=True, exist_ok=True)

    samples = pd.read_csv(samples_path, sep="\t", dtype=str).fillna("")
    phenotypes = pd.read_csv(phenotypes_path, sep="\t", dtype=str).fillna("")

    require_columns(samples, REQUIRED_SAMPLE_COLUMNS, str(samples_path))
    require_columns(phenotypes, REQUIRED_PHENO_COLUMNS, str(phenotypes_path))

    samples["include_bool"] = samples["include"].map(as_bool)
    included = samples.loc[samples["include_bool"]].copy()

    duplicate_ids = included.loc[included["sample_id"].duplicated(), "sample_id"].tolist()
    if duplicate_ids:
        raise SystemExit(f"Duplicate included sample_id values: {', '.join(sorted(set(duplicate_ids)))}")

    duplicate_pheno_ids = phenotypes.loc[phenotypes["phenotype_id"].duplicated(), "phenotype_id"].tolist()
    if duplicate_pheno_ids:
        raise SystemExit(f"Duplicate phenotype_id values: {', '.join(sorted(set(duplicate_pheno_ids)))}")

    missing_pheno = sorted(set(included["phenotype_id"]) - set(phenotypes["phenotype_id"]))

    missing_files: list[str] = []
    if args.check_files:
        for _, row in included.iterrows():
            for column in ("fastq_r1", "fastq_r2"):
                if not Path(row[column]).exists():
                    missing_files.append(row[column])
        if not reference_fasta.exists():
            missing_files.append(str(reference_fasta))

    if missing_files:
        report = "\n".join(missing_files)
        raise SystemExit(f"Missing required files:\n{report}")

    manifest = included[["sample_id", "fastq_r1", "fastq_r2"]].rename(
        columns={"fastq_r1": "r1", "fastq_r2": "r2"}
    )
    manifest["read_group_id"] = manifest["sample_id"]
    manifest["read_group_sample"] = manifest["sample_id"]
    manifest.to_csv(metadata_dir / "alignment_manifest.tsv", sep="\t", index=False)

    sample_map = included[["sample_id", "phenotype_id"]].merge(
        phenotypes[["phenotype_id"]], on="phenotype_id", how="left", indicator=True
    )
    sample_map.to_csv(metadata_dir / "sample_phenotype_map.tsv", sep="\t", index=False)

    report_lines = [
        "Input validation report",
        f"config: {config_path}",
        f"samples_table: {samples_path}",
        f"phenotypes_table: {phenotypes_path}",
        f"total_samples: {len(samples)}",
        f"included_samples: {len(included)}",
        f"phenotype_rows: {len(phenotypes)}",
        f"missing_phenotype_ids: {len(missing_pheno)}",
    ]
    if missing_pheno:
        report_lines.append("missing_phenotype_id_list: " + ", ".join(missing_pheno))
    (metadata_dir / "input_validation_report.txt").write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print(f"[done] Wrote {metadata_dir / 'alignment_manifest.tsv'}")
    print(f"[done] Wrote {metadata_dir / 'sample_phenotype_map.tsv'}")
    print(f"[done] Wrote {metadata_dir / 'input_validation_report.txt'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

