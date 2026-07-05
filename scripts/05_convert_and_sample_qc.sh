#!/usr/bin/env bash
# Convert filtered BCFs to PLINK, then run sample missingness, heterozygosity, and relatedness QC.
#
# Usage:
#   scripts/05_convert_and_sample_qc.sh results/variants/filtered/gwas_primary.bcf results/variants/filtered/gwas_strict.bcf results/plink logs/plink 8

set -euo pipefail

PRIMARY_BCF="${1:?primary BCF}"
STRICT_BCF="${2:?strict BCF}"
OUT_DIR="${3:?PLINK output directory}"
LOG_DIR="${4:?PLINK log directory}"
THREADS="${5:-8}"

MISSINGNESS_THRESHOLD="${MISSINGNESS_THRESHOLD:-0.10}"
HET_SD="${HET_SD:-3.0}"
KINSHIP_THRESHOLD="${KINSHIP_THRESHOLD:-0.177}"

mkdir -p "${OUT_DIR}/primary" "${OUT_DIR}/strict" "${OUT_DIR}/qc" "${LOG_DIR}"

PRIMARY_PREFIX="${OUT_DIR}/primary/gwas_primary"
STRICT_PREFIX="${OUT_DIR}/strict/gwas_strict"

plink2 --bcf "${PRIMARY_BCF}" \
  --allow-extra-chr \
  --set-missing-var-ids '@:#:$r:$a' \
  --make-bed \
  --threads "${THREADS}" \
  --out "${PRIMARY_PREFIX}" > "${LOG_DIR}/convert_primary.log" 2>&1

plink2 --bcf "${STRICT_BCF}" \
  --allow-extra-chr \
  --set-missing-var-ids '@:#:$r:$a' \
  --make-bed \
  --threads "${THREADS}" \
  --out "${STRICT_PREFIX}" > "${LOG_DIR}/convert_strict.log" 2>&1

plink2 --bfile "${STRICT_PREFIX}" \
  --allow-extra-chr \
  --missing sample-only \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/qc/strict_sample_missingness" > "${LOG_DIR}/strict_sample_missingness.log" 2>&1

plink2 --bfile "${STRICT_PREFIX}" \
  --allow-extra-chr \
  --indep-pairwise 50 5 0.2 \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/qc/strict_ldprune" > "${LOG_DIR}/strict_ldprune.log" 2>&1

plink2 --bfile "${STRICT_PREFIX}" \
  --allow-extra-chr \
  --extract "${OUT_DIR}/qc/strict_ldprune.prune.in" \
  --het \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/qc/strict_het" > "${LOG_DIR}/strict_het.log" 2>&1

plink2 --bfile "${STRICT_PREFIX}" \
  --allow-extra-chr \
  --extract "${OUT_DIR}/qc/strict_ldprune.prune.in" \
  --make-king-table \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/qc/strict_king" > "${LOG_DIR}/strict_king.log" 2>&1

python3 scripts/qc_sample_decisions.py \
  --smiss "${OUT_DIR}/qc/strict_sample_missingness.smiss" \
  --het "${OUT_DIR}/qc/strict_het.het" \
  --kin0 "${OUT_DIR}/qc/strict_king.kin0" \
  --out-dir "${OUT_DIR}/qc" \
  --missingness-threshold "${MISSINGNESS_THRESHOLD}" \
  --het-sd "${HET_SD}" \
  --kinship-threshold "${KINSHIP_THRESHOLD}"

plink2 --bfile "${PRIMARY_PREFIX}" \
  --allow-extra-chr \
  --remove "${OUT_DIR}/qc/samples_fail_any.txt" \
  --make-bed \
  --threads "${THREADS}" \
  --out "${PRIMARY_PREFIX}.sampleqc" > "${LOG_DIR}/primary_apply_sample_qc.log" 2>&1

plink2 --bfile "${STRICT_PREFIX}" \
  --allow-extra-chr \
  --remove "${OUT_DIR}/qc/samples_fail_any.txt" \
  --make-bed \
  --threads "${THREADS}" \
  --out "${STRICT_PREFIX}.sampleqc" > "${LOG_DIR}/strict_apply_sample_qc.log" 2>&1

echo "[done] PLINK conversion and sample QC complete"

