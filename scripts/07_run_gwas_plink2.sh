#!/usr/bin/env bash
# Run PLINK2 additive linear GWAS with PCA covariates.
#
# Usage:
#   scripts/07_run_gwas_plink2.sh results/plink/primary/gwas_primary.sampleqc results/plink/strict/gwas_strict.sampleqc results/gwas/phenotypes.tsv DSI,Lesion_area,Fv_Fm,PI results/gwas logs/gwas 10 8

set -euo pipefail

PRIMARY_BFILE="${1:?primary PLINK prefix}"
STRICT_BFILE="${2:?strict PLINK prefix}"
PHENO_FILE="${3:?phenotype TSV}"
TRAITS_CSV="${4:?comma-separated trait names}"
OUT_DIR="${5:?GWAS output directory}"
LOG_DIR="${6:?GWAS log directory}"
PCS="${7:-10}"
THREADS="${8:-8}"

mkdir -p "${OUT_DIR}" "${LOG_DIR}"

PCA_PREFIX="${OUT_DIR}/strict_pca${PCS}"

plink2 --bfile "${STRICT_BFILE}" \
  --allow-extra-chr \
  --indep-pairwise 50 5 0.2 \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/strict_ldprune_for_pca" > "${LOG_DIR}/strict_ldprune_for_pca.log" 2>&1

plink2 --bfile "${STRICT_BFILE}" \
  --allow-extra-chr \
  --extract "${OUT_DIR}/strict_ldprune_for_pca.prune.in" \
  --pca "${PCS}" \
  --threads "${THREADS}" \
  --out "${PCA_PREFIX}" > "${LOG_DIR}/strict_pca${PCS}.log" 2>&1

plink2 --bfile "${PRIMARY_BFILE}" \
  --allow-extra-chr \
  --pheno "${PHENO_FILE}" \
  --pheno-name "${TRAITS_CSV}" \
  --covar "${PCA_PREFIX}.eigenvec" \
  --covar-variance-standardize \
  --glm hide-covar cols=+a1freq,+beta,+se,+p \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/gwas_primary_pc${PCS}" > "${LOG_DIR}/gwas_primary_pc${PCS}.log" 2>&1

plink2 --bfile "${STRICT_BFILE}" \
  --allow-extra-chr \
  --pheno "${PHENO_FILE}" \
  --pheno-name "${TRAITS_CSV}" \
  --covar "${PCA_PREFIX}.eigenvec" \
  --covar-variance-standardize \
  --glm hide-covar cols=+a1freq,+beta,+se,+p \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/gwas_strict_pc${PCS}" > "${LOG_DIR}/gwas_strict_pc${PCS}.log" 2>&1

echo "[done] PLINK2 GWAS complete"

