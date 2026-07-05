#!/usr/bin/env bash
# Optional kinship-aware GEMMA LMM sensitivity analysis for one trait.
#
# Usage:
#   scripts/09_run_gemma_lmm.sh results/plink/primary/gwas_primary.sampleqc results/gwas/phenotypes.tsv Fv_Fm results/gemma/primary_fvfm logs/gemma 8 [covariates.txt]

set -euo pipefail

BFILE="${1:?PLINK bfile prefix}"
PHENO_FILE="${2:?phenotype TSV}"
TRAIT="${3:?trait name}"
OUT_DIR="${4:?GEMMA output directory}"
LOG_DIR="${5:?GEMMA log directory}"
THREADS="${6:-8}"
COVAR_FILE="${7:-}"

mkdir -p "${OUT_DIR}" "${LOG_DIR}"

PREFIX="${OUT_DIR}/${TRAIT}"

plink2 --bfile "${BFILE}" \
  --allow-extra-chr \
  --pheno "${PHENO_FILE}" \
  --pheno-name "${TRAIT}" \
  --make-bed \
  --threads "${THREADS}" \
  --out "${PREFIX}" > "${LOG_DIR}/${TRAIT}.makebed.log" 2>&1

gemma -bfile "${PREFIX}" \
  -gk 1 \
  -outdir "${OUT_DIR}" \
  -o "${TRAIT}_kinship" > "${LOG_DIR}/${TRAIT}.kinship.log" 2>&1

GEMMA_ARGS=(-bfile "${PREFIX}" -k "${OUT_DIR}/${TRAIT}_kinship.cXX.txt" -lmm 4 -outdir "${OUT_DIR}" -o "${TRAIT}_lmm")
if [[ -n "${COVAR_FILE}" ]]; then
  GEMMA_ARGS+=(-c "${COVAR_FILE}")
fi

gemma "${GEMMA_ARGS[@]}" > "${LOG_DIR}/${TRAIT}.lmm.log" 2>&1

echo "[done] GEMMA LMM complete for ${TRAIT}"

