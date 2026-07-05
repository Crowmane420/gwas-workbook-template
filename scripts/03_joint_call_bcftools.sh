#!/usr/bin/env bash
# Joint-call variants from sorted BAMs with bcftools mpileup/call.
#
# Usage:
#   scripts/03_joint_call_bcftools.sh results/alignment/bam reference/genome.fa results/variants logs/variant_calling 8 20 20

set -euo pipefail

BAM_DIR="${1:?BAM directory}"
REF="${2:?reference FASTA}"
OUT_DIR="${3:?variant output directory}"
LOG_DIR="${4:?variant log directory}"
THREADS="${5:-8}"
MIN_MQ="${6:-20}"
MIN_BQ="${7:-20}"

mkdir -p "${OUT_DIR}" "${LOG_DIR}"

BAM_LIST="${OUT_DIR}/bam_list.txt"
RAW_BCF="${OUT_DIR}/raw_snps_indels.bcf"
RAW_STATS="${OUT_DIR}/raw_snps_indels.stats.txt"

find "${BAM_DIR}" -maxdepth 1 -name "*.sorted.bam" | sort > "${BAM_LIST}"

if [[ ! -s "${BAM_LIST}" ]]; then
  echo "[fatal] No sorted BAM files found in ${BAM_DIR}" >&2
  exit 1
fi

if [[ -s "${RAW_BCF}" && -s "${RAW_BCF}.csi" ]]; then
  echo "[skip] Raw BCF already exists: ${RAW_BCF}"
  exit 0
fi

echo "[info] BAM count: $(wc -l < "${BAM_LIST}")"
echo "[info] Output: ${RAW_BCF}"

bcftools mpileup \
  --fasta-ref "${REF}" \
  --bam-list "${BAM_LIST}" \
  --min-MQ "${MIN_MQ}" \
  --min-BQ "${MIN_BQ}" \
  --threads "${THREADS}" \
  --annotate FORMAT/DP,FORMAT/AD,INFO/AD \
  --output-type u \
  2> "${LOG_DIR}/bcftools_mpileup.log" \
| bcftools call \
  --multiallelic-caller \
  --variants-only \
  --output-type b \
  --output "${RAW_BCF}" \
  --threads "${THREADS}" \
  2> "${LOG_DIR}/bcftools_call.log"

bcftools index --csi --force --threads "${THREADS}" "${RAW_BCF}"
bcftools stats "${RAW_BCF}" > "${RAW_STATS}"

echo "[done] Joint calling complete"

