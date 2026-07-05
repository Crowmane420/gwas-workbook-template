#!/usr/bin/env bash
# Align paired-end FASTQs with BWA MEM and produce sorted/indexed BAMs.
#
# Usage:
#   scripts/02_align_reads.sh results/metadata/alignment_manifest.tsv reference/genome.fa results/alignment logs/alignment 16 8 2G ILLUMINA

set -euo pipefail

MANIFEST="${1:?alignment manifest TSV}"
REF="${2:?reference FASTA}"
OUT_DIR="${3:?alignment output directory}"
LOG_DIR="${4:?alignment log directory}"
THREADS_BWA="${5:-16}"
THREADS_SAMTOOLS="${6:-8}"
SORT_MEMORY="${7:-2G}"
PLATFORM="${8:-ILLUMINA}"

mkdir -p "${OUT_DIR}/bam" "${LOG_DIR}"

if [[ ! -s "${REF}.fai" ]]; then
  samtools faidx "${REF}"
fi

if [[ ! -s "${REF}.bwt" ]]; then
  bwa index "${REF}"
fi

tail -n +2 "${MANIFEST}" | while IFS=$'\t' read -r sample_id r1 r2 rg_id rg_sm; do
  [[ -z "${sample_id}" ]] && continue

  bam_out="${OUT_DIR}/bam/${sample_id}.sorted.bam"
  bai_out="${bam_out}.bai"
  bwa_log="${LOG_DIR}/${sample_id}.bwa.log"
  sort_log="${LOG_DIR}/${sample_id}.samtools_sort.log"
  index_log="${LOG_DIR}/${sample_id}.samtools_index.log"
  flagstat_out="${LOG_DIR}/${sample_id}.flagstat.txt"

  if [[ -s "${bam_out}" && -s "${bai_out}" ]]; then
    echo "[skip] ${sample_id} already has BAM and index"
    continue
  fi

  if [[ ! -f "${r1}" || ! -f "${r2}" ]]; then
    echo "[fatal] Missing FASTQ pair for ${sample_id}: ${r1} ${r2}" >&2
    exit 1
  fi

  read_group="$(printf '@RG\tID:%s\tSM:%s\tPL:%s' "${rg_id}" "${rg_sm}" "${PLATFORM}")"
  echo "[start] ${sample_id}"
  bwa mem -t "${THREADS_BWA}" -R "${read_group}" "${REF}" "${r1}" "${r2}" 2> "${bwa_log}" \
    | samtools sort -@ "${THREADS_SAMTOOLS}" -m "${SORT_MEMORY}" -o "${bam_out}" - 2> "${sort_log}"

  samtools index -@ "${THREADS_SAMTOOLS}" "${bam_out}" > "${index_log}" 2>&1
  samtools flagstat -@ "${THREADS_SAMTOOLS}" "${bam_out}" > "${flagstat_out}"
  echo "[done] ${sample_id}"
done

echo "[done] Alignment complete"

