#!/usr/bin/env bash
# Filter a raw joint BCF into primary and strict GWAS SNP sets.
#
# Usage:
#   scripts/04_filter_variants.sh results/variants/raw_snps_indels.bcf results/variants/filtered logs/filtering 8

set -euo pipefail

RAW_BCF="${1:?raw BCF}"
OUT_DIR="${2:?filtered output directory}"
LOG_DIR="${3:?filter log directory}"
THREADS="${4:-8}"

GENOTYPE_MIN_DEPTH="${GENOTYPE_MIN_DEPTH:-5}"
SITE_MIN_QUAL="${SITE_MIN_QUAL:-30}"
PRIMARY_MAF="${PRIMARY_MAF:-0.03}"
PRIMARY_MAX_MISSING="${PRIMARY_MAX_MISSING:-0.20}"
STRICT_MAF="${STRICT_MAF:-0.05}"
STRICT_MAX_MISSING="${STRICT_MAX_MISSING:-0.10}"

mkdir -p "${OUT_DIR}/tmp" "${LOG_DIR}"

SNP_BCF="${OUT_DIR}/tmp/snps_biallelic.bcf"
DPQUAL_BCF="${OUT_DIR}/tmp/snps_biallelic_dpqual.bcf"
GTMISS_BCF="${OUT_DIR}/tmp/snps_biallelic_dpqual_gtmiss.bcf"
TAGGED_BCF="${OUT_DIR}/tmp/snps_biallelic_dpqual_gtmiss_tags.bcf"
DP_VALUES="${OUT_DIR}/tmp/info_dp_values.tsv"
THRESHOLDS="${OUT_DIR}/depth_thresholds.tsv"
PRIMARY_BCF="${OUT_DIR}/gwas_primary.bcf"
STRICT_BCF="${OUT_DIR}/gwas_strict.bcf"

echo "[1/7] Keep biallelic SNPs"
bcftools view -v snps -m2 -M2 -Ob -o "${SNP_BCF}" "${RAW_BCF}" --threads "${THREADS}"
bcftools index -f --csi --threads "${THREADS}" "${SNP_BCF}"

echo "[2/7] Estimate empirical INFO/DP thresholds"
bcftools query -f '%INFO/DP\n' "${SNP_BCF}" > "${DP_VALUES}"
python3 - "${DP_VALUES}" "${THRESHOLDS}" <<'PY'
import sys
from pathlib import Path

values = []
for line in Path(sys.argv[1]).read_text(encoding="utf-8").splitlines():
    if line and line != ".":
        try:
            values.append(float(line))
        except ValueError:
            pass
if not values:
    raise SystemExit("No INFO/DP values found")
values.sort()

def quantile(p):
    i = (len(values) - 1) * p
    lo = int(i)
    hi = min(lo + 1, len(values) - 1)
    frac = i - lo
    return values[lo] * (1 - frac) + values[hi] * frac

out = Path(sys.argv[2])
out.write_text(
    "metric\tvalue\n"
    f"DP_P05\t{quantile(0.05):.6f}\n"
    f"DP_P95\t{quantile(0.95):.6f}\n",
    encoding="utf-8",
)
PY

DP_LOW="$(awk -F'\t' '$1=="DP_P05"{print $2}' "${THRESHOLDS}")"
DP_HIGH="$(awk -F'\t' '$1=="DP_P95"{print $2}' "${THRESHOLDS}")"

echo "[3/7] Filter sites by QUAL and empirical depth"
bcftools view \
  -i "QUAL>=${SITE_MIN_QUAL} && INFO/DP>=${DP_LOW} && INFO/DP<=${DP_HIGH}" \
  -Ob -o "${DPQUAL_BCF}" "${SNP_BCF}" --threads "${THREADS}"
bcftools index -f --csi --threads "${THREADS}" "${DPQUAL_BCF}"

echo "[4/7] Set low-depth genotypes to missing"
bcftools +setGT "${DPQUAL_BCF}" -Ob -o "${GTMISS_BCF}" --threads "${THREADS}" -- \
  -t q -n . -i "FMT/DP<${GENOTYPE_MIN_DEPTH}"
bcftools index -f --csi --threads "${THREADS}" "${GTMISS_BCF}"

echo "[5/7] Fill allele-frequency and missingness tags"
bcftools +fill-tags "${GTMISS_BCF}" -Ob -o "${TAGGED_BCF}" --threads "${THREADS}" -- \
  -t MAF,F_MISSING,AC,AN
bcftools index -f --csi --threads "${THREADS}" "${TAGGED_BCF}"

echo "[6/7] Create primary GWAS marker set"
bcftools view \
  -i "MAF>=${PRIMARY_MAF} && F_MISSING<=${PRIMARY_MAX_MISSING}" \
  -Ob -o "${PRIMARY_BCF}" "${TAGGED_BCF}" --threads "${THREADS}"
bcftools index -f --csi --threads "${THREADS}" "${PRIMARY_BCF}"

echo "[7/7] Create strict sensitivity marker set"
bcftools view \
  -i "MAF>=${STRICT_MAF} && F_MISSING<=${STRICT_MAX_MISSING}" \
  -Ob -o "${STRICT_BCF}" "${TAGGED_BCF}" --threads "${THREADS}"
bcftools index -f --csi --threads "${THREADS}" "${STRICT_BCF}"

bcftools stats "${PRIMARY_BCF}" > "${OUT_DIR}/gwas_primary.stats.txt"
bcftools stats "${STRICT_BCF}" > "${OUT_DIR}/gwas_strict.stats.txt"

cat > "${OUT_DIR}/filtering_criteria.txt" <<EOF
Primary marker set:
  SNPs only, biallelic only
  QUAL >= ${SITE_MIN_QUAL}
  INFO/DP between empirical P05 (${DP_LOW}) and P95 (${DP_HIGH})
  Genotypes with FORMAT/DP < ${GENOTYPE_MIN_DEPTH} set missing
  MAF >= ${PRIMARY_MAF}
  F_MISSING <= ${PRIMARY_MAX_MISSING}

Strict marker set:
  Same filters, plus MAF >= ${STRICT_MAF} and F_MISSING <= ${STRICT_MAX_MISSING}

HWE is not applied by default because structured cultivar panels can violate HWE.
EOF

echo "[done] Wrote ${PRIMARY_BCF} and ${STRICT_BCF}"

