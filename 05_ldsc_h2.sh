#!/bin/bash
# =====================================================================
# LDSC: munge + heritability estimation
# Usage: bash pipeline/05_ldsc_h2.sh [config.sh]
# =====================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
CONFIG="${1:-${SCRIPT_DIR}/config.sh}"
source "${CONFIG}"

LDSC_OUT="${OUTDIR}/ldsc"
SUMSTATS="${LDSC_OUT}/${RUN_NAME}_for_ldsc.tsv.gz"
MUNGED="${LDSC_OUT}/${RUN_NAME}_munged"

echo "=== LDSC Pipeline: ${RUN_NAME} ==="
echo "Config: ${CONFIG}"
echo "Trait type: ${TRAIT_TYPE}"
echo "Input: ${SUMSTATS}"
echo

# --- Step 0: Create eur_w_ld_chr from baseline_v1.2 if needed ---
if [ ! -f "${LDSC_REF}/1.l2.ldscore.gz" ]; then
  echo "=== Creating eur_w_ld_chr from baseline_v1.2 ==="
  mkdir -p "${LDSC_REF}"
  BASELINE="${LDSC_DIR}/baseline_v1.2"

  for CHR in {1..22}; do
    zcat "${BASELINE}/baseline.${CHR}.l2.ldscore.gz" | \
      awk -v OFS='\t' 'NR==1{print "CHR","SNP","BP","L2"} NR>1{print $1,$2,$3,$4}' | \
      gzip > "${LDSC_REF}/${CHR}.l2.ldscore.gz"
    cut -f1 "${BASELINE}/baseline.${CHR}.l2.M" > "${LDSC_REF}/${CHR}.l2.M"
    cut -f1 "${BASELINE}/baseline.${CHR}.l2.M_5_50" > "${LDSC_REF}/${CHR}.l2.M_5_50"
  done
  echo "  Created $(ls ${LDSC_REF}/ | wc -l) files"
else
  echo "eur_w_ld_chr already exists, skipping creation"
fi
echo

# --- Step 1: Munge ---
echo "=== Munging summary statistics ==="

python "${LDSC_DIR}/munge_sumstats.py" \
  --sumstats "${SUMSTATS}" \
  --N-col N \
  --snp SNP --a1 A1 --a2 A2 --p P \
  --signed-sumstats beta,0 \
  --merge-alleles "${HM3_SNPLIST}" \
  --out "${MUNGED}"

echo
echo "Munged file: ${MUNGED}.sumstats.gz"
echo "SNPs after munging: $(zcat ${MUNGED}.sumstats.gz | tail -n +2 | wc -l)"
echo

# --- Step 2: Heritability ---
echo "=== Running LDSC h2 ==="

H2_OUT="${LDSC_OUT}/${RUN_NAME}_h2"

# Build the command
LDSC_CMD="python ${LDSC_DIR}/ldsc.py \
  --h2 ${MUNGED}.sumstats.gz \
  --ref-ld-chr ${LDSC_REF}/ \
  --w-ld-chr ${LDSC_WEIGHTS}/ \
  --out ${H2_OUT}"

# Add prevalence flags for binary traits
if [ "${TRAIT_TYPE}" = "binary" ]; then
  LDSC_CMD="${LDSC_CMD} --samp-prev ${SAMP_PREV} --pop-prev ${POP_PREV}"
  echo "  Binary trait: samp-prev=${SAMP_PREV}, pop-prev=${POP_PREV}"
fi

echo "  Command: ${LDSC_CMD}"
echo
eval ${LDSC_CMD}

echo
echo "=== Results ==="
tail -8 "${H2_OUT}.log"
echo
echo "Full log: ${H2_OUT}.log"
echo "=== Done ==="
