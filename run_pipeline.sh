#!/bin/bash
# =====================================================================
# Master script: run the full GWAS pipeline
#
# Usage:
#   cd ~/metagwas-dd-mcs
#   bash pipeline/run_pipeline.sh [config.sh]
#
# What it does:
#   1. Submits SAIGE Step 1 (PBS job)
#   2. Submits SAIGE Step 2 (PBS job, waits for Step 1)
#   3. Prints instructions for post-GWAS steps (run interactively
#      after Step 2 finishes)
#
# Notes:
#   - Steps 3-5 run interactively because they're fast (<10 min)
#     and easier to debug that way
#   - Check job status: qstat -u $USER
# =====================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
CONFIG="${1:-${SCRIPT_DIR}/config.sh}"
source "${CONFIG}"

echo "=========================================="
echo "  GWAS Pipeline: ${RUN_NAME}"
echo "=========================================="
echo "Config:      ${CONFIG}"
echo "Phenotype:   ${PHENO_FILE}"
echo "Trait type:  ${TRAIT_TYPE}"
echo "Output dir:  ${OUTDIR}"
echo

# Check phenotype file exists
if [ ! -f "${PHENO_FILE}" ]; then
  echo "ERROR: Phenotype file not found: ${PHENO_FILE}"
  exit 1
fi

# Check SAIGE container exists
if [ ! -f "${SIF}" ]; then
  echo "ERROR: SAIGE container not found: ${SIF}"
  exit 1
fi

# Create output directories
mkdir -p "${OUTDIR}"/{logs,step1,step2,qc,ldsc}

# --- Submit Step 1 ---
echo "=== Submitting SAIGE Step 1 ==="
JOB1=$(qsub \
  -N "step1_${RUN_NAME}" \
  -o "${OUTDIR}/logs/step1_${RUN_NAME}.out" \
  -e "${OUTDIR}/logs/step1_${RUN_NAME}.err" \
  -l "walltime=${PBS_WALLTIME_STEP1}" \
  -l "select=1:ncpus=${PBS_NCPUS}:mem=${PBS_MEM}" \
  -v "CONFIG=${CONFIG}" \
  "${SCRIPT_DIR}/01_saige_step1.pbs")

echo "  Job ID: ${JOB1}"

# --- Submit Step 2 (depends on Step 1) ---
echo "=== Submitting SAIGE Step 2 (after Step 1) ==="
JOB2=$(qsub \
  -N "step2_${RUN_NAME}" \
  -o "${OUTDIR}/logs/step2_${RUN_NAME}.out" \
  -e "${OUTDIR}/logs/step2_${RUN_NAME}.err" \
  -l "walltime=${PBS_WALLTIME_STEP2}" \
  -l "select=1:ncpus=${PBS_NCPUS}:mem=${PBS_MEM}" \
  -v "CONFIG=${CONFIG}" \
  -W "depend=afterok:${JOB1}" \
  "${SCRIPT_DIR}/02_saige_step2.pbs")

echo "  Job ID: ${JOB2}"

echo
echo "=========================================="
echo "  Jobs submitted. Monitor with:"
echo "    qstat -u \$USER"
echo
echo "  After Step 2 finishes, run these"
echo "  interactively:"
echo "=========================================="
echo
echo "  # Load R and Python 2.7"
echo "  module load R"
echo "  module purge && module load tools/prod && module load Python/2.7.18-GCCcore-10.3.0-bare"
echo
echo "  # Post-GWAS QC"
echo "  Rscript pipeline/03_postgwas_qc.R ${CONFIG}"
echo
echo "  # LDSC input prep"
echo "  Rscript pipeline/04_prep_ldsc.R ${CONFIG}"
echo
echo "  # LDSC heritability"
echo "  bash pipeline/05_ldsc_h2.sh ${CONFIG}"
echo
echo "=========================================="
