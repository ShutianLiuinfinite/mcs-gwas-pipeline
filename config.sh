#!/bin/bash
# =====================================================================
# GWAS Pipeline — Configuration
# =====================================================================
# Edit this file for each new GWAS run.
# All other scripts read from this config.
# =====================================================================

# --- Job identity ---
RUN_NAME="dd_binary"                # Short name for this run (used in filenames and job names)

# --- Phenotype ---
PHENO_FILE="/rds/general/user/sl3120/home/p3_jmp_nninterplay/MCS/PROJECTS/timepref_ktime_ED50/output/gwas_input/gwas_pheno_bin_5.csv"
PHENO_COL="pheno"                   # Column name for the phenotype
ID_COL="mcs_fve"                    # Column name for the genetic sample ID (must match .fam IID)
COVARS="age,age2,sex,age_sex,age2_sex,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10"

# --- Trait type ---
TRAIT_TYPE="binary"                 # "binary" or "quantitative"

# --- Prevalence (binary traits only; ignored for quantitative) ---
SAMP_PREV=0.5266                    # cases / total
POP_PREV=0.5266                     # population prevalence (= sample prev if not a disease)

# --- Output ---
OUTDIR="/rds/general/user/sl3120/home/p3_jmp_nninterplay/MCS/gwas_dd_rank/output"

# =====================================================================
# Below: shared infrastructure paths (rarely need changing)
# =====================================================================

# --- MCS genotype data ---
MCSROOT="/rds/general/user/sl3120/home/p3_jmp_nninterplay/MCS"
MODEL_SNPS="${MCSROOT}/gwas_dd/output/pruning/model_snps_all"    # LD-pruned PLINK set for Step 1
BGEN_DIR="${MCSROOT}/gwas_dd/input/genotypes/bychr_bgen_bits8"   # 8-bit BGEN files for Step 2
BGEN_PREFIX="BMI.QC"                                              # BGEN filename prefix (before .chr{N}.bgen)

# --- SAIGE container ---
SIF="${MCSROOT}/clean_target_data/saige_0.44.5.sif"

# --- LDSC ---
LDSC_DIR="${HOME}/tools/ldsc"
LDSC_REF="${LDSC_DIR}/eur_w_ld_chr"          # Non-partitioned LD scores
LDSC_WEIGHTS="${LDSC_DIR}/eur_w_ld_chr"      # Regression weights (same as ref for non-partitioned)
HM3_SNPLIST="${LDSC_DIR}/w_hm3.snplist"

# --- rsID crosswalk (for LDSC input prep) ---
RSID_CROSSWALK="/rds/general/user/sl3120/home/p1_Meta_analysis_on_delay_discounting/gwas_dd_MCS/output/qc/crosswalk_map_work/hg38pos_to_rsid_a0a1.sorted.bykey.tsv"

# --- PBS defaults ---
PBS_NCPUS=16
PBS_MEM="64gb"
PBS_WALLTIME_STEP1="04:00:00"
PBS_WALLTIME_STEP2="48:00:00"
