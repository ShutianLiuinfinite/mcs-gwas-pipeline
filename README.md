# GWAS Pipeline — MCS Genotype Data

Reusable GWAS pipeline for the Millennium Cohort Study (MCS) genotype
data on Imperial HPC. Runs SAIGE (logistic or linear mixed model) →
post-GWAS QC → LDSC heritability estimation.

## What's reusable (already prepared)

These resources are phenotype-independent and shared across all GWAS runs:

| Resource | Path | Description |
|----------|------|-------------|
| Model SNPs | `.../gwas_dd/output/pruning/model_snps_all.*` | ~300k LD-pruned SNPs, 20,247 samples. MAF>0.01, HWE p>1e-5, geno<0.01, LD r²<0.2 |
| BGEN files | `.../gwas_dd/input/genotypes/bychr_bgen_bits8/` | Per-chromosome imputed genotypes, 8-bit encoding (required by SAIGE 0.44.5) |
| SAIGE container | `.../clean_target_data/saige_0.44.5.sif` | Singularity image with SAIGE 0.44.5 + R 3.5.1 |
| LDSC tool | `~/tools/ldsc/` | LD score regression (Python 2.7) |
| LD scores | `~/tools/ldsc/eur_w_ld_chr/` | European non-partitioned LD scores (extracted from baseline_v1.2) |
| rsID crosswalk | `.../crosswalk_map_work/hg38pos_to_rsid_a0a1.sorted.bykey.tsv` | hg38 chr:pos → rsID mapping (HapMap3+) |

## What you provide (per GWAS)

A single CSV phenotype file with columns:

| Column | Description |
|--------|-------------|
| `mcs_fve` | Genetic sample ID (must match .fam IID = FVE_xxxxx) |
| `pheno` | Phenotype (binary 0/1 or continuous) |
| `age, age2, sex, ...` | Covariates |
| `PC1` – `PC10` | Genetic principal components |

## Quick start

### 1. Edit the config

```bash
cp pipeline/config.sh pipeline/config_myjob.sh
nano pipeline/config_myjob.sh
```

Change these fields:

```bash
RUN_NAME="my_new_phenotype"
PHENO_FILE="/path/to/my_pheno.csv"
PHENO_COL="pheno"
TRAIT_TYPE="binary"          # or "quantitative"
SAMP_PREV=0.50               # cases/total (binary only)
POP_PREV=0.50                 # population prevalence (binary only)
OUTDIR="/path/to/output"
```

### 2. Run

```bash
cd ~/metagwas-dd-mcs
bash pipeline/run_pipeline.sh pipeline/config_myjob.sh
```

This submits two PBS jobs:
- **Step 1** (SAIGE null model): ~15 min, 16 cores, 64 GB
- **Step 2** (association testing, chr1–22): ~22 hours, 16 cores, 64 GB
  - Automatically starts after Step 1 finishes (`-W depend=afterok`)

### 3. After Step 2 finishes

Run these interactively:

```bash
# Load modules
module load R
module purge && module load tools/prod && module load Python/2.7.18-GCCcore-10.3.0-bare

# Post-GWAS QC (Manhattan, QQ, lambda GC)
Rscript pipeline/03_postgwas_qc.R pipeline/config_myjob.sh

# Prepare LDSC input (chr:pos → rsID mapping)
Rscript pipeline/04_prep_ldsc.R pipeline/config_myjob.sh

# LDSC heritability
bash pipeline/05_ldsc_h2.sh pipeline/config_myjob.sh
```

## Output structure

```
${OUTDIR}/
  logs/
    step1_${RUN_NAME}.out/.err
    step2_${RUN_NAME}.out/.err
  step1/
    ${RUN_NAME}_step1.rda                    # Null model
    ${RUN_NAME}_step1.varianceRatio.txt      # Variance ratio
  step2/
    ${RUN_NAME}_step2_chr{1..22}.SAIGE.txt.gz  # Per-chr results
  qc/
    ${RUN_NAME}_allchr.SAIGE.txt.gz          # Merged results
    manhattan.png
    qqplot.png
    ${RUN_NAME}_summary.txt                  # Lambda, hit counts
  ldsc/
    ${RUN_NAME}_for_ldsc.tsv.gz              # rsID-mapped sumstats
    ${RUN_NAME}_munged.sumstats.gz           # Munged for LDSC
    ${RUN_NAME}_h2.log                       # LDSC results
```

## Pipeline steps

```
Phenotype CSV
     │
     ▼
┌─────────────────────────┐
│ 01_saige_step1.pbs      │  Fit null logistic/linear mixed model
│   --traitType=binary    │  Estimate variance ratio
│   --LOCO=TRUE           │  ~15 min
└────────────┬────────────┘
             │
             ▼
┌─────────────────────────┐
│ 02_saige_step2.pbs      │  Test 8M variants (chr1-22)
│   BGEN 8-bit            │  Saddle-point approximation
│   --LOCO=TRUE           │  ~22 hours
└────────────┬────────────┘
             │
             ▼
┌─────────────────────────┐
│ 03_postgwas_qc.R        │  Merge chromosomes
│                         │  Lambda GC, Manhattan, QQ
└────────────┬────────────┘
             │
             ▼
┌─────────────────────────┐
│ 04_prep_ldsc.R          │  Map chr:pos → rsID
│                         │  Format for LDSC
└────────────┬────────────┘
             │
             ▼
┌─────────────────────────┐
│ 05_ldsc_h2.sh           │  Munge sumstats
│   eur_w_ld_chr          │  Non-partitioned h² estimation
│   --samp-prev/pop-prev  │  Liability scale (binary)
└─────────────────────────┘
```

## Important notes

- **SAIGE container**: always use `--cleanenv` + `Rscript --vanilla`
  to prevent host R 4.4 libraries from contaminating container R 3.5.1
- **BGEN bit depth**: must use `bychr_bgen_bits8/` (8-bit). The
  `bychr_bgen/` directory has 16-bit files that crash SAIGE 0.44.5
- **Sample files**: SAIGE needs single-column `.saige.sample` files,
  not standard BGEN `.sample` files
- **LDSC Python version**: requires Python 2.7
  (`module load Python/2.7.18-GCCcore-10.3.0-bare`)
- **Pop prevalence**: for non-disease binary traits (e.g., median
  split), set `POP_PREV = SAMP_PREV`

## Completed runs

| Run name | Phenotype | N | Trait | λ_GC | h²_SNP (SE) |
|----------|-----------|---|-------|------|-------------|
| `dd_binary` | Delay discounting (cut=5) | 4,243 | binary | 1.001 | 0.17 (0.15) |
