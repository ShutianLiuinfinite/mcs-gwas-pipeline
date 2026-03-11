#!/usr/bin/env Rscript
# =====================================================================
# Prepare LDSC input: map chr:pos to rsID, format for munge_sumstats.py
# Usage: Rscript pipeline/04_prep_ldsc.R [config.sh]
# =====================================================================

options(stringsAsFactors = FALSE)

# --- Read config ---
args <- commandArgs(trailingOnly = TRUE)
config_file <- if (length(args) >= 1) args[1] else "pipeline/config.sh"

parse_config <- function(f) {
  lines <- readLines(f)
  lines <- lines[!grepl("^\\s*#", lines) & grepl("=", lines)]
  lines <- lines[!grepl("^\\s*(PBS_|#PBS)", lines)]
  env <- list()
  for (line in lines) {
    line <- sub("^export\\s+", "", line)
    parts <- strsplit(line, "=", fixed = TRUE)[[1]]
    if (length(parts) >= 2) {
      key <- trimws(parts[1])
      val <- trimws(paste(parts[-1], collapse = "="))
      val <- gsub('^"|"$', '', val)
      for (k in names(env)) {
        val <- gsub(paste0("${", k, "}"), env[[k]], val, fixed = TRUE)
        val <- gsub(paste0("$", k), env[[k]], val, fixed = TRUE)
      }
      val <- gsub("${HOME}", Sys.getenv("HOME"), val, fixed = TRUE)
      env[[key]] <- val
    }
  }
  env
}

cfg <- parse_config(config_file)
cat("Config:", config_file, "\n")
cat("Run name:", cfg$RUN_NAME, "\n\n")

run_name <- cfg$RUN_NAME
OUTDIR   <- cfg$OUTDIR
qc_dir   <- file.path(OUTDIR, "qc")
ldsc_dir <- file.path(OUTDIR, "ldsc")
dir.create(ldsc_dir, recursive = TRUE, showWarnings = FALSE)

xwalk_file <- cfg$RSID_CROSSWALK

# =====================================================================
# 1. Read merged SAIGE results
# =====================================================================
infile <- file.path(qc_dir, paste0(run_name, "_allchr.SAIGE.txt.gz"))
cat("Reading:", infile, "\n")
ss <- read.table(infile, header = TRUE, sep = "\t")
cat("  Variants:", nrow(ss), "\n")

ss$key <- paste0(ss$CHR, ":", ss$POS)

# =====================================================================
# 2. Read crosswalk
# =====================================================================
cat("Reading crosswalk:", xwalk_file, "\n")
xw <- read.table(xwalk_file, header = FALSE, sep = "\t",
                  col.names = c("chrpos_hg38", "rsid", "A0", "A1"))
cat("  Rows:", nrow(xw), "\n\n")

# =====================================================================
# 3. Merge
# =====================================================================
merged <- merge(ss, xw, by.x = "key", by.y = "chrpos_hg38", all = FALSE)
cat("Matched variants:", nrow(merged), "\n")

# =====================================================================
# 4. Format for LDSC
# =====================================================================
out <- data.frame(
  SNP  = merged$rsid.y,
  A2   = merged$Allele2,
  A1   = merged$Allele1,
  beta = merged$BETA,
  se   = merged$SE,
  P    = merged$p.value,
  N    = merged$N
)
out <- out[!is.na(out$SNP) & out$SNP != "" & !is.na(out$P), ]
cat("After cleanup:", nrow(out), "\n")

outfile <- file.path(ldsc_dir, paste0(run_name, "_for_ldsc.tsv.gz"))
gz <- gzfile(outfile, "w")
write.table(out, gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)
cat("Wrote:", outfile, "\n")

# Sanity checks
cat(sprintf("\nMean chi2: %.4f\n", mean((out$beta / out$se)^2)))
cat(sprintf("Median P: %.4f\n", median(out$P)))

cat("\n=== Done ===\n")
