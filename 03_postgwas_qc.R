#!/usr/bin/env Rscript
# =====================================================================
# Post-GWAS QC: merge results, lambda GC, Manhattan, QQ
# Usage: Rscript pipeline/03_postgwas_qc.R [config.sh]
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
      # Expand ${VAR} references
      for (k in names(env)) {
        val <- gsub(paste0("${", k, "}"), env[[k]], val, fixed = TRUE)
        val <- gsub(paste0("$", k), env[[k]], val, fixed = TRUE)
      }
      # Expand ${HOME}
      val <- gsub("${HOME}", Sys.getenv("HOME"), val, fixed = TRUE)
      env[[key]] <- val
    }
  }
  env
}

cfg <- parse_config(config_file)
cat("Config:", config_file, "\n")
cat("Run name:", cfg$RUN_NAME, "\n\n")

OUTDIR  <- cfg$OUTDIR
indir   <- file.path(OUTDIR, "step2")
outdir  <- file.path(OUTDIR, "qc")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

run_name <- cfg$RUN_NAME

# =====================================================================
# 1. Merge per-chromosome results
# =====================================================================
cat("=== Merging per-chromosome SAIGE results ===\n")

all_chr <- list()
for (chr in 1:22) {
  f <- file.path(indir, paste0(run_name, "_step2_chr", chr, ".SAIGE.txt.gz"))
  if (!file.exists(f)) {
    cat("  WARNING: missing chr", chr, "\n")
    next
  }
  d <- read.table(f, header = FALSE, skip = 1, comment.char = "")
  # SAIGE 0.44.5 BGEN: header has 18 cols (incl SNPID) but data has 17
  saige_cols <- c("CHR", "POS", "rsid", "SNPID", "Allele1", "Allele2",
                  "AC_Allele2", "AF_Allele2", "imputationInfo", "N",
                  "BETA", "SE", "Tstat", "p.value", "p.value.NA",
                  "Is.SPA.converge", "varT", "varTstar")
  names(d) <- saige_cols[saige_cols != "SNPID"]
  cat(sprintf("  chr%2d: %d variants\n", chr, nrow(d)))
  all_chr[[chr]] <- d
}

n_missing <- sum(sapply(1:22, function(i) is.null(all_chr[[i]])))
if (n_missing > 0) {
  cat("ERROR:", n_missing, "chromosomes missing.\n")
  quit(status = 1)
}

res <- do.call(rbind, all_chr)
cat("Total variants:", nrow(res), "\n\n")

# =====================================================================
# 2. QC
# =====================================================================
pvals <- as.numeric(res$p.value)
res_qc <- res[!is.na(pvals), ]
pvals_qc <- as.numeric(res_qc$p.value)
cat("After removing missing p-values:", nrow(res_qc), "\n")

af <- as.numeric(res_qc$AF_Allele2)
maf <- pmin(af, 1 - af)

# =====================================================================
# 3. Lambda GC
# =====================================================================
chi2 <- qchisq(pvals_qc, 1, lower.tail = FALSE)
lambda_gc <- median(chi2) / qchisq(0.5, 1)
cat(sprintf("Lambda GC: %.4f\n", lambda_gc))
cat(sprintf("Mean chi2: %.4f\n\n", mean(chi2)))

# =====================================================================
# 4. Top hits
# =====================================================================
n_gws <- sum(pvals_qc < 5e-8)
n_sug <- sum(pvals_qc < 1e-5)
cat(sprintf("Genome-wide significant (p < 5e-8): %d\n", n_gws))
cat(sprintf("Suggestive (p < 1e-5): %d\n\n", n_sug))

# =====================================================================
# 5. Manhattan plot
# =====================================================================
cat("=== Manhattan plot ===\n")
png(file.path(outdir, "manhattan.png"), width = 14, height = 6,
    units = "in", res = 150, type = "cairo")

chr_num <- as.integer(res_qc$CHR)
pos_num <- as.numeric(res_qc$POS)
logp <- -log10(pvals_qc)
logp[logp > 30] <- 30

chr_info <- data.frame(chr = 1:22, offset = 0)
for (i in 2:22) {
  chr_info$offset[i] <- chr_info$offset[i - 1] +
    max(pos_num[chr_num == (i - 1)], na.rm = TRUE) + 1e7
}

cum_pos <- pos_num
for (i in 1:22) {
  idx <- chr_num == i
  cum_pos[idx] <- pos_num[idx] + chr_info$offset[i]
}

cols <- ifelse(chr_num %% 2 == 0, "dodgerblue3", "grey40")

par(mar = c(4, 4, 2, 1))
plot(cum_pos, logp, pch = 20, cex = 0.3, col = cols,
     xlab = "Chromosome", ylab = expression(-log[10](p)),
     xaxt = "n", main = paste("Manhattan Plot -", run_name),
     ylim = c(0, max(logp, 8) + 0.5))
mid_pos <- sapply(1:22, function(i) median(cum_pos[chr_num == i], na.rm = TRUE))
axis(1, at = mid_pos, labels = 1:22, las = 2, cex.axis = 0.7)
abline(h = -log10(5e-8), col = "red", lty = 2, lwd = 1.5)
abline(h = -log10(1e-5), col = "blue", lty = 3)

dev.off()
cat("Wrote:", file.path(outdir, "manhattan.png"), "\n")

# =====================================================================
# 6. QQ plot
# =====================================================================
cat("=== QQ plot ===\n")
png(file.path(outdir, "qqplot.png"), width = 6, height = 6,
    units = "in", res = 150, type = "cairo")

n_var <- length(pvals_qc)
obs <- sort(pvals_qc)
exp_p <- (1:n_var) / (n_var + 1)

par(mar = c(4, 4, 2, 1))
plot(-log10(exp_p), -log10(obs), pch = 20, cex = 0.15, col = "dodgerblue3",
     xlab = expression(Expected ~ -log[10](p)),
     ylab = expression(Observed ~ -log[10](p)),
     main = paste("QQ Plot -", run_name))
abline(0, 1, col = "red", lwd = 1.5)
legend("topleft", legend = bquote(lambda[GC] == .(round(lambda_gc, 4))),
       bty = "n", cex = 1.2)

dev.off()
cat("Wrote:", file.path(outdir, "qqplot.png"), "\n")

# =====================================================================
# 7. Write merged results
# =====================================================================
outfile <- file.path(outdir, paste0(run_name, "_allchr.SAIGE.txt.gz"))
gz <- gzfile(outfile, "w")
write.table(res_qc, gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)
cat("Wrote:", outfile, "\n")

# =====================================================================
# 8. Summary
# =====================================================================
summary_file <- file.path(outdir, paste0(run_name, "_summary.txt"))
sink(summary_file)
cat("=== Post-GWAS QC Summary ===\n")
cat("Run:", run_name, "\n")
cat("Date:", as.character(Sys.time()), "\n\n")
cat(sprintf("Total variants: %d\n", nrow(res)))
cat(sprintf("After QC: %d\n", nrow(res_qc)))
cat(sprintf("Lambda GC: %.4f\n", lambda_gc))
cat(sprintf("Mean chi2: %.4f\n", mean(chi2)))
cat(sprintf("GWS (p < 5e-8): %d\n", n_gws))
cat(sprintf("Suggestive (p < 1e-5): %d\n", n_sug))
cat(sprintf("\nMAF distribution:\n"))
cat(sprintf("  MAF >= 0.05: %d (%.1f%%)\n", sum(maf >= 0.05, na.rm = TRUE),
            100 * mean(maf >= 0.05, na.rm = TRUE)))
cat(sprintf("  MAF 0.01-0.05: %d (%.1f%%)\n", sum(maf >= 0.01 & maf < 0.05, na.rm = TRUE),
            100 * mean(maf >= 0.01 & maf < 0.05, na.rm = TRUE)))
cat(sprintf("  MAF < 0.01: %d (%.1f%%)\n", sum(maf < 0.01, na.rm = TRUE),
            100 * mean(maf < 0.01, na.rm = TRUE)))
sink()
cat("Wrote:", summary_file, "\n")

cat("\n=== Done ===\n")
