#!/usr/bin/env Rscript
# Instrument-window models against the full-range PCA-VAE under random 10-fold
# cross-validation (manuscript Section 3.3).
#
# Window results: <dir>/<family>/cv10/<prop>.json; full-range results:
# <full-dir>/OSSL_<sensor>_PCAVAE/cv10/<prop>.json, both written by
# `train_ossl.R <family> --cv10` with the same seed, so the folds are identical
# (checked: the per-fold test sizes must match). These files hold fold metrics
# only. R2 is the fold-size-weighted mean on the log1p scale for properties in
# ossl_l1_log_transform and in original units for clay, silt, sand and pH.
# Each window is compared with the full range by the corrected resampled t-test
# of tools/paired_test.R on the ten paired fold R2, adjusted with
# Benjamini-Hochberg over all window comparisons (5% false discovery rate).
#
# Usage: Rscript tools/window_cv_table.R [--dir models_paper] [--full-dir models_v2] [--csv out.csv]

suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
source("tools/paired_test.R")
args <- commandArgs(trailingOnly = TRUE)
opt <- function(f, d) if (f %in% args) args[which(args == f) + 1L] else d
dir      <- opt("--dir", "models_paper")
full_dir <- opt("--full-dir", "models_v2")
out_csv  <- opt("--csv", NULL)

windows <- list(
  VisNIR = c("800–2500 nm" = "OSSL_VisNIR_PCAVAE_800",
             "1000–2500 nm" = "OSSL_VisNIR_PCAVAE_1000",
             "1350–2500 nm" = "OSSL_VisNIR_PCAVAE_1350"),
  MIR    = c("700–3800 cm⁻¹" = "OSSL_MIR_PCAVAE_700_3800"))

num <- function(x) if (is.null(x)) NA_real_ else as.numeric(unlist(x))
folds <- function(fp, lg) {
  pf <- jsonlite::read_json(fp)$per_fold
  n  <- vapply(pf, function(f) num(f$n_test), numeric(1))
  r2 <- vapply(pf, function(f) num((if (lg) f$log_scale else f)$R2), numeric(1))
  list(n = n, r2 = r2, R2 = sum(n * r2) / sum(n))
}

rows <- list()
for (sensor in names(windows)) {
  full_family <- paste0("OSSL_", sensor, "_PCAVAE")
  for (w in names(windows[[sensor]])) {
    fam   <- windows[[sensor]][[w]]
    props <- sub("\\.json$", "", list.files(file.path(dir, fam, "cv10"), "\\.json$"))
    for (p in props) {
      ff <- file.path(full_dir, full_family, "cv10", paste0(p, ".json"))
      if (!file.exists(ff)) next
      lg <- p %in% ossl_l1_log_transform
      fu <- folds(ff, lg)
      wi <- folds(file.path(dir, fam, "cv10", paste0(p, ".json")), lg)
      if (!identical(fu$n, wi$n)) stop("Folds differ for ", fam, " / ", p)
      pv <- corrected_t_test(wi$r2, fu$r2, fu$n)
      rows[[length(rows) + 1]] <- data.frame(sensor = sensor, window = w, prop = p,
        scale = if (lg) "log1p" else "original", full_R2 = fu$R2, window_R2 = wi$R2,
        diff = wi$R2 - fu$R2, p = pv)
    }
  }
}
res <- do.call(rbind, rows)
res$p_bh <- stats::p.adjust(res$p, "BH")
res$verdict <- verdict_of(res$p_bh, res$diff)

cat("| Sensor | Window | Properties | Mean R² full range | Mean R² window | Median ΔR² | Better | No detectable difference | Worse |\n")
cat("|---|---|---|---|---|---|---|---|---|\n")
for (w in unique(res$window)) {
  r <- res[res$window == w, ]
  cat(sprintf("| %s | %s | %d | %.3f | %.3f | %+.3f | %d | %d | %d |\n", r$sensor[1], w, nrow(r),
              mean(r$full_R2), mean(r$window_R2), stats::median(r$diff),
              sum(r$verdict == "better"), sum(r$verdict == NO_DIFF), sum(r$verdict == "worse")))
}
cat("\nLosses above 0.05 R²:\n")
for (w in unique(res$window)) {
  r <- res[res$window == w & res$diff < -0.05, ]
  cat(sprintf("  %s: %d%s\n", w, nrow(r), if (nrow(r)) paste0(" (", paste(r$prop, collapse = ", "), ")") else ""))
}

if (!is.null(out_csv)) {
  utils::write.csv(res, out_csv, row.names = FALSE)
  message("Wrote ", out_csv)
}
