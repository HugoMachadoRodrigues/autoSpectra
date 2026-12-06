#!/usr/bin/env Rscript
# Leave-one-dataset-out table of the manuscript (Table 6) and the summary
# figures quoted in its text.
#
# Reads <dir>/<family>/lodo/<prop>.json, written by
# `train_ossl.R <family> --cv10 --lodo`. These files hold fold metrics only
# (no samples, no dataset names). For every property measured in at least two
# OSSL contributing datasets, fold metrics are averaged with weights
# proportional to fold size (R2 and CCC; RMSE as the root of the weighted MSE),
# on the log1p scale for properties in ossl_l1_log_transform and in original
# units for clay, silt, sand and pH.
#
# Usage: Rscript tools/lodo_table.R [--dir models_paper] [--csv out.csv] [--detail ec]
#   Markdown tables and summary lines go to stdout; --csv writes every metric.
#   The fold counts report, per sensor, the labelled samples available to the
#   regression (n_train), the spectra the PCA was fitted on (n_pca) and the test
#   samples (n_test). Result files written before n_train was recorded get it
#   as the property's labelled total minus the fold's test samples, which holds
#   when no fold was skipped (n_folds_skipped, also reported when present).
#   --detail <prop> prints, for every fold of that property, R2, RMSE and bias
#   in original units (and on the log1p scale where modelled so), and the standard deviation of the withheld values,
#   recovered from RMSE and R2 as RMSE / sqrt(1 - R2).

suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(f, d) if (f %in% args) args[which(args == f) + 1L] else d
dir     <- opt("--dir", "models_paper")
out_csv <- opt("--csv", NULL)
detail  <- opt("--detail", NULL)

families <- list(
  VisNIR = c(Cubist = "OSSL_VisNIR_Cubist", "PCA-VAE" = "OSSL_VisNIR_PCAVAE",
             "800–2500 nm" = "OSSL_VisNIR_PCAVAE_800",
             "1000–2500 nm" = "OSSL_VisNIR_PCAVAE_1000",
             "1350–2500 nm" = "OSSL_VisNIR_PCAVAE_1350"),
  MIR    = c(Cubist = "OSSL_MIR_Cubist", "PCA-VAE" = "OSSL_MIR_PCAVAE",
             "700–3800 cm⁻¹" = "OSSL_MIR_PCAVAE_700_3800"))

num <- function(x) if (is.null(x)) NA_real_ else as.numeric(unlist(x))

lodo_metrics <- function(family, prop) {
  fp <- file.path(dir, family, "lodo", paste0(prop, ".json"))
  if (!file.exists(fp)) return(NULL)
  lg <- prop %in% ossl_l1_log_transform
  pf <- jsonlite::read_json(fp)$per_fold
  g  <- function(f, k) num((if (lg) f$log_scale else f)[[k]])
  n  <- vapply(pf, function(f) num(f$n_test), numeric(1))
  r2 <- vapply(pf, g, numeric(1), "R2")
  rm <- vapply(pf, g, numeric(1), "RMSE")
  cc <- vapply(pf, g, numeric(1), "CCC")
  w  <- n / sum(n)
  data.frame(family = family, prop = prop, scale = if (lg) "log1p" else "original",
             R2 = sum(w * r2), RMSE = sqrt(sum(w * rm^2)), CCC = sum(w * cc),
             R2_median_fold = stats::median(r2), folds = length(pf),
             n = sum(n), largest_share = max(w))
}

fmt <- function(x) sub("^-", "−", ifelse(abs(x) >= 10, sprintf("%.1f", x), sprintf("%.2f", x)))
best_count <- function(m) {          # family with the highest unrounded value per property
  b <- apply(m, 1, which.max)
  stats::setNames(tabulate(b, ncol(m)), colnames(m))
}

all_rows <- list()
for (sensor in names(families)) {
  fams  <- families[[sensor]]
  props <- sort(sub("\\.json$", "", list.files(file.path(dir, fams[[1]], "lodo"), "\\.json$")), method = "radix")
  res   <- do.call(rbind, lapply(fams, function(f) do.call(rbind, lapply(props, lodo_metrics, family = f))))
  if (is.null(res)) { message("No LODO results for ", sensor, " in ", dir); next }
  res$sensor <- sensor
  all_rows[[sensor]] <- res

  wide <- function(col) sapply(fams, function(f) res[res$family == f, col][match(props, res$prop[res$family == f])])
  R2 <- matrix(wide("R2"), ncol = length(fams), dimnames = list(props, names(fams)))
  Rm <- matrix(wide("R2_median_fold"), ncol = length(fams), dimnames = list(props, names(fams)))
  ref <- res[res$family == fams[[1]], ][match(props, res$prop[res$family == fams[[1]]]), ]

  cat("\n(", if (sensor == "VisNIR") "a" else "b", ") ", sensor, "\n\n", sep = "")
  cat("| Property | Datasets | Largest dataset |", paste(names(fams), collapse = " | "), "|\n")
  cat("|", paste(rep("---", 3 + length(fams)), collapse = "|"), "|\n", sep = "")
  for (i in seq_along(props)) {
    r <- round(R2[i, ], 2); cells <- fmt(R2[i, ])
    cells[r == max(r)] <- paste0("**", cells[r == max(r)], "**")
    cat("|", props[i], "|", ref$folds[i], "|", sprintf("%.0f%%", 100 * ref$largest_share[i]), "|",
        paste(cells, collapse = " | "), "|\n")
  }
  cat("\n", sensor, ": ", length(props), " properties; one dataset holds >= 90% of the test samples for ",
      sum(ref$largest_share >= 0.9), "\n", sep = "")
  cat("  median R2:        ", paste(sprintf("%s %.2f", names(fams), apply(R2, 2, stats::median)), collapse = "; "), "\n")
  cat("  properties R2 > 0:", paste(sprintf("%s %d", names(fams), colSums(R2 > 0)), collapse = "; "), "\n")
  cat("  best (weighted):  ", paste(sprintf("%s %d", names(fams), best_count(R2)), collapse = "; "), "\n")
  cat("  best (median fold):", paste(sprintf("%s %d", names(fams), best_count(Rm)), collapse = "; "), "\n")
}

# ---- Fold counts ----
fold_counts <- function(family) {
  do.call(rbind, lapply(list.files(file.path(dir, family, "lodo"), "\\.json$", full.names = TRUE), function(fp) {
    js <- jsonlite::read_json(fp)
    pf <- js$per_fold
    nt <- vapply(pf, function(f) num(f$n_test), numeric(1))
    ntr <- vapply(pf, function(f) num(f$n_train), numeric(1))
    if (anyNA(ntr)) ntr <- sum(nt) - nt
    data.frame(prop = sub("\\.json$", "", basename(fp)), n_test = nt, n_train = ntr,
               n_pca = vapply(pf, function(f) num(f$n_pca), numeric(1)),
               skipped = num(js$n_folds_skipped) %||% NA_real_)
  }))
}
cat("\nFold counts (labelled training / PCA spectra / test):\n")
for (sensor in names(families)) {
  fc <- fold_counts(families[[sensor]][[1]])
  if (is.null(fc)) next
  cat(sprintf("  %s: %d folds; n_train %s-%s; n_pca %s-%s; n_test %s-%s; skipped folds %s\n", sensor, nrow(fc),
              format(min(fc$n_train), big.mark = ","), format(max(fc$n_train), big.mark = ","),
              format(min(fc$n_pca), big.mark = ","), format(max(fc$n_pca), big.mark = ","),
              format(min(fc$n_test), big.mark = ","), format(max(fc$n_test), big.mark = ","),
              if (all(is.na(fc$skipped))) "not recorded" else sum(unique(fc[, c("prop", "skipped")])$skipped, na.rm = TRUE)))
}

# ---- Per-fold detail for one property ----
if (!is.null(detail)) {
  for (sensor in names(families)) for (f in families[[sensor]]) {
    fp <- file.path(dir, f, "lodo", paste0(detail, ".json"))
    if (!file.exists(fp)) next
    for (x in jsonlite::read_json(fp)$per_fold) {
      r2 <- num(x$R2); rm <- num(x$RMSE)
      line <- sprintf("  %s %s: n_test %d  original units: R2 %.2f  RMSE %.3g  bias %+.3g  SD of withheld values %.3g",
                      f, detail, as.integer(num(x$n_test)), r2, rm, num(x$Bias), rm / sqrt(1 - r2))
      if (!is.null(x$log_scale))
        line <- paste0(line, sprintf("  |  log1p: R2 %.2f  RMSE %.3g  bias %+.3g",
                                     num(x$log_scale$R2), num(x$log_scale$RMSE), num(x$log_scale$Bias)))
      cat(line, "\n")
    }
  }
}

if (!is.null(out_csv)) {
  utils::write.csv(do.call(rbind, all_rows), out_csv, row.names = FALSE)
  message("Wrote ", out_csv)
}
