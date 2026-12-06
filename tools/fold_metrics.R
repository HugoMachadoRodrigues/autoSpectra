#!/usr/bin/env Rscript
# Fold-level metrics behind the tables and Figs. 3-5 and 7 of the manuscript,
# gathered into one CSV so that they can be checked and the panels rebuilt
# without retraining.
#
# Every row is one fold of one model (level "fold"), or all its out-of-fold
# predictions taken together (level "pooled", with cor2): sizes (labelled training samples,
# spectra in the PCA, test samples) and accuracy (R2, RMSE, bias, CCC, RPIQ),
# in original units and, for log1p-modelled properties, on the log1p scale.
# The inputs hold fold metrics only, and so does the output: no spectrum,
# laboratory value, prediction, sample identifier or dataset name.
#
# Usage:
#   Rscript tools/fold_metrics.R --cv10 models_v2 --cv10-kssl models_kssl_v2 \
#     --windows models_paper --lodo models_paper_v2 \
#     --ablation models_paper_v2/ablation --out tools/paper_metrics/fold_metrics.csv
#
# n_train is read from the result file where R/train_cv.R recorded it (runs
# after autoSpectra 0.5.1). Older files give it as the property's labelled total
# minus the fold's test samples, which holds when no fold was skipped; for the
# random 10-fold runs that total is the sum of the test samples over the folds.
# The neural networks hold out a grouped tenth of n_train for early stopping.

args <- commandArgs(trailingOnly = TRUE)
opt  <- function(f, d = NULL) if (f %in% args) args[which(args == f) + 1L] else d
num  <- function(x) if (is.null(x)) NA_real_ else as.numeric(unlist(x))[1]

KEYS <- c("R2", "RMSE", "Bias", "CCC", "RPIQ", "cor2")

json_rows <- function(dir, sub, experiment, keep = function(f) TRUE) {
  if (is.null(dir)) return(NULL)
  fams <- Filter(keep, list.dirs(dir, recursive = FALSE, full.names = FALSE))
  out <- list()
  for (fam in fams) for (fp in list.files(file.path(dir, fam, sub), "\\.json$", full.names = TRUE)) {
    js <- jsonlite::read_json(fp)
    pf <- js$per_fold
    if (!length(pf)) next
    nt  <- vapply(pf, function(f) num(f$n_test), numeric(1))
    ntr <- vapply(pf, function(f) num(f$n_train), numeric(1))
    if (anyNA(ntr)) ntr <- sum(nt) - nt
    for (i in seq_along(pf)) {
      f <- pf[[i]]
      base <- data.frame(experiment = experiment, family = fam,
                         property = sub("\\.json$", "", basename(fp)), level = "fold", fold = i,
                         n_train = ntr[i], n_pca = num(f$n_pca), n_test = nt[i])
      sc <- list(original = f)
      if (!is.null(f$log_scale)) sc$log1p <- f$log_scale
      for (s in names(sc))
        out[[length(out) + 1L]] <- cbind(base, model = NA_character_, scale = s,
          as.data.frame(stats::setNames(lapply(KEYS, function(k) num(sc[[s]][[k]])), KEYS)))
    }
    # Metrics of all out-of-fold predictions taken together (cor2 is the
    # squared correlation the OSSL models report)
    if (!is.null(js$pooled)) {
      base <- data.frame(experiment = experiment, family = fam,
                         property = sub("\\.json$", "", basename(fp)), level = "pooled", fold = NA_real_,
                         n_train = NA_real_, n_pca = NA_real_, n_test = num(js$pooled$n))
      sc <- list(original = js$pooled)
      if (!is.null(js$pooled$log_scale)) sc$log1p <- js$pooled$log_scale
      for (s in names(sc))
        out[[length(out) + 1L]] <- cbind(base, model = NA_character_, scale = s,
          as.data.frame(stats::setNames(lapply(KEYS, function(k) num(sc[[s]][[k]])), KEYS)))
    }
  }
  do.call(rbind, out)
}

ablation_rows <- function(dir) {
  if (is.null(dir)) return(NULL)
  out <- list()
  for (fp in list.files(dir, "\\.json$", full.names = TRUE)) {
    js <- jsonlite::read_json(fp)
    fam <- sprintf("OSSL_%s_ablation", if (js$sensor == "mir") "MIR" else "VisNIR")
    for (f in js$per_fold) for (m in c("VAE_single", "VAE_ens5", "MLP_single", "MLP_ens5")) {
      r <- f[[m]]
      out[[length(out) + 1L]] <- data.frame(
        experiment = "ablation_cv10", family = fam, property = js$prop, level = "fold", fold = num(f$fold),
        n_train = NA_real_, n_pca = NA_real_, n_test = num(f$n_test), model = m, scale = js$scale,
        R2 = num(r$R2), RMSE = num(r$RMSE), Bias = NA_real_, CCC = num(r$CCC), RPIQ = NA_real_, cor2 = NA_real_)
    }
  }
  do.call(rbind, out)
}

is_window <- function(f) grepl("_PCAVAE_", f)
res <- rbind(
  json_rows(opt("--cv10"),      "cv10", "cv10_ossl",   function(f) !is_window(f)),
  json_rows(opt("--cv10-kssl"), "cv10", "cv10_kssl",   function(f) !is_window(f)),
  json_rows(opt("--windows"),   "cv10", "cv10_window", is_window),
  json_rows(opt("--lodo"),      "lodo", "lodo"),
  ablation_rows(opt("--ablation")))
if (is.null(res)) stop("No result files found; see the usage line in the header")

out <- opt("--out", "fold_metrics.csv")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
num_cols <- c(KEYS)
res[num_cols] <- lapply(res[num_cols], signif, 6)
utils::write.csv(res, out, row.names = FALSE, na = "")
message(sprintf("Wrote %s: %d rows (%s)", out, nrow(res),
                paste(sprintf("%s %d", names(table(res$experiment)), table(res$experiment)), collapse = ", ")))
