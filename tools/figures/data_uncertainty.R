# Aggregated data for the uncertainty and domain figure. Rebuilds the held-out
# rows exactly as train_pca_vae() did (grouped 80/20, seed 42; halves seed 44),
# predicts them with the saved ensembles and writes only aggregates:
# coverage per nominal level, coverage and width per spread decile, and 2-D
# histogram counts of (Q, T2), and the size of each training and test split.
# No sample-level values are written.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
library(data.table)
MD  <- Sys.getenv("MODELS_FINAL", "models")
OUT <- file.path(Sys.getenv("FIG_DIR", "paper_figures"), "agg")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
props <- c("oc", "n.tot", "ph.h2o", "clay.tot")
cov_rows <- list(); dec_rows <- list(); chk <- list(); split_rows <- list()
for (fid in if (nzchar(Sys.getenv("SKIP_COV"))) character(0) else c("OSSL_VisNIR_PCAVAE", "OSSL_MIR_PCAVAE")) {
  fam <- get_family(fid, MD)
  jd  <- ossl_prepare(fam$sensor_type, properties = ossl_l1_properties)
  pp  <- .family_training_inputs(fam, jd)
  for (prop in props) {
    y    <- apply_target_transform(jd[[prop]], prop)
    keep <- is.finite(y) & pp$has_spectra
    g    <- pp$groups[keep]; X <- pp$X[keep, , drop = FALSE]; yk <- y[keep]
    sp   <- .grouped_partition(sum(keep), c(0.80, 0.20), g, seed = 42L)
    b    <- load_pca_vae(fid, prop, MD)
    if (!identical(length(sp[[1]]), as.integer(b$pca$n_train))) stop("n_train mismatch ", fid, "/", prop)
    split_rows[[length(split_rows) + 1L]] <- data.table(sensor = fam$sensor_type, prop = prop,
                                                        n_train = length(sp[[1]]), n_test = length(sp[[2]]))
    X_te <- X[sp[[2]], , drop = FALSE]; y_te <- yk[sp[[2]]]
    half <- .grouped_partition(length(y_te), c(0.5, 0.5), g[sp[[2]]], seed = 44L)
    ev   <- half[[2]]
    E    <- .ensemble_predict(b$models, .project_pca(b$pca, X_te))
    yhat <- rowMeans(E); sdv <- apply(E, 1, stats::sd)
    cf   <- b$conformal; s0 <- as.numeric(cf$s0); lv <- unlist(cf$levels); ag <- unlist(cf$alpha_grid)
    score <- abs(y_te - yhat) / (sdv + s0)
    covs <- vapply(ag, function(a) mean(score[ev] <= a), numeric(1))
    chk[[paste(fid, prop)]] <- c(stored68 = cf$test_coverage_68, now68 = mean(score[ev] <= .conformal_alpha(cf, 0.68)),
                                 stored95 = cf$test_coverage_95, now95 = mean(score[ev] <= .conformal_alpha(cf, 0.95)))
    sensor <- if (grepl("MIR", fid)) "MIR" else "VisNIR"
    cov_rows[[length(cov_rows) + 1]] <- data.table(sensor, prop, level = lv, coverage = covs, n_eval = length(ev))
    a90 <- .conformal_alpha(cf, 0.90)
    dq  <- cut(sdv[ev], quantile(sdv[ev], seq(0, 1, 0.1)), include.lowest = TRUE, labels = FALSE)
    hw  <- a90 * (sdv[ev] + s0)
    bnd <- .load_target_bounds(fid, prop, MD)
    w_orig <- invert_target_transform(yhat[ev] + hw, prop, bnd) - invert_target_transform(yhat[ev] - hw, prop, bnd)
    dec_rows[[length(dec_rows) + 1]] <- data.table(sensor, prop, decile = 1:10,
      coverage90 = tapply(score[ev] <= a90, dq, mean), rel_width = tapply(hw, dq, mean) / mean(hw),
      width_orig = tapply(w_orig, dq, median), n = as.integer(table(dq)))
    message(fid, "/", prop, " done")
  }
  rm(jd, pp); invisible(gc(verbose = FALSE))
}
if (length(chk)) {
print(do.call(rbind, chk))
fwrite(rbindlist(cov_rows), file.path(OUT, "coverage_by_level.csv"))
fwrite(rbindlist(dec_rows), file.path(OUT, "coverage_by_spread_decile.csv"))
fwrite(rbindlist(split_rows), file.path(OUT, "split_sizes.csv"))  # counts only (Fig. 2d)
}

# ---- Domain: library held-out spectra vs NeoSpectra scans, 1350-2500 nm model ----
fid <- "OSSL_VisNIR_PCAVAE_1350"; prop <- "oc"
fam <- get_family(fid, MD)
jd  <- ossl_prepare(fam$sensor_type, properties = ossl_l1_properties)
pp  <- .family_training_inputs(fam, jd)
y    <- apply_target_transform(jd[[prop]], prop); keep <- is.finite(y) & pp$has_spectra
X    <- pp$X[keep, , drop = FALSE]; g <- pp$groups[keep]
sp   <- .grouped_partition(sum(keep), c(0.80, 0.20), g, seed = 42L)
pca  <- readRDS(file.path(MD, fid, "models", paste0(prop, "_pcavae.rds")))$pca
stopifnot(identical(length(sp[[1]]), as.integer(pca$n_train)))
sdev <- .pca_sdev(pca)
info <- jsonlite::read_json(file.path(MD, fid, "models", paste0(prop, "_metrics.json")))
ucl_q <- as.numeric(info$latent$ucl_q)
ucl_t2 <- as.numeric(quantile(hotelling_t2(.project_pca(pca, X[sp[[1]], , drop = FALSE]), sdev), 0.99))
lib <- data.table(q = predict_q_statistic(pca, X[sp[[2]], , drop = FALSE], ucl_q)$q_stat,
                  t2 = hotelling_t2(.project_pca(pca, X[sp[[2]], , drop = FALSE]), sdev))
rm(jd, pp, X); invisible(gc(verbose = FALSE))
neo <- neospectra_prepare(include_africa = TRUE)   # all scans, as in Table 7
ad  <- predict_applicability(neo, fid, prop, MD)
nd  <- data.table(q = ad$score, t2 = ad$t2)
dom <- rbind(lib[, src := "Library, held-out"], nd[, src := "NeoSpectra"])
dom[, lq := log10(q / ucl_q)][, lt := log10(t2 / ucl_t2)]
print(dom[, as.list(quantile(lq, c(0, .01, .5, .99, 1))), by = src]); print(dom[, as.list(quantile(lt, c(0, .01, .5, .99, 1))), by = src])
lo_b <- -4; hi_b <- 3; br_q <- seq(lo_b, hi_b, by = 0.05); br_t <- seq(lo_b, hi_b, by = 0.05)
dom[, bq := findInterval(pmin(pmax(lq, lo_b + 1e-6), hi_b - 1e-6), br_q)][, bt := findInterval(pmin(pmax(lt, lo_b + 1e-6), hi_b - 1e-6), br_t)]
h <- dom[, .N, by = .(src, bq, bt)][, `:=`(lq = br_q[bq] + 0.025, lt = br_t[bt] + 0.025)]
fwrite(h[, .(src, lq, lt, N)], file.path(OUT, "domain_hist2d.csv"))
sm <- dom[, .(n = .N, in_q = mean(lq <= 0), in_t2 = mean(lt <= 0), in_both = mean(lq <= 0 & lt <= 0)), by = src]
fwrite(sm, file.path(OUT, "domain_summary.csv")); print(sm)
