# Coverage and width of the intervals as predict_soil() delivers them
# (back-transformed and bounded), on the evaluation half of the held-out set.
# Also: coverage before bounding, and the PCA-VAE with the finite-sample
# corrected quantile. Writes aggregates only.
#
# Usage: MODELS_FINAL=<final models> OUT=<dir> Rscript tools/coverage_delivered.R
suppressMessages(pkgload::load_all(".", quiet = TRUE)); library(data.table)
MD <- Sys.getenv("MODELS_FINAL"); OUT <- Sys.getenv("OUT")
props <- c("oc", "n.tot", "ph.h2o", "clay.tot"); levs <- c(0.68, 0.90, 0.95)
rows <- list()
for (sensor in c("visnir", "mir")) {
  jd <- ossl_prepare(sensor, properties = ossl_l1_properties)
  for (algo in c("Cubist", "PCAVAE")) {
    fid <- sprintf("OSSL_%s_%s", if (sensor == "mir") "MIR" else "VisNIR", algo)
    fam <- get_family(fid, MD); pp <- .family_training_inputs(fam, jd)
    for (prop in props) {
      y <- apply_target_transform(jd[[prop]], prop); keep <- is.finite(y) & pp$has_spectra
      X <- pp$X[keep, , drop = FALSE]; g <- pp$groups[keep]; yk <- y[keep]
      sp <- .grouped_partition(sum(keep), c(0.8, 0.2), g, seed = 42L)
      X_te <- X[sp[[2]], , drop = FALSE]; y_te <- yk[sp[[2]]]
      half <- .grouped_partition(length(y_te), c(0.5, 0.5), g[sp[[2]]], seed = 44L)
      cal <- half[[1]]; ev <- half[[2]]
      bounds <- .load_target_bounds(fid, prop, MD)
      obs <- invert_target_transform(y_te[ev], prop, bounds = NULL)
      for (lv in levs) {
        r <- if (algo == "Cubist") .predict_one_cubist(fid, prop, X_te[ev, , drop = FALSE], MD, with_pi = TRUE, confidence = lv)
             else .predict_one_pca_vae(fid, prop, X_te[ev, , drop = FALSE], MD, with_pi = TRUE, confidence = lv)
        lo_m <- r$pi_lo; hi_m <- r$pi_hi
        lo <- invert_target_transform(lo_m, prop, bounds = bounds); hi <- invert_target_transform(hi_m, prop, bounds = bounds)
        cov_raw <- mean(y_te[ev] >= lo_m & y_te[ev] <= hi_m)
        cov_del <- mean(obs >= lo & obs <= hi)
        clipped <- mean(lo_m < bounds$lo | hi_m > bounds$hi)
        rows[[length(rows) + 1]] <- data.table(sensor, family = algo, prop, level = lv, n_cal = length(cal), n_eval = length(ev),
          cov_model_scale = cov_raw, cov_delivered = cov_del, share_bounded = clipped,
          width_median = median(hi - lo), width_mean = mean(hi - lo), obs_sd = sd(obs))
      }
      if (algo == "PCAVAE") {   # finite-sample corrected quantile on the same calibration scores
        b <- load_pca_vae(fid, prop, MD); E <- .ensemble_predict(b$models, .project_pca(b$pca, X_te))
        yh <- rowMeans(E); s <- apply(E, 1, sd); s0 <- as.numeric(b$conformal$s0)
        sc <- abs(y_te - yh) / (s + s0)
        for (lv in levs) rows[[length(rows) + 1]] <- data.table(sensor, family = "PCAVAE_finite_sample", prop, level = lv,
          n_cal = length(cal), n_eval = length(ev), cov_model_scale = mean(sc[ev] <= .conformal_quantile(sc[cal], lv)),
          cov_delivered = NA_real_, share_bounded = NA_real_, width_median = NA_real_, width_mean = NA_real_, obs_sd = NA_real_)
      }
      message(fid, "/", prop, " done")
    }
    rm(pp); invisible(gc(verbose = FALSE))
  }
  rm(jd); invisible(gc(verbose = FALSE))
}
res <- rbindlist(rows); fwrite(res, file.path(OUT, "coverage_delivered.csv"))
print(res[, .(sensor, family, prop, level, cov_model_scale = round(100 * cov_model_scale, 1), cov_delivered = round(100 * cov_delivered, 1),
              bounded = round(100 * share_bounded, 2), width = signif(width_median, 3), n_cal, n_eval)])
