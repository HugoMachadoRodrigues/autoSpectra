# Diagnostics of the NeoSpectra transfer (1350-2500 nm PCA-VAE): units, bias,
# spread of predictions. Aggregates only.
#
# Usage: MODELS_FINAL=<final models> OUT=<dir> Rscript tools/neospectra_diag.R
suppressMessages(pkgload::load_all(".", quiet = TRUE)); library(data.table)
MD <- Sys.getenv("MODELS_FINAL"); OUT <- Sys.getenv("OUT"); fid <- "OSSL_VisNIR_PCAVAE_1350"
neo <- neospectra_prepare(include_africa = TRUE)
vis <- ossl_prepare("visnir", properties = c("oc", "n.tot", "ph.h2o", "clay.tot"))
cat("NeoSpectra scans", nrow(neo), " soils", length(unique(neo$sample_group)), "\n")
wl <- get_wavelengths(neo, id_col = "Soil_ID"); cat("NeoSpectra reflectance range:", range(as.matrix(neo[, wl$cols]), na.rm = TRUE), "\n")
pr <- predict_soil(neo, fid, properties = c("oc", "n.tot", "ph.h2o", "clay.tot"), model_dir = MD)
ad <- predict_applicability(neo, fid, "oc", MD)
rows <- list()
for (p in c("oc", "n.tot", "ph.h2o", "clay.tot")) {
  o <- neo[[p]]; y <- pr[[p]]; ok <- is.finite(o) & is.finite(y)
  m <- metrics_from_y(o[ok], y[ok])
  lib <- vis[[p]][is.finite(vis[[p]])]
  rows[[p]] <- data.table(prop = p, n_scans = sum(ok), n_soils = uniqueN(neo$sample_group[ok]),
    obs_median = median(o[ok]), obs_p95 = quantile(o[ok], .95), pred_median = median(y[ok]), pred_p95 = quantile(y[ok], .95),
    library_median = median(lib), library_p95 = quantile(lib, .95),
    bias = mean(y[ok] - o[ok]), rmse = sqrt(mean((y[ok] - o[ok])^2)), obs_sd = sd(o[ok]),
    R2 = m$R2, CCC = m$CCC, cor2 = cor(o[ok], y[ok])^2,
    n_inside_q = sum(ok & ad$in_domain_q))
}
res <- rbindlist(rows); print(res, digits = 3); fwrite(res, file.path(OUT, "neospectra_diag.csv"))
