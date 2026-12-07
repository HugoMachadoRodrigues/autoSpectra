# Aggregated data for the NeoSpectra figure (Figure 9) and the data-origin
# panel of Figure 2. The held-out soils of the
# NeoSpectra-trained PCA-VAE (grouped 80/20 split, seed 42, as in training) are
# predicted twice: by that model, trained on the handheld instrument itself,
# and by the benchtop VisNIR 1350-2500 nm PCA-VAE, trained on library spectra.
# Neither model saw these soils. Predictions are averaged over the scans of a
# soil. Writes metrics per model and 2-D histogram counts of observed against
# predicted values. No sample-level values are written.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
library(data.table)
MD  <- Sys.getenv("MODELS_FINAL", "models")
OUT <- file.path(Sys.getenv("FIG_DIR", "paper_figures"), "agg")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
own <- "OSSL_NeoSpectra_PCAVAE"; lib_fid <- "OSSL_VisNIR_PCAVAE_1350"
props <- c("oc", "n.tot", "ph.h2o", "clay.tot")
fam <- get_family(own, MD)
jd  <- ossl_prepare(fam$sensor_type, properties = props)
pp  <- .family_training_inputs(fam, jd)
LOGP <- c("oc", "n.tot")
met <- list(); hist <- list()
for (prop in props) {
  y    <- apply_target_transform(jd[[prop]], prop)
  keep <- which(is.finite(y) & pp$has_spectra)
  g    <- pp$groups[keep]
  sp   <- .grouped_partition(length(keep), c(0.80, 0.20), g, seed = 42L)
  b    <- load_pca_vae(own, prop, MD)
  stopifnot(identical(length(sp[[1]]), as.integer(b$pca$n_train)))
  te   <- keep[sp[[2]]]
  bnd  <- .load_target_bounds(own, prop, MD)
  E    <- .ensemble_predict(b$models, .project_pca(b$pca, pp$X[te, , drop = FALSE]))
  p_own <- invert_target_transform(rowMeans(E), prop, bnd)
  p_lib <- predict_soil(jd[te, , drop = FALSE], lib_fid, properties = prop, model_dir = MD)[[prop]]
  d <- data.table(soil = jd$sample_group[te], obs = jd[[prop]][te], own = p_own, lib = p_lib)
  d <- d[, .(obs = mean(obs), own = mean(own), lib = mean(lib)), by = soil]
  both <- rbind(d[, .(obs, pred = own, model = "Trained on NeoSpectra scans")],
                d[, .(obs, pred = lib, model = "Trained on benchtop library, 1350-2500 nm")])
  for (s in unique(both$model)) {
    e <- both[model == s]
    met[[length(met) + 1]] <- data.table(prop, model = s, n_soils = nrow(e),
      R2 = 1 - sum((e$obs - e$pred)^2) / sum((e$obs - mean(e$obs))^2),
      cor2 = cor(e$obs, e$pred)^2, bias = mean(e$pred - e$obs), rmse = sqrt(mean((e$pred - e$obs)^2)),
      obs_median = median(e$obs), pred_median = median(e$pred))
  }
  tr <- if (prop %in% LOGP) function(v) log10(pmax(v, 1e-2)) else identity
  both[, `:=`(xo = tr(obs), yp = tr(pred))]
  lim <- range(c(both$xo, both$yp)); br <- seq(lim[1], lim[2] + 1e-9, length.out = 51)
  both[, `:=`(bx = findInterval(xo, br, rightmost.closed = TRUE), byy = findInterval(yp, br, rightmost.closed = TRUE))]
  h <- both[, .N, by = .(model, bx, byy)]
  h[, `:=`(prop = prop, x = (br[bx] + br[bx + 1]) / 2, y = (br[byy] + br[byy + 1]) / 2, w = br[2] - br[1],
           log = prop %in% LOGP, lo = lim[1], hi = lim[2])]
  hist[[prop]] <- h[, .(prop, model, x, y, w, N, log, lo, hi)]
  message(prop, ": ", nrow(d), " held-out soils")
}
m <- rbindlist(met); print(m, digits = 3)
fwrite(m, file.path(OUT, "neospectra_two_models.csv"))
fwrite(rbindlist(hist), file.path(OUT, "neospectra_obs_pred_hist.csv"))
rm(jd, pp); invisible(gc(verbose = FALSE))

# ---- Transfer to all NeoSpectra scans, benchtop 1350-2500 nm model (Fig. 9d) ----
# Accuracy on all scans and on the scans each domain check accepts, and the
# share of scans each check flags, per property. Aggregates only.
neo <- neospectra_prepare(include_africa = TRUE)
pr  <- predict_soil(neo, lib_fid, properties = props, model_dir = MD)
r2  <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)
tf  <- list()
for (prop in props) {
  ad <- predict_applicability(neo, lib_fid, prop, MD)
  o <- neo[[prop]]; p <- pr[[prop]]; ok <- is.finite(o) & is.finite(p)
  iq <- ok & ad$in_domain_q; ib <- ok & ad$in_domain
  tf[[prop]] <- data.table(prop, n_scans = sum(ok), n_soils = uniqueN(neo$sample_group[ok]),
    R2_all = r2(o[ok], p[ok]), cor2_all = cor(o[ok], p[ok])^2,
    flag_q = 1 - mean(ad$in_domain_q[ok]), flag_q_t2 = 1 - mean(ad$in_domain[ok]),
    R2_in_q = r2(o[iq], p[iq]), R2_in_both = r2(o[ib], p[ib]))
}
tf <- rbindlist(tf); print(tf, digits = 3)
fwrite(tf, file.path(OUT, "neospectra_transfer.csv"))
rm(neo, pr); invisible(gc(verbose = FALSE))

# ---- Data origin: labelled spectra per contributing dataset (counts only) ----
org <- list()
for (sensor in c("visnir", "mir")) {
  d <- ossl_prepare(sensor, properties = ossl_l1_properties)
  wl <- get_wavelengths(d, id_col = "Soil_ID")
  has <- rowSums(is.finite(as.matrix(d[, wl$cols]))) > 0
  for (p in intersect(ossl_l1_properties, names(d))) {
    ok <- has & is.finite(d[[p]])
    if (sum(ok) < 50) next
    org[[length(org) + 1]] <- data.table(sensor, prop = p, dataset = d$dataset.code_ascii_txt[ok])[, .N, by = .(sensor, prop, dataset)]
  }
  rm(d); invisible(gc(verbose = FALSE))
}
fwrite(rbindlist(org), file.path(OUT, "data_origin.csv"))
