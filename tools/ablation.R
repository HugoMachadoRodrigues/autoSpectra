# Ablation of the PCA-VAE under the same random 10-fold CV as the paper
# (same folds, same PCA per fold: library minus test fold, bands scaled).
# Per fold, five networks of each kind are trained on the 120 PC scores:
#   VAE : soilVAE VAEReg exactly as .fit_vae_ensemble() (recon + 1e-3 KL + y loss)
#   MLP : the same encoder and regression head with the same training settings,
#         fitted on the y loss only (no reconstruction, no KL, no sampling of z)
# Each is scored as a single network (seed 1) and as the mean of five seeds.
# Writes fold-level metrics only, one json per sensor and property (resumable).
suppressMessages(pkgload::load_all(".", quiet = TRUE)); library(data.table)
OUT <- Sys.getenv("OUT"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
QUICK <- nzchar(Sys.getenv("QUICK"))
EPOCHS <- if (QUICK) 2L else 200L
props   <- if (QUICK) "ph.h2o" else c("oc", "n.tot", "ph.h2o", "clay.tot")
sensors <- if (QUICK) "visnir" else c("visnir", "mir")
.need_soilVAE()
reticulate::py_run_string("import tensorflow as tf")
reticulate::py_set_attr(reticulate::import_main(convert = FALSE), "VAE", soilVAE:::vae_py_module())
reticulate::py_run_string("
class MLPReg(VAE.VAEReg):
    '''VAEReg encoder and regression head, trained on the y loss only.'''
    def _compute_losses(self, x, y_std, training):
        x = self._std_x(x)
        y_std = tf.reshape(tf.cast(y_std, tf.float32), (-1, 1))
        z_mean, _ = self._encode_std(x, training=training)
        y_hat = self.y_head(z_mean, training=training)
        y_loss = tf.reduce_mean(tf.square(y_std - y_hat))
        total = y_loss
        if self.losses:
            total = total + tf.add_n(self.losses)
        zero = tf.constant(0.0)
        return total, zero, zero, y_loss
")
keras <- reticulate::import("keras")
build_mlp <- function(d, seed) {
  keras$utils$set_random_seed(as.integer(seed))
  m <- reticulate::py$MLPReg(input_dim = as.integer(d), hidden_enc = reticulate::tuple(256L, 128L),
         hidden_dec = reticulate::tuple(128L, 256L), latent_dim = 32L, dropout = 0.1,
         beta_kl = 1e-3, alpha_y = 1.0, l2 = 1e-4)
  m$compile(optimizer = keras$optimizers$Adam(learning_rate = 5e-4))
  m$build(reticulate::tuple(NULL, as.integer(d))); m
}
fit_set <- function(kind, P_fit, y_fit, P_val, y_val) lapply(1:5, function(s) {
  try(keras$backend$clear_session(), silent = TRUE)
  m <- if (kind == "VAE") soilVAE::vae_build(ncol(P_fit), hidden_enc = c(256L, 128L), hidden_dec = c(128L, 256L), latent_dim = 32L, seed = s)
       else build_mlp(ncol(P_fit), s)
  soilVAE::vae_fit(m, P_fit, y_fit, P_val, y_val, epochs = EPOCHS, batch_size = 256L, patience = 15L, scale_x = "band")
  m })
score <- function(y_te, yhat, prop, bounds) { m <- metrics_original_scale(y_te, yhat, prop, bounds = bounds)
  s <- if (prop %in% ossl_l1_log_transform) m$log_scale else m
  c(R2 = as.numeric(s$R2), RMSE = as.numeric(s$RMSE), CCC = as.numeric(s$CCC)) }
for (sensor in sensors) {
  fid <- sprintf("OSSL_%s_PCAVAE", if (sensor == "mir") "MIR" else "VisNIR")
  fam <- get_family(fid); jd <- ossl_prepare(sensor, properties = ossl_l1_properties)
  pp  <- .family_training_inputs(fam, jd)
  X_lib <- pp$X[pp$has_spectra, , drop = FALSE]; g_lib <- pp$groups[pp$has_spectra]
  for (prop in props) {
    fp <- file.path(OUT, sprintf("%s_%s.json", sensor, prop)); if (file.exists(fp)) next
    y <- apply_target_transform(jd[[prop]], prop); keep <- is.finite(y) & pp$has_spectra
    X <- pp$X[keep, , drop = FALSE]; yk <- y[keep]; g <- pp$groups[keep]
    folds <- random_kfold(length(yk), k = 10L, seed = 42L, groups = g)
    if (QUICK) folds <- folds[1]
    res <- list()
    for (i in seq_along(folds)) {
      fc <- file.path(OUT, sprintf("%s_%s_fold%02d.rds", sensor, prop, i))
      if (file.exists(fc)) { res[[i]] <- readRDS(fc); next }
      te <- folds[[i]]; tr <- setdiff(seq_along(yk), te)
      pca <- .fit_pca(X_lib[!(g_lib %in% g[te]), , drop = FALSE], n_components = 120L, scale = TRUE)
      T_tr <- .project_pca(pca, X[tr, , drop = FALSE]); T_te <- .project_pca(pca, X[te, , drop = FALSE])
      vs <- .grouped_partition(length(tr), c(0.9, 0.1), g[tr], seed = 7L)
      bounds <- target_bounds(yk[tr])
      row <- list(fold = i, n_test = length(te))
      for (kind in c("VAE", "MLP")) {
        ms <- fit_set(kind, T_tr[vs[[1]], , drop = FALSE], yk[tr][vs[[1]]], T_tr[vs[[2]], , drop = FALSE], yk[tr][vs[[2]]])
        E <- .ensemble_predict(ms, T_te)
        row[[paste0(kind, "_single")]] <- as.list(score(yk[te], E[, 1], prop, bounds))
        row[[paste0(kind, "_ens5")]]   <- as.list(score(yk[te], rowMeans(E), prop, bounds))
        rm(ms, E); invisible(gc(verbose = FALSE))
      }
      res[[i]] <- row; saveRDS(row, fc)
      message(sprintf("%s/%s fold %d: VAE5 %.3f VAE1 %.3f MLP5 %.3f MLP1 %.3f (%s)", sensor, prop, i,
        row$VAE_ens5$R2, row$VAE_single$R2, row$MLP_ens5$R2, row$MLP_single$R2, format(Sys.time(), "%H:%M")))
    }
    jsonlite::write_json(list(sensor = sensor, prop = prop, scale = if (prop %in% ossl_l1_log_transform) "log1p" else "original",
                              per_fold = res), fp, auto_unbox = TRUE, digits = NA, pretty = TRUE)
  }
  rm(jd, pp, X_lib); invisible(gc(verbose = FALSE))
}
