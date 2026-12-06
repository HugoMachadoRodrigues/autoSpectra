# R/train_cv.R - 10-fold cross-validation with refitting (Safanelli 2025)
#
# Per Safanelli (Methods, p.10): "The evaluation of the models was performed
# with a 10-fold external cross-validation (outer) of the tuned models using
# RMSE, mean error (bias), R-squared (R2), Lin's CCC, and RPIQ."
#
# Strategy:
#   - 10 random folds across the full OSSL training corpus
#   - For each fold: hold out test set, refit response model on remaining 9
#   - log1p target transform applied for skewed properties
#   - Return per-fold metrics (mean +/- SD reported in metrics_summary.json)
#
# An optional --lodo flag (Leave-One-Dataset-Out) is also supported for
# stricter cross-instrument evaluation, where each fold withholds an entire
# OSSL contributing dataset. This is a more honest cross-sensor estimate
# than random k-fold.

# ---- Fold construction ---------------------------------------------------

#' Build random 10-fold indices (Safanelli default)
#'
#' @param n Number of samples
#' @param k Number of folds (default 10)
#' @param seed RNG seed
#' @param groups Optional vector of length \code{n}; rows sharing a value are
#'   always in the same fold (e.g. repeat visits of one LUCAS point)
#' @return List of length k; each element is integer vector of test indices
#' @examples
#' folds <- random_kfold(20, k = 5)
#' lengths(folds)
#' @export
random_kfold <- function(n, k = 10L, seed = 42L, groups = NULL) {
  set.seed(seed)
  if (is.null(groups)) {
    fold_id <- sample(rep(seq_len(k), length.out = n))
  } else {
    stopifnot(length(groups) == n)
    ug      <- unique(groups)
    g_fold  <- sample(rep(seq_len(k), length.out = length(ug)))
    fold_id <- g_fold[match(groups, ug)]
  }
  lapply(seq_len(k), function(fold) which(fold_id == fold))
}

#' Build Leave-One-Dataset-Out (LODO) k-fold indices
#'
#' Each fold withholds all samples from one OSSL contributing dataset.
#' Datasets are randomly assigned to folds when there are more datasets
#' than folds.
#'
#' @param dataset_col Character vector of dataset labels (one per sample)
#' @param k Number of folds (default 10)
#' @param seed RNG seed
#' @return List of length k of integer test-index vectors
#' @examples
#' folds <- stratified_kfold(rep(c("A", "B"), each = 10), k = 5)
#' lengths(folds)
#' @export
stratified_kfold <- function(dataset_col, k = 10L, seed = 42L) {
  set.seed(seed)
  datasets <- unique(dataset_col)
  ds_order <- sample(datasets)
  ds_fold  <- setNames(((seq_along(ds_order) - 1L) %% k) + 1L, ds_order)
  folds    <- lapply(seq_len(k),
                     function(f) which(ds_fold[dataset_col] == f))
  folds
}

# ---- Per-property k-fold CV (Safanelli outer loop) -----------------------

#' Perform 10-fold CV with refitting for one (family, property) combination
#'
#' Dispatches to either VAE or Cubist+PCA training on each fold based on the
#' family's algorithm.
#'
#' @param X Numeric matrix of model-ready spectra (Cubist), or for masked-VAE
#'   families the resampled, unpreprocessed spectra with uncovered bands
#'   \code{NA} (see \code{train_maskedVAE()})
#' @param y Numeric target vector
#' @param family_id Family identifier
#' @param prop Soil property name
#' @param folds List of integer test-index vectors (from \code{random_kfold()}
#'   or \code{stratified_kfold()})
#' @param fam Family list from \code{model_registry}
#' @param mask Coverage mask for masked-VAE families (derived from the
#'   \code{NA} pattern of \code{X} if omitted)
#' @param groups Optional sample group per row, used for the inner folds
#' @param X_lib For the PCA families: the spectral library the PCA is fitted
#'   on, normally every spectrum of the sensor with or without a value for
#'   \code{prop}. Each fold fits its PCA on the library minus the test fold's
#'   samples (matched by \code{lib_groups}), so no test spectrum shapes the
#'   basis. \code{NULL} fits the PCA on the fold's training rows only.
#' @param lib_groups Sample group per row of \code{X_lib}, on the same labels
#'   as \code{groups}
#' @param lib_datasets,datasets Contributing dataset of each row of
#'   \code{X_lib} and of \code{X}. When both are given (leave-one-dataset-out),
#'   every library spectrum of a dataset in the test fold is left out of the
#'   PCA, labelled for this property or not, so the held-out dataset is unseen
#'   by every fitted step.
#' @param pca_scale Scale each band to unit variance before the PCA (the OSSL
#'   choice; see \code{.fit_pca()})
#' @param ... Extra args forwarded to per-fold trainers
#' @return List with per-fold metrics, their mean/SD, and \code{pooled}:
#'   metrics of all out-of-fold predictions taken together, including
#'   \code{cor2} (squared Pearson correlation, the R2 the OSSL models report),
#'   with \code{log_scale} for log1p-modelled properties.
#'   The out-of-fold predictions themselves are not returned or stored: they
#'   are one value per OSSL sample.
#' @export
cv_train_property <- function(X, y, family_id, prop, folds, fam,
                              mask = NULL, groups = NULL,
                              X_lib = NULL, lib_groups = NULL,
                              lib_datasets = NULL, datasets = NULL,
                              pca_scale = FALSE, ...) {
  algo  <- fam$algorithm %||% "vae"
  k     <- length(folds)
  per_fold <- vector("list", k)
  n_skipped <- 0L
  if (is.null(groups)) groups <- seq_along(y)
  if (!is.null(X_lib) && (is.null(lib_groups) || length(lib_groups) != nrow(X_lib)))
    stop("X_lib needs lib_groups, one per row")
  # Out-of-fold predictions (original and modelling scale), in memory only
  oof_obs <- oof_pred <- oof_obs_m <- oof_pred_m <- rep(NA_real_, length(y))

  for (i in seq_len(k)) {
    te <- folds[[i]]
    tr <- setdiff(seq_along(y), te)
    if (length(te) == 0L) next   # LODO with fewer datasets than folds
    if (length(tr) < 50L || length(te) < 5L) {
      n_skipped <- n_skipped + 1L
      message(sprintf("    fold %d/%d skipped: %d labelled training and %d test samples (minimum 50 and 5)",
                      i, k, length(tr), length(te)))
      next
    }
    X_pca <- if (!is.null(X_lib) && algo %in% c("cubist_pca", "pca_vae"))
      X_lib[.pca_library_rows(lib_groups, groups[te], lib_datasets,
                              if (!is.null(datasets)) datasets[te]), , drop = FALSE]
    n_pca <- if (is.null(X_pca)) length(tr) else nrow(X_pca)

    if (identical(algo, "vae_masked")) {
      mk <- if (is.null(mask)) mask_from_coverage(X) else mask
      mets <- .cv_one_fold_vae_masked(X[tr, , drop = FALSE], y[tr],
                                      X[te, , drop = FALSE], y[te],
                                      family_id, prop, fam,
                                      mask_tr = mk[tr, , drop = FALSE],
                                      mask_te = mk[te, , drop = FALSE],
                                      groups_tr = groups[tr], ...)
    } else if (identical(algo, "vae")) {
      mets <- .cv_one_fold_vae(X[tr, ], y[tr], X[te, ], y[te],
                               family_id, prop, ...)
    } else if (identical(algo, "cubist_pca")) {
      mets <- .cv_one_fold_cubist(X[tr, ], y[tr], X[te, ], y[te],
                                  prop = prop, groups_tr = groups[tr],
                                  X_pca = X_pca, pca_scale = pca_scale, ...)
    } else if (identical(algo, "pca_vae")) {
      mets <- .cv_one_fold_pca_vae(X[tr, ], y[tr], X[te, ], y[te],
                                   prop = prop, groups_tr = groups[tr],
                                   X_pca = X_pca, pca_scale = pca_scale)
    } else {
      stop("Unknown algorithm: ", algo)
    }
    rm(X_pca)
    # Every worker returns its test predictions in original units in $.oof;
    # they go into the pooled metrics and are dropped from what is saved.
    # Labelled rows of the property available to the regression (the neural
    # networks hold out a grouped tenth of them for early stopping), next to
    # the number of spectra the PCA was fitted on, labelled or not.
    mets$n_train <- length(tr)
    mets$n_pca   <- n_pca
    if (!is.null(mets$.oof)) {
      mets$n_clipped <- mets$.oof$n_clipped
      oof_obs[te]    <- mets$.oof$obs
      oof_pred[te]   <- mets$.oof$pred
      oof_obs_m[te]  <- mets$.oof$obs_m
      oof_pred_m[te] <- mets$.oof$pred_m
      mets$.oof      <- NULL
    }
    per_fold[[i]] <- mets
    # Progress line: CV of the large OSSL sets takes hours per property
    message(sprintf("    fold %d/%d  R2=%.3f  (%s)", i, k, as.numeric(mets$R2),
                    format(Sys.time(), "%H:%M")))
  }

  ok        <- !vapply(per_fold, is.null, logical(1))
  fold_mets <- per_fold[ok]
  if (length(fold_mets) == 0L) return(NULL)

  agg <- .aggregate_fold_metrics(fold_mets)
  pooled <- .pooled_oof_metrics(oof_obs, oof_pred)
  if (!is.null(pooled) && prop %in% ossl_l1_log_transform)
    pooled$log_scale <- .pooled_oof_metrics(oof_obs_m, oof_pred_m)
  rm(oof_obs, oof_pred, oof_obs_m, oof_pred_m)
  list(per_fold = fold_mets, mean_sd = agg, pooled = pooled,
       n_folds = sum(lengths(folds) > 0L), n_folds_analysed = sum(ok), n_folds_skipped = n_skipped,
       pca_fit = if (is.null(X_lib)) "training rows"
                 else if (!is.null(lib_datasets) && !is.null(datasets)) "library minus test datasets"
                 else "library minus test fold",
       pca_scale = isTRUE(pca_scale))
}

# Library rows that may enter a fold's PCA: never a test sample, and with
# datasets given (leave-one-dataset-out) no spectrum of a test dataset either.
.pca_library_rows <- function(lib_groups, test_groups, lib_datasets = NULL,
                              test_datasets = NULL) {
  keep <- !(lib_groups %in% test_groups)
  if (!is.null(lib_datasets) && !is.null(test_datasets))
    keep <- keep & !(lib_datasets %in% unique(test_datasets))
  keep
}

# Metrics of all out-of-fold predictions taken together (original units).
# Aggregates only: the vectors are not part of the result.
.pooled_oof_metrics <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  if (sum(ok) < 3L) return(NULL)
  m <- metrics_from_y(obs[ok], pred[ok])
  m$cor2 <- stats::cor(obs[ok], pred[ok])^2
  m$n    <- sum(ok)
  m
}

# Test-fold predictions for the pooled metrics: original units, and the
# modelling scale (log1p for skewed properties, prediction clamped to the
# calibration range) as metrics_original_scale() scores them.
.oof_pair <- function(y_te, yhat, prop, bounds) {
  pm <- yhat
  n_clip <- 0L
  if (!is.null(bounds) && is.finite(bounds$lo) && is.finite(bounds$hi)) {
    n_clip <- sum(is.finite(yhat) & (yhat < bounds$lo | yhat > bounds$hi))
    pm <- pmin(pmax(pm, bounds$lo), bounds$hi)
  }
  list(obs   = invert_target_transform(y_te, prop, bounds = NULL),
       pred  = invert_target_transform(yhat, prop, bounds = bounds),
       obs_m = y_te, pred_m = pm, n_clipped = n_clip)
}

# ---- Per-fold workers ----------------------------------------------------

.cv_one_fold_cubist <- function(X_tr, y_tr, X_te, y_te,
                                prop            = NULL,
                                n_components    = 120L,
                                committees_grid = c(1L, 5L, 10L, 15L, 20L),
                                k_inner         = 5L,
                                inner_subset_n  = 2000L,
                                groups_tr       = NULL,
                                X_pca           = NULL,
                                pca_scale       = FALSE,
                                ...) {
  if (!requireNamespace("Cubist", quietly = TRUE))
    stop("Package 'Cubist' is required.")
  pca   <- .fit_pca(X_pca %||% X_tr, n_components = n_components, scale = pca_scale)
  T_tr  <- if (is.null(X_pca)) pca$scores else .project_pca(pca, X_tr)
  pca$scores <- NULL
  tune  <- .tune_cubist_committees(T_tr, y_tr,
                                   committees_grid = committees_grid,
                                   k_inner         = k_inner,
                                   inner_subset_n  = inner_subset_n,
                                   groups          = groups_tr)
  mdl   <- .cubist_fit(x = T_tr, y = y_tr,
                          committees = tune$best_committees)
  T_te  <- .project_pca(pca, X_te)
  yhat  <- .cubist_predict(mdl, T_te)
  # Back-transform log1p for original-scale metrics (Safanelli comparability)
  bounds <- target_bounds(y_tr)
  mets <- metrics_original_scale(y_te, yhat, prop, bounds = bounds)
  mets$committees <- tune$best_committees
  mets$n_test     <- length(y_te)
  mets$.oof       <- .oof_pair(y_te, yhat, prop, bounds)
  mets
}

# Same PCA input as the Cubist fold; the regression model is a soilVAE
# ensemble. A grouped tenth of the fold's training rows drives early stopping.
.cv_one_fold_pca_vae <- function(X_tr, y_tr, X_te, y_te, prop = NULL,
                                 n_components = 120L, n_seeds = 5L,
                                 groups_tr = NULL, X_pca = NULL,
                                 pca_scale = FALSE) {
  pca  <- .fit_pca(X_pca %||% X_tr, n_components = n_components, scale = pca_scale)
  T_tr <- if (is.null(X_pca)) pca$scores else .project_pca(pca, X_tr)
  pca$scores <- NULL
  if (is.null(groups_tr)) groups_tr <- seq_along(y_tr)
  vs  <- .grouped_partition(length(y_tr), c(0.9, 0.1), groups_tr, seed = 7L)
  models <- .fit_vae_ensemble(T_tr[vs[[1]], , drop = FALSE], y_tr[vs[[1]]],
                              T_tr[vs[[2]], , drop = FALSE], y_tr[vs[[2]]],
                              n_seeds = n_seeds)
  yhat <- rowMeans(.ensemble_predict(models, .project_pca(pca, X_te)))
  bounds <- target_bounds(y_tr)
  mets <- metrics_original_scale(y_te, yhat, prop, bounds = bounds)
  mets$n_seeds <- n_seeds
  mets$n_test  <- length(y_te)
  mets$.oof    <- .oof_pair(y_te, yhat, prop, bounds)
  mets
}

.cv_one_fold_vae <- function(X_tr, y_tr, X_te, y_te,
                             family_id, prop,
                             epochs           = 80L,
                             batch_size       = 32L,
                             val_split        = 0.15,
                             patience_es      = 10L,
                             patience_rl      = 5L,
                             latent_dim       = 16L,
                             kl_beta          = 1e-3,
                             kl_warmup_epochs = 30L,
                             ...) {
  if (!requireNamespace("keras3", quietly = TRUE))
    stop("Package 'keras3' is required.")

  mean_y <- mean(y_tr, na.rm = TRUE)
  sd_y   <- sd(y_tr, na.rm = TRUE); if (!is.finite(sd_y) || sd_y == 0) sd_y <- 1
  y_z    <- (y_tr - mean_y) / sd_y

  mdl <- build_soilVAE(ncol(X_tr), latent_dim = latent_dim)
  cbs <- .vae_callbacks(patience_es, patience_rl, kl_beta, kl_warmup_epochs)
  mdl |> keras3::fit(
    x                = as.matrix(X_tr),
    y                = list(as.matrix(X_tr), y_z),
    epochs           = epochs,
    batch_size       = batch_size,
    validation_split = val_split,
    callbacks        = cbs,
    verbose          = 0
  )
  yhat <- .extract_prediction(mdl, X_te) * sd_y + mean_y
  bounds <- target_bounds(y_tr)
  mets <- metrics_original_scale(y_te, yhat, prop, bounds = bounds)
  mets$n_test <- length(y_te)
  mets$.oof   <- .oof_pair(y_te, yhat, prop, bounds)
  mets
}

.cv_one_fold_vae_masked <- function(X_tr, y_tr, X_te, y_te,
                                    family_id, prop, fam,
                                    mask_tr          = NULL,
                                    mask_te          = NULL,
                                    groups_tr        = NULL,
                                    epochs           = 80L,
                                    batch_size       = 64L,
                                    val_split        = 0.15,
                                    patience_es      = 10L,
                                    patience_rl      = 5L,
                                    latent_dim       = 16L,
                                    kl_beta          = 1e-3,
                                    kl_warmup_epochs = 30L,
                                    n_aug_copies     = 2L,
                                    ...) {
  if (!requireNamespace("keras3", quietly = TRUE))
    stop("Package 'keras3' is required.")
  # X_tr / X_te are resampled, unpreprocessed spectra (see train_maskedVAE()).
  if (is.null(mask_tr)) mask_tr <- mask_from_coverage(X_tr)
  if (is.null(mask_te)) mask_te <- mask_from_coverage(X_te)
  if (is.null(groups_tr)) groups_tr <- seq_len(nrow(X_tr))

  mean_y <- mean(y_tr, na.rm = TRUE)
  sd_y   <- stats::sd(y_tr, na.rm = TRUE); if (!is.finite(sd_y) || sd_y == 0) sd_y <- 1
  y_z    <- (y_tr - mean_y) / sd_y

  # Early-stopping rows: whole samples, never copies of fitted ones
  vf     <- .grouped_partition(nrow(X_tr), c(1 - val_split, val_split),
                               groups_tr, seed = 43L)
  .augmented <- function(rows, seed) {
    aug <- spectral_dropout(X_tr[rows, , drop = FALSE], wavegrid = fam$wavegrid,
                            sensor_type = fam$sensor_type, n_copies = n_aug_copies,
                            seed = seed, mask = mask_tr[rows, , drop = FALSE],
                            steps = fam$preprocess)
    list(x = .pack_masked_input(aug$X, aug$mask),
         y = list(.pack_masked_target(aug$X, aug$mask),
                  rep(y_z[rows], times = n_aug_copies + 1L)))
  }
  fit_set <- .augmented(vf[[1]], 42L)
  val_set <- .augmented(vf[[2]], 43L)

  d_spec <- ncol(X_tr)
  mdl <- build_maskedVAE(d_spec, latent_dim = latent_dim)
  cbs <- .vae_callbacks(patience_es, patience_rl, kl_beta, kl_warmup_epochs)
  mdl |> keras3::fit(
    x               = fit_set$x,
    y               = fit_set$y,
    validation_data = list(val_set$x, val_set$y),
    epochs          = epochs,
    batch_size      = batch_size,
    callbacks       = cbs,
    verbose         = 0
  )
  rm(fit_set, val_set)
  X_te_in <- .pack_masked_input(.model_input_under_mask(X_te, mask_te, fam$preprocess),
                                mask_te)
  yhat    <- .extract_prediction(mdl, X_te_in) * sd_y + mean_y
  bounds <- target_bounds(y_tr)
  mets <- metrics_original_scale(y_te, yhat, prop, bounds = bounds)
  mets$n_test <- length(y_te)
  mets$.oof   <- .oof_pair(y_te, yhat, prop, bounds)
  mets
}

# ---- Aggregation ---------------------------------------------------------

.aggregate_fold_metrics <- function(fold_mets) {
  keys <- c("RMSE", "Bias", "R2", "RPIQ", "CCC")
  out  <- list()
  for (k in keys) {
    vals <- vapply(fold_mets,
                   function(m) suppressWarnings(as.numeric(m[[k]])),
                   numeric(1))
    out[[paste0(k, "_mean")]] <- mean(vals, na.rm = TRUE)
    out[[paste0(k, "_sd")]]   <- stats::sd(vals, na.rm = TRUE)
  }
  out$n_folds <- length(fold_mets)
  out$n_test  <- sum(vapply(fold_mets,
                            function(m) m$n_test %||% NA_integer_,
                            integer(1)), na.rm = TRUE)
  out
}
