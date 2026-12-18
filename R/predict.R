# R/predict.R - Prediction functions for autoSpectra
#
# Dispatches by family algorithm:
#   "vae_masked" -> masked-VAE (auto-builds mask from instrument coverage)
#   "vae"        -> standard VAE (full coverage required)
#   "cubist_pca" -> Cubist + PCA(120) (Safanelli replication)
#   "pca_vae"    -> PCA(120) + soilVAE ensemble (same input as Cubist)
#
# Predictions are automatically back-transformed for properties that were
# log1p-transformed at training time (per Safanelli 2025 Methods).

# ---- Top-level prediction ------------------------------------------------

#' Predict soil properties from a spectral data frame
#'
#' Resamples user spectra to the family's canonical grid, applies the family's
#' preprocessing pipeline (Safanelli's SNV for Cubist; SG-smooth + masked SNV
#' for masked VAE), generates a per-sample coverage mask from the resampled
#' \code{NA} pattern, and dispatches to the appropriate model loader.
#'
#' @param df Data frame with a \code{Soil_ID} column and numeric spectral
#'   columns named by wavelength (nm) or wavenumber (cm-1)
#' @param family_id Family identifier from \code{model_registry}
#' @param properties Properties to predict (default: all)
#' @param model_dir Root directory where models are stored
#' @param disable_pp Skip preprocessing (debug only)
#' @param with_pi Include prediction intervals when available (Cubist family)
#' @param confidence Confidence level for prediction intervals (default 0.68;
#'   models trained with this version support 0.50 to 0.99)
#' @return Data frame with \code{Soil_ID}, one column per predicted property,
#'   and (when \code{with_pi=TRUE}) \code{*_lo}/\code{*_hi} interval columns
#' @examples
#' \donttest{
#' # Downloads the Cubist models (about 30 MB) into a temporary directory
#' d <- file.path(tempdir(), "autoSpectra-models")
#' download_ossl_models("OSSL_VisNIR_Cubist", model_dir = d)
#'
#' # One made-up reflectance spectrum, 400-2500 nm every 2 nm, for illustration;
#' # real input has one row per sample and one column per wavelength (nm)
#' wl   <- seq(400, 2500, by = 2)
#' refl <- 0.10 + 0.30 * (wl - 400) / 2100 - 0.05 * exp(-((wl - 1900) / 40)^2)
#' spectra <- data.frame(Soil_ID = "S1", t(refl), check.names = FALSE)
#' names(spectra)[-1] <- wl
#'
#' predict_soil(spectra, "OSSL_VisNIR_Cubist", properties = c("oc", "clay.tot"),
#'              model_dir = d, with_pi = TRUE)
#' }
#' @export
predict_soil <- function(df, family_id,
                         properties = NULL,
                         model_dir  = .default_model_dir(),
                         disable_pp = FALSE,
                         with_pi    = FALSE,
                         confidence = 0.68) {

  fam   <- get_family(family_id, model_dir)
  algo  <- fam$algorithm %||% "vae"
  props <- if (is.null(properties)) fam$properties else properties

  # Extract and resample spectra
  wl_info <- get_wavelengths(df, id_col = "Soil_ID")
  if (length(wl_info$wl) < 20)
    stop("No spectral columns detected (need at least 20 numeric columns).")

  X_src <- as.matrix(df[, wl_info$cols, drop = FALSE])
  X_res <- resample_to_grid(X_src, src_wl = wl_info$wl,
                            target_wl = fam$wavegrid)
  rownames(X_res) <- df[["Soil_ID"]]

  # Same preprocessing call as training (.family_training_inputs): uncovered
  # bands stay NA through every step and are zero-filled only at the end.
  mask   <- mask_from_coverage(X_res)
  X_proc <- if (disable_pp) { X_res[!is.finite(X_res)] <- 0; X_res }
            else prepare_model_input(X_res, fam$preprocess, mask = mask)$X

  out <- data.frame(Soil_ID = df[["Soil_ID"]], stringsAsFactors = FALSE)

  for (prop in props) {
    res <- tryCatch({
      if (identical(algo, "cubist_pca")) {
        .predict_one_cubist(family_id, prop, X_proc, model_dir,
                            with_pi = with_pi, confidence = confidence)
      } else if (identical(algo, "pca_vae")) {
        .predict_one_pca_vae(family_id, prop, X_proc, model_dir,
                             with_pi = with_pi, confidence = confidence)
      } else if (identical(algo, "vae_masked")) {
        .predict_one_vae(family_id, prop, X_proc, model_dir, mask = mask)
      } else {
        .predict_one_vae(family_id, prop, X_proc, model_dir, mask = NULL)
      }
    }, error = function(e) {
      warning(sprintf("Prediction failed for %s/%s: %s", family_id, prop,
                      conditionMessage(e)), call. = FALSE)
      list(y = rep(NA_real_, nrow(df)))
    })

    out[[prop]] <- res$y
    if (with_pi && !is.null(res$pi_lo)) {
      out[[paste0(prop, "_lo")]] <- res$pi_lo
      out[[paste0(prop, "_hi")]] <- res$pi_hi
    }
  }

  # Back-transform to original units, bounded by the range each model was
  # calibrated on. An unbounded expm1() turns a log-scale overshoot on an
  # unfamiliar spectrum into an absurd concentration; see R/target_transform.R.
  for (prop in props) {
    bounds <- .load_target_bounds(family_id, prop, model_dir)
    out[[prop]] <- invert_target_transform(out[[prop]], prop, bounds = bounds)
    if (with_pi && !is.null(out[[paste0(prop, "_lo")]])) {
      out[[paste0(prop, "_lo")]] <-
        invert_target_transform(out[[paste0(prop, "_lo")]], prop, bounds = bounds)
      out[[paste0(prop, "_hi")]] <-
        invert_target_transform(out[[paste0(prop, "_hi")]], prop, bounds = bounds)
    }
  }
  out
}

#' Read a model's calibration range, if it was recorded at training time
#'
#' Models trained before the bounded back-transform have no stored range; they
#' return NULL and fall back to the old unbounded behaviour rather than failing.
#'
#' @return A list with numeric elements \code{lo} and \code{hi} (the calibration range of the target), or \code{NULL} when the model has no stored range.
#' @keywords internal
.load_target_bounds <- function(family_id, prop, model_dir) {
  fp <- file.path(model_dir, family_id, "models", paste0(prop, "_scaler.rds"))
  if (!file.exists(fp)) return(NULL)
  sc <- tryCatch(readRDS(fp), error = function(e) NULL)
  if (is.null(sc) || is.null(sc$bound_lo) || is.null(sc$bound_hi)) return(NULL)
  list(lo = as.numeric(sc$bound_lo), hi = as.numeric(sc$bound_hi))
}

# ---- Per-property dispatchers --------------------------------------------

.predict_one_vae <- function(family_id, prop, X_proc, model_dir, mask = NULL) {
  if (!requireNamespace("keras3", quietly = TRUE))
    stop("Package 'keras3' is required.")

  base <- file.path(model_dir, family_id, "models", prop)
  has_keras <- file.exists(paste0(base, ".keras"))
  has_h5    <- file.exists(paste0(base, ".h5"))
  if (!has_keras && !has_h5)
    return(list(y = rep(NA_real_, nrow(X_proc))))

  mdl_info <- get_cached_model(family_id, prop, model_dir)
  mdl      <- mdl_info$model
  sc       <- mdl_info$scaler

  if (!is.null(mask)) {
    X_in <- .pack_masked_input(X_proc, mask)
  } else {
    X_in <- X_proc
  }

  expected <- tryCatch(as.integer(mdl$inputs[[1]]$shape[[2]]),
                       error = function(e) NA_integer_)
  if (!is.na(expected) && expected != ncol(X_in))
    stop("Input size mismatch for [", prop, "]: model expects ",
         expected, " columns, got ", ncol(X_in), ".")

  yhat_z <- .extract_prediction(mdl, X_in)
  mu  <- if (is.null(sc$mean)) 0 else sc$mean
  sg  <- if (is.null(sc$sd) || sc$sd == 0) 1 else sc$sd
  list(y = yhat_z * sg + mu)
}

.predict_one_cubist <- function(family_id, prop, X_proc, model_dir,
                                with_pi = FALSE, confidence = 0.68) {
  if (!requireNamespace("Cubist", quietly = TRUE))
    stop("Package 'Cubist' is required.")

  bundle_path <- file.path(model_dir, family_id, "models",
                           paste0(prop, "_cubist.rds"))
  if (!file.exists(bundle_path))
    return(list(y = rep(NA_real_, nrow(X_proc))))
  bundle <- readRDS(bundle_path)

  T_new  <- .project_pca(bundle$pca, X_proc)
  yhat   <- .cubist_predict(bundle$model, T_new)

  res <- list(y = yhat)

  if (with_pi) {
    metrics_path <- file.path(model_dir, family_id, "models",
                              paste0(prop, "_metrics.json"))
    if (file.exists(metrics_path)) {
      info <- jsonlite::read_json(metrics_path)
      conf <- info$latent$conformal
      if (!is.null(conf) && !is.null(conf$alpha_q)) {
        alpha_q <- .conformal_alpha(conf, confidence)
        # Reload error model from disk if present
        err_path <- file.path(model_dir, family_id, "models",
                              paste0(prop, "_cubist_error.rds"))
        err_mdl <- if (file.exists(err_path)) readRDS(err_path)
                   else conf$error_model
        if (!is.null(err_mdl)) {
          delta_hat <- .cubist_predict(err_mdl, T_new)
          delta_hat <- pmax(delta_hat, 0)
          res$pi_lo <- yhat - delta_hat * alpha_q
          res$pi_hi <- yhat + delta_hat * alpha_q
        }
      }
    }
  }
  res
}

# ---- Applicability-domain dispatcher -------------------------------------

#' Compute applicability-domain scores for new spectra
#'
#' Dispatches to the PCA checks (Cubist and PCA-VAE families, which share the
#' PCA input) or Mahalanobis on latent space (masked VAE family).
#'
#' The PCA checks are two. The Q-statistic is the part of the spectrum the
#' principal components cannot reproduce: a spectrum with features the
#' training spectra do not have. Hotelling T2 is the distance along the
#' components: a spectrum made of known features in proportions the training
#' spectra do not have. Both limits are the 99th percentile of the training
#' spectra, so about 1\% of spectra like the training ones are flagged by
#' each. A spectrum is in domain when it passes both.
#'
#' @param df Data frame with \code{Soil_ID} + spectral columns
#' @param family_id Family identifier
#' @param prop Soil property name (latent statistics are per-property for VAE)
#' @param model_dir Root model directory
#' @return Data frame with columns: \code{Soil_ID}, \code{score}, \code{threshold},
#'   \code{in_domain}, plus \code{method} attribute. For the PCA families
#'   \code{score} and \code{threshold} are the Q-statistic and its limit, and
#'   the data frame adds \code{t2} and \code{t2_threshold} (Hotelling T2 and
#'   its limit), \code{in_domain_q} and \code{in_domain_t2} (each check on
#'   its own); \code{in_domain} requires both. \code{in_domain_t2} is
#'   \code{NA} for a model with no recorded T2 limit, and \code{in_domain}
#'   then follows the Q-statistic alone. PCA-VAE families add
#'   \code{ensemble_sd} (spread of the ensemble members, modelling scale),
#'   \code{sd_threshold} (95th percentile of that spread on the calibration
#'   data) and \code{confident} (\code{ensemble_sd <= sd_threshold}). A
#'   prediction with \code{confident = FALSE} comes from members that disagree,
#'   and carries most of the large errors; \code{confident} is \code{NA} for
#'   models trained before the threshold was recorded.
#' @export
predict_applicability <- function(df, family_id, prop,
                                  model_dir = .default_model_dir()) {
  fam  <- get_family(family_id, model_dir)
  algo <- fam$algorithm %||% "vae"

  wl_info <- get_wavelengths(df, id_col = "Soil_ID")
  X_src   <- as.matrix(df[, wl_info$cols, drop = FALSE])
  X_res   <- resample_to_grid(X_src, wl_info$wl, fam$wavegrid)
  mask    <- mask_from_coverage(X_res)
  X_proc  <- prepare_model_input(X_res, fam$preprocess, mask = mask)$X

  if (algo %in% c("cubist_pca", "pca_vae")) {
    bundle_path <- file.path(model_dir, family_id, "models",
                             paste0(prop, if (identical(algo, "pca_vae")) "_pcavae.rds"
                                          else "_cubist.rds"))
    metrics_path <- file.path(model_dir, family_id, "models",
                              paste0(prop, "_metrics.json"))
    if (!file.exists(bundle_path) || !file.exists(metrics_path))
      stop("Missing model bundle or metrics for ", family_id, "/", prop)
    bundle <- readRDS(bundle_path)
    info   <- jsonlite::read_json(metrics_path)
    ucl_q  <- as.numeric(info$latent$ucl_q)
    qd  <- predict_q_statistic(bundle$pca, X_proc, ucl_q)
    td  <- predict_hotelling_t2(bundle$pca, X_proc,
                                .t2_limit(family_id, prop, info))
    in_t2 <- td$in_domain
    in_t2[is.na(in_t2)] <- TRUE          # no T2 limit for this model: Q only
    out <- data.frame(
      Soil_ID      = df[["Soil_ID"]],
      score        = qd$q_stat,
      threshold    = qd$ucl_q,
      t2           = td$t2,
      t2_threshold = td$ucl_t2,
      in_domain_q  = qd$in_domain,
      in_domain_t2 = td$in_domain,
      in_domain    = qd$in_domain & in_t2,
      stringsAsFactors = FALSE
    )
    if (identical(algo, "pca_vae")) {
      E      <- .pca_vae_members(family_id, prop, X_proc, model_dir)$E
      sd_ucl <- as.numeric(info$latent$sd_ucl %||% NA_real_)
      out$ensemble_sd  <- apply(E, 1, stats::sd)
      out$sd_threshold <- sd_ucl
      out$confident    <- if (is.finite(sd_ucl)) out$ensemble_sd <= sd_ucl else NA
    }
    attr(out, "method") <- "q_statistic"
    return(out)
  }

  # VAE family - Mahalanobis on latent space
  if (!requireNamespace("keras3", quietly = TRUE))
    stop("Package 'keras3' is required.")

  metrics_path <- file.path(model_dir, family_id, "models",
                            paste0(prop, "_metrics.json"))
  if (!file.exists(metrics_path))
    stop("Metrics file not found: ", metrics_path)

  info  <- jsonlite::read_json(metrics_path)
  mu_z  <- unlist(info$latent$mu)
  Sig_z <- do.call(rbind, lapply(info$latent$Sigma, unlist))
  thr95 <- info$latent$thr95 %||% mahalanobis_threshold(length(mu_z))

  mdl_info <- get_cached_model(family_id, prop, model_dir)
  mdl      <- mdl_info$model
  encoder  <- keras3::keras_model(inputs  = mdl$input,
                                  outputs = mdl$get_layer("z_mean")$output)

  X_in <- if (identical(algo, "vae_masked")) .pack_masked_input(X_proc, mask)
          else X_proc
  Z    <- predict(encoder, as.matrix(X_in), verbose = 0)
  d2   <- mahalanobis_d2(Z, mu_z, Sig_z)

  out <- data.frame(
    Soil_ID    = df[["Soil_ID"]],
    score      = d2,
    threshold  = thr95,
    in_domain  = d2 <= thr95,
    stringsAsFactors = FALSE
  )
  attr(out, "method") <- "mahalanobis"
  out
}

#' Round predictions and rename columns to display labels
#'
#' @param preds Data frame from \code{predict_soil()}
#' @param digits Number of decimal places (default 2)
#' @return Data frame with rounded values and human-readable column names
#' @examples
#' preds <- data.frame(Soil_ID = c("a", "b"), oc = c(1.234, 2.345))
#' format_predictions(preds)
#' @export
format_predictions <- function(preds, digits = 2) {
  # model_family (predict_soil_agnostic()) is text: keep it as it is.
  keep_cols <- intersect(names(preds), c("Soil_ID", "model_family"))
  num_cols  <- setdiff(names(preds), keep_cols)
  for (cl in num_cols)
    preds[[cl]] <- round(as.numeric(preds[[cl]]), digits)
  nice <- character(length(num_cols))
  for (i in seq_along(num_cols)) {
    nm <- num_cols[i]
    if (grepl("_lo$", nm)) {
      nice[i] <- paste0(property_label(sub("_lo$", "", nm)), " (lo)")
    } else if (grepl("_hi$", nm)) {
      nice[i] <- paste0(property_label(sub("_hi$", "", nm)), " (hi)")
    } else {
      nice[i] <- property_label(nm)
    }
  }
  names(preds)[match(num_cols, names(preds))] <- nice
  if ("model_family" %in% names(preds))
    names(preds)[names(preds) == "model_family"] <- "Model (window)"
  preds
}

# Hotelling T2 limit of a Cubist / PCA-VAE model, recorded in its metrics at
# training (models trained after autoSpectra 0.5.0; tools/t2_limits.R adds it
# to older ones). NA, with a one-time message, when it is missing: the domain
# check then uses the Q-statistic alone.
.t2_limit <- function(family_id, prop, info) {
  v <- suppressWarnings(as.numeric(unlist(info$latent$ucl_t2)))
  if (length(v) == 1L && is.finite(v)) return(v)
  if (!isTRUE(.t2_note$shown)) {
    message("No Hotelling T2 limit recorded for ", family_id, " (models trained ",
            "before it was added): the applicability domain uses the Q-statistic only.")
    .t2_note$shown <- TRUE
  }
  NA_real_
}
.t2_note <- new.env(parent = emptyenv())
