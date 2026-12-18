# Changelog

## autoSpectra 0.5.2

### Breaking changes (CRAN policy on writing files)

- Functions that write files no longer have a default directory, so
  nothing is written to the user’s file space unless a directory is
  given: `download_ossl_models(model_dir = )`,
  `ossl_download(cache_dir = )`, `ossl_download_file(cache_dir = )`, and
  `out_dir` of
  [`train_cubist_pca()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_cubist_pca.md),
  [`train_pca_vae()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_pca_vae.md),
  [`train_soilVAE()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_soilVAE.md),
  [`train_maskedVAE()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_maskedVAE.md),
  [`train_sensor_model()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_sensor_model.md)
  and
  [`train_ossl_models()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_ossl_models.md).
  Pass
  [`default_model_dir()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/default_model_dir.md)
  or
  [`ossl_cache_dir()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/ossl_cache_dir.md)
  to keep the previous locations, which the reading functions still use
  by default.
- [`ossl_prepare()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/ossl_prepare.md),
  [`neospectra_prepare()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/neospectra_prepare.md),
  [`train_ossl_models()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_ossl_models.md)
  and
  [`train_sensor_model()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_sensor_model.md)
  no longer download missing OSSL files unless
  `download_if_missing = TRUE`.

### Documentation

- Every exported object and function documents its return value,
  including `model_registry`, `ossl_l1_properties`,
  `ossl_l1_log_transform`, `ossl_l1_labels`, `ossl_visnir_instruments`
  and `ossl_mir_instruments`.
- The examples of
  [`download_ossl_models()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/download_ossl_models.md)
  and
  [`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md)
  now run (in `\donttest{}`), downloading the Cubist models into
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html).
- Messages that pointed to `ossl_download('mir')` now give the correct
  call, `ossl_download_file('mir', cache_dir = ossl_cache_dir())`.

### Other changes

- [`cv_train_property()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/cv_train_property.md)
  now records, for every fold, the labelled samples available to the
  regression (`n_train`) next to the spectra the PCA was fitted on
  (`n_pca`), and returns how many folds were analysed and how many were
  skipped for having fewer than 50 training or 5 test samples
  (`n_folds`, `n_folds_analysed`, `n_folds_skipped`). Skipped folds are
  now reported as they happen.

## autoSpectra 0.5.1

### PCA-VAE prediction intervals

- PCA-VAE and sensor models now take their conformal quantiles with the
  same finite-sample correction as Cubist: the ceiling((n + 1) q) / n
  empirical quantile of the calibration scores, which guarantees
  coverage of at least q when q \<= n / (n + 1). Above that the quantile
  is capped at the largest calibration score, and coverage is about n /
  (n + 1). Before, they took the plain empirical quantile, which can
  fall slightly short of q on small calibration sets. Only newly trained
  models change; the published models v0.5.1 keep the intervals they
  were trained with.

### Applicability domain: Hotelling T2

- [`predict_applicability()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_applicability.md)
  now adds Hotelling T2 on the PC scores to the Q-statistic for the
  Cubist and PCA-VAE families. Q catches spectra with features the
  training spectra do not have; T2 catches known features in unusual
  proportions. A spectrum is in domain when it passes both. New columns:
  `t2`, `t2_threshold`, `in_domain_q`, `in_domain_t2`; `score` and
  `threshold` are still the Q-statistic.
- The T2 limit is the 99th percentile of the training spectra, like the
  Q limit. The textbook F-distribution limit would flag 15-18% of the
  OSSL VisNIR library: PC scores of soil spectra have heavy tails.
- New exported functions
  [`hotelling_t2()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/hotelling_t2.md),
  [`hotelling_t2_ucl()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/hotelling_t2_ucl.md)
  and
  [`predict_hotelling_t2()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_hotelling_t2.md).
  The PCA now records the standard deviation of each component (`sdev`,
  one number per component), and training records `ucl_t2` in the
  metrics file.
- Published models v0.5.1 (Zenodo <doi:10.5281/zenodo.24513780>) are the
  v0.5.0 models with the T2 limit added to each metrics file; nothing
  else changed. `tools/t2_limits.R` computed the limits from each
  model’s own training rows (same split, checked against each model’s
  training count). A model without the limit (v0.5.0 or older) falls
  back to the Q-statistic alone, with a one-time message. The package
  itself ships no data.

### Leave-one-dataset-out: the held-out dataset stays out of the PCA

- With `--pca-fit library`, a leave-one-dataset-out fold left out of the
  PCA only the test samples, that is, the held-out dataset’s samples
  measured for the property. Its other spectra still shaped the
  components. Now every spectrum of a held-out dataset is left out
  ([`cv_train_property()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/cv_train_property.md)
  gains `lib_datasets` and `datasets`; the run records
  `pca_fit = "library minus test datasets"`). Random 10-fold CV is
  unchanged.
- Each fold also records `n_pca` (spectra in the fold’s PCA) and
  `n_clipped` (test predictions limited to the training range on the
  modelling scale).

### Documentation

- README: leave-one-dataset-out now covers every family (Cubist, PCA-VAE
  and the four window models) and every property measured in at least
  two OSSL datasets (17 VisNIR, 34 MIR), on the scale of the 10-fold
  table. The PCA-VAE’s advantage under random CV does not carry over to
  unseen datasets. `tools/benchmark_table.R --lodo-dir <dir>` reads the
  per-property runs.
- New `tools/lodo_table.R` prints the full leave-one-dataset-out table
  for every property and family, and `tools/window_cv_table.R` compares
  each window model with the full-range PCA-VAE under 10-fold CV on
  identical folds (see “Corrected test” below). Both read fold metrics
  only, never samples.
- New `tools/figures/`: scripts that rebuild the five manuscript figures
  (`make_all.sh`). Their intermediate files are aggregates only.
- README: the Cubist / PCA-VAE comparison now uses Safanelli’s protocol
  (random 10-fold CV with refitting, identical folds) on all 141 models
  of the paper’s S2 Table: the PCA-VAE is significantly better in 107
  and shows no detectable difference in 34. `tools/s2_comparison.R`
  reports the test.
- Corrected test: fold differences are tested with the corrected
  resampled t-test (Nadeau and Bengio, 2003) and Benjamini-Hochberg
  adjustment (`tools/paired_test.R`), because cross-validation folds
  share training data. It replaces the paired Wilcoxon test of
  `tools/s2_comparison.R` and `tools/window_cv_table.R`.
- New `tools/coverage_delivered.R` (coverage and width of the intervals
  as delivered), `tools/neospectra_diag.R` (bias of the NeoSpectra
  transfer) and `tools/filter_counts.R` (laboratory values dropped).
  Aggregates only.
- README: the window families are scored on the same held-out samples as
  the full-range model (the text said otherwise).
- README: the NeoSpectra transfer test is re-run with the current
  `OSSL_VisNIR_PCAVAE_1350` model. The Q-statistic flags 62-95% of the
  scans, Q and T2 together 85-96%; the scans they accept are still
  predicted badly.

## autoSpectra 0.5.0 (2026-11-23)

### CRAN preparation

- Models are stored by default in
  [`default_model_dir()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/default_model_dir.md),
  a folder in `tools::R_user_dir("autoSpectra", "data")`, instead of
  `models/` in the working directory.
  `options(autoSpectra.model_dir = "models")` restores the old location.
- Examples for the exported functions; unused suggested packages
  removed.

### Faster model download

- [`download_ossl_models()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/download_ossl_models.md)
  now fetches only the requested families: it resolves the latest
  version through the Zenodo record, then downloads each family’s zips
  from the GitHub release of that version and verifies them against the
  release’s `SHA256SUMS`. A single family takes tens of MB instead of
  the 2.6 GB Zenodo archive, which is still used as a fallback when
  GitHub cannot be reached.

### Cubist 1.0 compatibility and redistribution guard

- Cubist 1.0 keeps the whole training matrix (predictors and response)
  in a new `$train` field, instead of the `$data` text blob of earlier
  versions.
  [`.strip_cubist_data()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-strip_cubist_data.md)
  now empties both, keeping `$train`’s column structure so predictions
  are unchanged, and
  [`audit_release_archive()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/audit_release_archive.md)
  flags a non-empty `$train`. Models trained with Cubist 1.0 would
  otherwise have carried the OSSL training data.
- All Cubist fits and predictions go through
  [`.cubist_fit()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-cubist_fit.md)
  /
  [`.cubist_predict()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-cubist_fit.md),
  which name predictor columns and pass a data frame, as Cubist 1.0
  requires. Works with Cubist 0.6 and 1.0.

### Sensor-agnostic prediction by instrument window

- New `predict_soil_agnostic(df, sensor)`: each spectrum is predicted by
  the PCA-VAE model of the widest instrument window it fully covers
  (VisNIR 400-2500, 800-2500, 1000-2500 or 1350-2500 nm; MIR 600-4000 or
  700-3800 cm-1). The result names the model used in a `model_family`
  column.
- New window families `OSSL_VisNIR_PCAVAE_800`, `_1000`, `_1350` and
  `OSSL_MIR_PCAVAE_700_3800`: the OSSL PCA-VAE pipeline trained on one
  window. In a pilot on cut spectra they scored within 0.04 R2 of the
  full-coverage PCA-VAE, where the masked soilVAE lost 0.1-0.4.
- Final models (held-out 20%, mean R2 over all properties): VisNIR 0.735
  full range, 0.736 / 0.725 / 0.713 from 800 / 1000 / 1350 nm; MIR 0.802
  for both windows. Masked soilVAE: 0.578 VisNIR, 0.666 MIR; Cubist:
  0.665, 0.703.
- VisNIR total sulfur seemed to lose accuracy in the narrow windows on
  the held-out split (R2 0.80 full range, 0.60 from 1350 nm). The gap is
  one high-sulfur test sample; a random 10-fold CV of `s.tot` gives R2
  0.680 +- 0.257 full range, 0.703 +- 0.262 / 0.763 +- 0.115 / 0.759 +-
  0.077 from 800 / 1000 / 1350 nm. No model changed; the README reports
  both.
- The window families are published (`.PUBLISHED_FAMILIES`) and the
  masked soilVAE families `OSSL_VisNIR` and `OSSL_MIR` no longer are;
  they stay in the registry so they can still be trained.
  [`download_ossl_models()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/download_ossl_models.md)
  now downloads the full-range PCA-VAE and Cubist families by default.
- The Shiny app offers “VisNIR / MIR - any instrument range”, which runs
  [`predict_soil_agnostic()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil_agnostic.md);
  [`format_predictions()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/format_predictions.md)
  keeps its `model_family` column as text.
- README and vignette describe the window families instead of the masked
  soilVAE; `tools/benchmark_table.R` drops the masked soilVAE and adds a
  window table; the held-out, window and interval tables now come from
  the published models (`--final-dir`).

### Masked soilVAE: optional GPU training

- `options(autoSpectra.vae_device = "gpu")` makes
  [`train_maskedVAE()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_maskedVAE.md)
  fit the network in a separate Python process
  (`inst/python/fit_masked_vae.py`, Keras torch backend), which uses the
  Apple GPU. PyTorch cannot share the R session with data.table (two
  OpenMP runtimes crash it). R writes the training matrices to a private
  temporary folder that is deleted afterwards, then loads the fitted
  weights into
  [`build_maskedVAE()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/build_maskedVAE.md)
  and checks that they reproduce the Python predictions. Evaluation and
  the saved model are unchanged.
- A watchdog kills the process if it stops reporting progress
  (`autoSpectra.vae_stall_sec`, default 180 s;
  `autoSpectra.vae_startup_sec`, default 600 s, before the first
  report). Any failure falls back to the CPU.

### Masked soilVAE: KL annealing fix

- Fix: the KL weight of the masked soilVAE (and
  [`build_soilVAE()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/build_soilVAE.md))
  never followed its annealing schedule. `Sampling` read it as a Python
  float, which is frozen into the compiled training step at its first
  trace, so the weight stayed at 1/20 of its target (2.5e-5 instead of
  5e-4) for the whole training. It is now a backend variable assigned by
  `KLAnnealingCallback`. Masked soilVAE models need retraining. PCA-VAE
  models are not affected (soilVAE uses a fixed KL weight).

### Masked soilVAE on the same split as Cubist and PCA-VAE

- [`train_maskedVAE()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_maskedVAE.md)
  now uses the same 80/20 grouped split (seed 42) as
  [`train_cubist_pca()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_cubist_pca.md)
  and
  [`train_pca_vae()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_pca_vae.md):
  same test rows, and it trains on 80% of the samples instead of 60%.
  The 20% calibration share it had was used only for the residual
  quantiles; those now come from one half of the test rows (seed 44),
  and the other half reports their coverage (`test_coverage_90`,
  `test_coverage_95`), as for the other families.

### Every family can be published

- Four KSSL families, `KSSL_VisNIR_Cubist`, `KSSL_MIR_Cubist`,
  `KSSL_VisNIR_PCAVAE` and `KSSL_MIR_PCAVAE`: the OSSL pipelines trained
  on the KSSL rows only (Safanelli et al. 2025, “kssl” models).
  `Rscript train_ossl.R KSSL_MIR_Cubist` trains one directly.
- [`download_ossl_models()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/download_ossl_models.md)
  knows all twelve published families (`download_ossl_models("all")`);
  the default is unchanged.
- `upload_models.R` packages every family, takes `--model-dir`, and
  splits a family above 90 MB into self-contained parts
  (`<family>_models.part<k>.zip`, files of one property never split),
  since GitHub refuses files over 100 MB. Every part passes the
  allowlist and the release audit; if one fails, the whole family is
  withheld.
  [`download_ossl_models()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/download_ossl_models.md)
  reassembles the parts.

### Closer to the OSSL models (Safanelli 2025)

- `OSSL_VisNIR_Cubist` and `OSSL_VisNIR_PCAVAE` now use reflectance
  400–2500 nm with SNV, as the OSSL model code does, instead of
  absorbance 350–2500 nm. Models trained before this change need
  retraining.
- `train_ossl.R --pca-fit library --pca-scale` fits the PCA, as the OSSL
  code does, on every spectrum of the sensor library except the test
  fold, with standardised bands. CV10 also reports pooled out-of-fold
  metrics (cor², the paper’s metric); predictions are aggregated in
  memory and never saved.
- NeoSpectra soils are joined to the OSSL lab data through the official
  XS/XN scan id, as in the OSSL code (1976 of 2106 soils).
- With both changes the VisNIR Cubist reaches the paper within 0.01 cor²
  on the seven properties tested (clay, sand, oc, pH, CEC, CaCO3, K).
- Fix: the PCA reconstruction (Q-statistic) now undoes band scaling.
- PCA-VAE:
  [`predict_applicability()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_applicability.md)
  adds `ensemble_sd`, `sd_threshold` and `confident`, a low-confidence
  flag where the ensemble members disagree (above the 95th percentile of
  their spread on the calibration half, stored as `sd_ucl` in the
  metrics file). On NeoSpectra ec and extractable Na a few such samples
  dominate the original-scale error (R² −1.2 on the test split; 0.31
  without the flagged 5%). Clamping to the training range does not help:
  the bad predictions are inside it. PCA-VAE models need retraining to
  get the threshold; older ones return `confident = NA`.

### PCA-VAE families: the Cubist pipeline with a soilVAE ensemble

- New families `OSSL_VisNIR_PCAVAE` and `OSSL_MIR_PCAVAE`
  ([`train_pca_vae()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_pca_vae.md),
  [`load_pca_vae()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/load_pca_vae.md)).
  They take exactly the Cubist families’ input (SNV spectra, the same
  120 principal components, the same 80/20 split) and replace only
  Cubist, with the mean of five supervised VAEs from the soilVAE package
  (\>= 0.2.0, in Suggests). On the held-out test set they are more
  accurate than Cubist in 6 of the 8 benchmark cases (R² +0.04 to +0.05
  for pH and clay) and tie on MIR organic carbon and nitrogen (see
  README, Performance).
- They return normalised conformal prediction intervals whose width
  follows the spread of the five members, and use the Q-statistic
  applicability domain of the Cubist family. Random 10-fold CV
  (`train_ossl.R --cv10`) is supported too.
- Why it works where the masked soilVAE did not: the PCA input removes
  most of the noise of 1000+ correlated bands, and averaging five seeds
  removes most of the run-to-run variation of a single network. The
  autoSpectra soilVAE trained on the same PCs scored R² 0.82 on VisNIR
  organic carbon, against 0.95 for the soilVAE package’s model: the
  latter standardises the target inside the model and reads the
  prediction from the latent mean.

### Models for your own instrument

- [`train_sensor_model()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_sensor_model.md)
  builds a family for an instrument from its own labelled spectra, on
  the OSSL grid within the instrument’s range. With `model = "auto"` it
  uses Cubist + PCA below 1000 distinct soils and the PCA-VAE from 1000
  on, following a test on the OSSL NeoSpectra library: the network was
  the more accurate model with 1613 training soils (organic carbon, R²
  0.82 vs 0.78 on held-out US soils) but less accurate with 150 or 400,
  and could fail on African soils. Optional OSSL pretraining with
  fine-tuning (`pretrain = TRUE`) did not improve on either.
- [`get_family()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/get_family.md)
  also finds these families in `model_dir`, so
  [`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md),
  [`predict_applicability()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_applicability.md)
  and the Shiny app use them like the built-in ones.

## autoSpectra 0.4.0 (2026-11-04)

Pre-trained models:
[10.5281/zenodo.23950129](https://doi.org/10.5281/zenodo.23950129),
installed by
[`download_ossl_models()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/download_ossl_models.md).

Redesign around the methodology of Safanelli et al. (2025), a correction
that roughly doubles VisNIR accuracy, and a set of safeguards that stop
OSSL training data from being redistributed inside published model
archives.

### Audit fixes (November 2026)

An independent audit checked the paper comparison, the numerical code
and the reproducibility of the published results. The published
single-split metrics reproduced exactly, but several things users
actually receive were wrong. All models were retrained after these
fixes.

- **One preprocessing path.**
  [`prepare_model_input()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/prepare_model_input.md)
  is the single call used by training and by
  [`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md)/[`predict_applicability()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_applicability.md).
  Uncovered bands stay `NA` through every step and are zero-filled at
  the end.
- **No more absorbance spike.** Zero-filling before `ABSORBANCE` turned
  each missing VisNIR band into −log(1e-6) = 13.8. It touched 63% of
  VisNIR training rows (LUCAS starts at 400 nm) and broke prediction for
  any instrument starting above 350 nm (R² 0.96 → −1.15 on the same
  spectra cropped at 400 nm). Fixing it moved VisNIR `n.tot` under
  leave-one-dataset-out from R² −4.34 to +0.47.
- **Savitzky–Golay now runs.** Its arguments reached `prospectr` in the
  wrong order and the error was swallowed. It is now implemented in the
  package, handles missing bands, and matches `prospectr` to 1e-14.
- **The masked soilVAE trains on what it predicts.**
  [`spectral_dropout()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/spectral_dropout.md)
  zeroed bands of an already-normalised spectrum; each simulated copy
  now goes through
  [`prepare_model_input()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/prepare_model_input.md)
  under its own coverage. Its accuracy now holds across instrument
  ranges (VisNIR `oc`: R² 0.84–0.87 from 350 to 1350 nm, against −0.21
  from 1000 nm before). Metrics files record the score per simulated
  range.
- **soilVAE training.** Early stopping validated on augmented copies of
  fitted samples, and then watched the total loss, whose KL term rises
  by design during warm-up; it now watches the prediction loss on
  separate samples. Inference no longer samples the latent space, so
  predictions are deterministic.
- **Applicability domain.** JSON was written at 4 decimals, storing the
  VisNIR Q limit (~1e-5) as 0 and flagging every spectrum. The
  Jackson–Mudholkar limit also flagged 11–40% of training spectra at a
  nominal 1%; limits are now the empirical training percentiles (99% Q
  for Cubist, 95% latent Mahalanobis for soilVAE). About 1% of held-out
  spectra are flagged.
- **Prediction intervals.** Calibrated on held-out samples predicted by
  the final model; 68% intervals cover 67–69% of held-out samples
  (72–79% before). `predict_soil(confidence =)` now works from 0.50 to
  0.99 (it silently returned 68% intervals).
- **Units.** Exchangeable Ca, K, Mg, Na and Al were labelled mg/kg but
  read from cmolc/kg columns. Every property is now pinned to an exact
  OSSL column.
- **Splits.** LUCAS revisits of the same point (2009/2015) are kept on
  one side of every split and fold. Physically impossible lab values are
  dropped and predictions are clamped to the physical range.
- **Comparison with Safanelli et al. (2025).** The README compared our
  random split with the paper’s Tables 4/5, which are an external
  ring-trial test, and misquoted two nitrogen values. The like-for-like
  reference is the paper’s S2 Table (10-fold CV); under that protocol
  the Cubist family reproduces the paper within 0.01–0.02 R². Some
  earlier statements in this file, such as VisNIR `oc` “above the
  Safanelli baseline of 0.78”, made that wrong comparison.
- **Citations.** The OSSL citation used a DOI that does not exist
  (10.5194/essd-15-3829-2023). It now cites the PLOS ONE 2025 paper and
  the OSSL v1.2 dataset (<doi:10.5281/zenodo.7599269>).
- `prospectr` moved from Imports to Suggests.
- Model metrics files no longer carry per-band training ranges
  (`feat_range`, the minimum and maximum of each band over the training
  spectra). Nothing read them, and each value was one training sample’s
  extreme; published files now hold metrics and aggregate model
  statistics only.
  [`save_metrics_json()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/save_metrics_json.md)
  lost its `feat_range` argument.

### Half the training rows had no spectra (fixed)

The OSSL L0 tables carry one row per soil **layer**, not per scan: a
layer with no scan on a given instrument still gets a row, with every
spectral column empty. That is 52.4% of the VisNIR table and 36.9% of
MIR.

`.prepare_preprocessed_matrix()` replaced non-finite cells with 0
*before* the `is.finite(rowSums(X))` filter meant to drop those rows, so
an all-NA row became an all-zero row, passed the filter, and entered
training as a constant vector (constant −1 after SNV). Every such row is
identical to every other, so identical inputs force identical
predictions and impose a hard, model-independent ceiling on test R².

That ceiling, not the models, was the binding constraint:

| property | ceiling | measured (VAE) | Safanelli |
|----------|---------|----------------|-----------|
| oc       | 0.513   | 0.459          | 0.78      |
| n.tot    | 0.508   | 0.446          | 0.81      |
| ph.h2o   | 0.462   | 0.381          | 0.50      |
| clay.tot | 0.302   | 0.229          | 0.25      |

Safanelli’s oc and n.tot figures sat *above* our ceiling — unreachable
by arithmetic rather than by modelling. The bug also explains two things
that never made sense: why a masked VAE and Cubist+PCA landed within
0.05 of each other on every property (the limit was upstream of both),
and why clay.tot appeared to be “at parity” (its ceiling is 0.302
because 66% of its rows were blank — a coincidence of censoring, not
evidence that VisNIR carries no clay signal).

[`has_spectral_coverage()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/has_spectral_coverage.md)
now runs before the zero-fill. Partial coverage is still kept, since
that is exactly what the masked soilVAE exists to handle; only rows with
no coverage at all are dropped. VisNIR oc went from R² 0.459 to
**0.850** (RMSE 8.478 → 4.824, CCC 0.601 → 0.906).

Any model or Zenodo archive built before this fix is invalid and must be
regenerated.

### Data provenance and redistribution (read this before republishing to Zenodo)

Model archives built by earlier versions of `upload_models.R` embedded
the OSSL training database inside the Cubist bundles, by two independent
routes:

- `pca$scores` — the 120 PCA coordinates of every training sample
  (105,992 x 120 for MIR). Since the same file also carried
  `pca$rotation` and `pca$center`,
  [`.reconstruct_pca()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-reconstruct_pca.md)
  inverted them back to the input spectra at 100% of the retained
  variance.
- `model$data` —
  [`Cubist::cubist()`](http://topepo.github.io/Cubist/reference/cubist.default.md)
  retains a verbatim CSV copy of the entire training matrix, predictors
  *and* response, in this slot. For `OSSL_MIR_Cubist/oc` that was
  307,275,015 bytes: one line per OSSL sample, carrying both the PC
  scores and the laboratory value in plain text.

OSSL v1.2 is CC-BY 4.0, so redistribution with attribution is permitted
and no licence was breached. The problem is that a file published as a
*model* silently contained a copy of the source database, and nothing in
the pipeline objected. Across 16 bundles this was 1,005.9 MB of payload
where 12.7 MB was intended.

Neither slot is read at prediction time, so removing them changes
nothing:
[`.project_pca()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-project_pca.md)
uses only `rotation`/`center`/`scale`, and Cubist predictions are
bit-identical without `$data` (verified on all 8 bundles).

Three layers now prevent this:

- **Write side** —
  [`.strip_pca_scores()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-strip_pca_scores.md)
  and
  [`.strip_cubist_data()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-strip_cubist_data.md)
  are applied to the response model and the conformal error model before
  [`saveRDS()`](https://rdrr.io/r/base/readRDS.html). `pca$n_train` is
  kept as a provenance count.
- **Publish side** — `upload_models.R` now ships by allowlist
  (`.PUBLISHABLE_PATTERNS`) instead of by denylist, and *refuses* to
  build an archive containing an unrecognised file. The previous
  denylist excluded only `*.log` and `*.tmp`, matched nothing in the
  repository, and would have shipped the leak without complaint.
- **Verify side** —
  [`audit_release_archive()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/audit_release_archive.md)
  opens a built zip and inspects every artefact, failing on any file
  outside the allowlist, any array with a per-sample axis, or any
  character blob containing delimited numeric records. `upload_models.R`
  runs it automatically and deletes any archive that fails.

[`ossl_download_file()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/ossl_download_file.md)
remains the only way OSSL data enters the package: it is fetched at run
time from the official bucket documented at
<https://docs.soilspectroscopy.org/db-access.html> into a user-local
cache, and is never bundled or re-hosted.

### New: four model families

Two algorithms across two spectral domains, all sharing the same
preprocessing, target transforms, validation strategy and
applicability-domain machinery:

- `OSSL_VisNIR`, `OSSL_MIR` — masked soilVAE. A two-channel
  `[SNV spectrum | coverage mask]` input with a masked-MSE
  reconstruction loss, trained with
  [`spectral_dropout()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/spectral_dropout.md)
  augmentation that simulates partial-coverage instruments, so
  prediction does not depend on a specific band range.
- `OSSL_VisNIR_Cubist`, `OSSL_MIR_Cubist` — a faithful replication of
  the Safanelli et al. (2025) reference pipeline: SNV, PCA(120), Cubist
  with committee tuning by inner 5-fold CV, Q-statistic applicability
  domain (Jackson–Mudholkar, 99%), and normalised conformal prediction
  at 68%.

### Improvements

- Metrics are reported in the original units. Properties trained under
  `log1p` are back-transformed with
  [`expm1()`](https://rdrr.io/r/base/Log.html) before scoring, so RMSE,
  R², RPIQ and CCC are directly comparable with Safanelli’s Tables 4 and
  5.
- [`.fit_pca()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-fit_pca.md)
  uses
  [`irlba::prcomp_irlba()`](https://rdrr.io/pkg/irlba/man/prcomp_irlba.html)
  for large matrices — a randomised truncated SVD that is far cheaper in
  memory and time than a full
  [`prcomp()`](https://rdrr.io/r/stats/prcomp.html) at rank 120 on a
  130k x 1076 matrix.
- Training is resumable. A property counts as finished only when both
  its model and its `_metrics.json` exist, so an interrupted run
  continues from the next unfinished property; `--force` retrains
  regardless.
- [`keras3::clear_session()`](https://keras3.posit.co/reference/clear_session.html)
  and [`gc()`](https://rdrr.io/r/base/gc.html) run between properties.
  Without them, accumulated backend state aborted the process while
  building the second model of a run (`condition_variable wait failed`
  on macOS).
- Spectral ranges follow Safanelli: VisNIR 350–2500 nm (1,076 bands),
  MIR 600–4000 cm⁻¹ (1,701 bands).

### Bug fixes

- [`keras3::save_model()`](https://keras3.posit.co/reference/save_model.html)
  is called with `overwrite = TRUE`. Without it a re-run trained each
  property for its full epoch budget and then discarded the result with
  “File already exists” — a failure that only surfaced after the
  expensive part.
- An interrupted OSSL download no longer masquerades as a valid cache.
  Downloads land on a `.part` path and are renamed only after the HTTP
  status and the gzip stream both verify. Note that R’s
  [`gzfile()`](https://rdrr.io/r/base/connections.html) cannot detect
  this: it reads a truncated member up to the cut and reports a clean
  EOF, so the CRC32/ISIZE trailer is checked with `gzip -t`.
- [`split_idx()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/split_idx.md)
  used sampled values as negative indices instead of positions, which
  overlapped the train and test sets.
- `upload_models.R` evaluated `normalizePath(MODEL_DIR)` after
  `setwd(MODEL_DIR)`, resolving a nonexistent `models/models`; the
  archive path prefix was stripped correctly only by accident.
- Migrated to `keras3` and the `.keras` model format.

### Testing

129 tests. New coverage for the redistribution guards, the release
auditor (including planted-leak red-team cases and the false-positive
cases that a size-based check got wrong), OSSL cache integrity, the
save/overwrite/load round-trip for models carrying custom `Sampling` and
`masked_mse` objects, and the PCA and conformal paths.

## autoSpectra 0.3.0

- OSSL-only sensor-agnostic redesign, CI/CD, full documentation, Zenodo
  deposit (DOI
  [10.5281/zenodo.19004686](https://doi.org/10.5281/zenodo.19004686)).

## autoSpectra 0.2.0

- R package structure with OSSL v1.2 integration.
