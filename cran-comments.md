## Resubmission

This is a resubmission. Thank you for the review. In this version (0.5.2) I
have:

* Added `\value` to every exported object. `model_registry`,
  `ossl_l1_labels`, `ossl_l1_log_transform`, `ossl_l1_properties`,
  `ossl_mir_instruments` and `ossl_visnir_instruments` are objects (a list and
  character vectors), not functions; their help pages now describe the
  structure and meaning of the object in `\value`. Because they are not
  functions they take no arguments, so `model_registry.Rd` has no
  `\arguments` section. The internal helpers with help pages also document
  their return values.
* Replaced `\dontrun{}` with `\donttest{}` in the examples of the download
  function `download_ossl_models()` and of `predict_soil()`. Both examples
  now run and download the models into `tempdir()`. The example of
  `predict_soil_agnostic()` stays in `\dontrun{}` because its models need
  Python with TensorFlow (through the suggested package 'soilVAE'), which
  cannot be assumed on the check machines.
* Removed every default path from functions that write files: the directory
  arguments of `download_ossl_models()`, `ossl_download()`,
  `ossl_download_file()`, `train_cubist_pca()`, `train_pca_vae()`,
  `train_soilVAE()`, `train_maskedVAE()`, `train_sensor_model()` and
  `train_ossl_models()` must now be given by the user. Functions that only
  read (for example `predict_soil()`) still default to
  `tools::R_user_dir("autoSpectra", "data")`. `ossl_prepare()`,
  `neospectra_prepare()`, `train_ossl_models()` and `train_sensor_model()`
  no longer download missing files unless `download_if_missing = TRUE`.
  Examples, tests and the vignette write only to `tempdir()` (the vignette
  code that downloads is not evaluated).

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission.

Checked locally (macOS, R 4.6.2) with `R CMD check --as-cran --run-donttest`.

## Notes for the reviewer

* The pre-trained models (several hundred MB in total) are not part of the
  package. `download_ossl_models()` fetches the requested families from the
  GitHub release of the latest version of the Zenodo record (doi:10.5281/zenodo.23950129) into the
  directory the user gives.
* The suggested packages 'keras3' and 'soilVAE' need a Python installation
  with TensorFlow; tests that use them are skipped when it is not available.
