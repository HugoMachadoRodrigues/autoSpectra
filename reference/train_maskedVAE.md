# Train a masked soilVAE for one soil property

Augments the training set via
[`spectral_dropout()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/spectral_dropout.md)
so the encoder learns to handle partial-coverage inputs typical of real
instruments (NeoSpectra, Bruker MPA, PerkinElmer Spectrum One, etc.).

## Usage

``` r
train_maskedVAE(
  X,
  y,
  family_id,
  prop,
  wavegrid,
  sensor_type,
  out_dir,
  epochs = 100L,
  batch_size = 64L,
  val_split = 0.15,
  patience_es = 20L,
  patience_rl = 7L,
  latent_dim = 32L,
  kl_beta = 5e-04,
  kl_warmup_epochs = 30L,
  n_aug_copies = 3L,
  min_n = 50L,
  mask = NULL,
  groups = NULL,
  preprocess = NULL
)
```

## Arguments

- X:

  Numeric matrix of resampled spectra (rows = samples, cols = bands),
  not yet preprocessed; uncovered bands `NA`

- y:

  Numeric target vector (modelling scale)

- family_id:

  Family ID (used for output directory)

- prop:

  Soil property name

- wavegrid:

  Numeric vector of wavelength positions (length == ncol(X))

- sensor_type:

  "visnir" or "mir" (controls augmentation ranges)

- out_dir:

  Directory where the trained model files are written. There is no
  default: pass [`tempdir()`](https://rdrr.io/r/base/tempfile.html) for
  a trial run, or
  [`default_model_dir()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/default_model_dir.md)
  to keep the models where
  [`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md)
  looks for them.

- epochs:

  Max epochs

- batch_size:

  Mini-batch size

- val_split:

  Fraction of training samples held out for early stopping. They are
  separate samples, never augmented copies of training samples.

- patience_es:

  Early-stopping patience

- patience_rl:

  LR-reduction patience

- latent_dim:

  Latent dim

- kl_beta:

  Target KL weight

- kl_warmup_epochs:

  Annealing epochs

- n_aug_copies:

  Augmented copies per sample

- min_n:

  Minimum samples (default 50)

- mask:

  Optional coverage mask (same shape as X); derived from the `NA`
  pattern of `X` if omitted

- groups:

  Optional group label per row; rows sharing one stay in the same
  train/calibration/test/validation set

- preprocess:

  Preprocessing steps; default the family's `preprocess` field, or
  per-mask SNV alone for an unknown family

## Value

Invisible TRUE on success, NULL on skip

## Details

`X` holds the resampled spectra BEFORE preprocessing, with uncovered
bands as `NA`. The trainer preprocesses every copy itself with
[`prepare_model_input()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/prepare_model_input.md),
the call
[`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md)
makes, so a simulated partial-coverage copy is exactly what the model
would receive from a real instrument with that range.

Besides the usual test metrics (true coverage), the metrics file records
`metrics_by_coverage`: the same test rows scored as if measured by each
simulated instrument range, so partial-coverage performance is measured
rather than assumed.
