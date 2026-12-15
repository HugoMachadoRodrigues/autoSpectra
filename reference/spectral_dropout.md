# Random spectral-dropout augmentation for masked-VAE training

For every input row, generates copies that simulate partial-coverage
instruments by restricting the coverage mask to a randomly chosen
instrument range (VisNIR: from 350, 400, 800, 1000 or 1350 nm; MIR: 600,
650, 700 cm-1 or up to 3800 cm-1).

## Usage

``` r
spectral_dropout(
  X,
  wavegrid,
  sensor_type = c("visnir", "mir"),
  n_copies = 2L,
  seed = NULL,
  mask = NULL,
  steps = "SNV_MASKED"
)
```

## Arguments

- X:

  Numeric matrix of resampled, NOT yet preprocessed spectra (rows =
  samples, cols = bands); uncovered bands `NA`

- wavegrid:

  Numeric vector of wavelength/wavenumber positions (length == ncol(X))

- sensor_type:

  "visnir" or "mir" (controls the instrument ranges)

- n_copies:

  How many augmented copies to generate per input row, in addition to
  the copy with the row's own coverage. Default 2.

- seed:

  Optional RNG seed for reproducibility

- mask:

  Optional true coverage mask of `X`; derived from its `NA` pattern if
  omitted. Augmented masks never exceed it.

- steps:

  Preprocessing pipeline (a family's `preprocess` field); default
  per-mask SNV only

## Value

List with `X` (model-ready copies, uncovered bands 0) and `mask` (same
shape, 0/1)

## Details

Each copy has its uncovered bands removed and then goes through the full
preprocessing pipeline via
[`prepare_model_input()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/prepare_model_input.md),
the same call
[`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md)
makes on a real spectrum. A simulated copy is therefore exactly what the
model would receive from an instrument with that range. (Zeroing bands
of an already-normalised spectrum, as earlier versions did, gave inputs
on a different scale from anything seen at prediction.)
