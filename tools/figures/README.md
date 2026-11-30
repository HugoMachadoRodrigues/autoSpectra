# Manuscript figures

Scripts that rebuild the five figures of the autoSpectra manuscript from the
trained models and the official OSSL files. `make_all.sh` runs them in order;
see its header for the four model directories it needs.

| Figure | Script(s) | Inputs |
|---|---|---|
| 1. Pipeline and validation design | `fig1_workflow.py` (needs `rsvg-convert`) | none |
| 2. Spectra of the libraries | `data_spectra.R`, `fig_spectra.R` | OSSL VisNIR, MIR and NeoSpectra files |
| 3. ΔR² map (PCA-VAE − Cubist; window − full range) | `../paired_test.R`, `../s2_comparison.R`, `data_vae_vs_cubist.R`, `../window_cv_table.R`, `fig_map.R` | 10-fold CV runs |
| 4. Intervals and applicability domain | `data_uncertainty.R`, `fig_uncertainty.R` | final models, OSSL files |
| 5. Random CV against leave-one-dataset-out | `../lodo_table.R`, `fig_transfer.R` | 10-fold CV and LODO runs |

The `data_*` scripts write only aggregates to `<FIG_DIR>/agg`: per-band
quantiles of the spectra, fold-level metrics, coverage per level or per decile
of ensemble spread, and counts per cell of a 2-D histogram. No spectrum,
laboratory value or sample identifier is written, and the output directory
(`paper_figures/` by default) is ignored by git and by R CMD build.

Figures are written as PNG (500 dpi, 190 mm wide; Figure 1 at 6 in) and PDF.
