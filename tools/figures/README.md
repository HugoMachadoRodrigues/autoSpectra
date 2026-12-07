# Manuscript figures

Scripts that rebuild the nine figures of the autoSpectra manuscript from the
trained models and the official OSSL files. `make_all.sh` runs them in order;
see its header for the model directories it needs.

| Figure | Script | Inputs (aggregates in `<FIG_DIR>/agg`) |
|---|---|---|
| 1. Pipeline and validation designs | `fig_workflow.py` (needs `rsvg-convert`) | none |
| 2. Spectra and origin of the data | `fig_spectra.R` | `data_spectra.R`, `data_neospectra.R` (counts per dataset), `data_uncertainty.R` (training and test split sizes) |
| 3. Replication of the published Cubist models; the eight benchmark models | `fig_replication.R` | `../s2_comparison.R`, `data_tests.R` |
| 4. PCA-VAE against Cubist (per property, per library); ablation | `fig_vae.R` | `../s2_comparison.R`, `data_tests.R`; `../ablation.R` and `../ablation_table.R`; `../paper_metrics/fold_metrics.csv` (panel d, Eq. 21 from fold-size-weighted MSE) |
| 5. Instrument windows; fold-level R² of two skewed properties | `fig_windows.R` | `../window_cv_table.R`, `data_tests.R`; `../paper_metrics/fold_metrics.csv` |
| 6. Conformal intervals | `fig_intervals.R` | `data_uncertainty.R`, `../coverage_delivered.R` |
| 7. Leave-one-dataset-out R² of every model and property | `fig_lodo_heatmap.R` | `../lodo_table.R` |
| 8. Random CV against leave-one-dataset-out | `fig_transfer.R` | `../s2_comparison.R`, `../lodo_table.R` |
| 9. NeoSpectra handheld | `fig_neospectra.R` | `data_spectra.R`, `data_uncertainty.R`, `data_neospectra.R` (also the domain flags and accuracy on all NeoSpectra scans, panel d) |

`data_tests.R` turns the corrected resampled t-tests and Benjamini-Hochberg
verdicts of `../s2_comparison.R` and `../window_cv_table.R` into the two tables
the figure scripts read (`vae_vs_cubist_cv10_bh.csv`, `window_cv10_bh.csv`).

`theme.R` holds the shared palette (Cubist orange, PCA-VAE blue; VisNIR purple,
MIR teal, NeoSpectra amber) and `save_fig()`.

The `data_*` scripts and the comparison scripts write only aggregates:
per-band quantiles of the spectra, fold-level metrics, coverage per level or
per decile of ensemble spread, counts of spectra per contributing dataset, and
counts per cell of a 2-D histogram. No spectrum, laboratory value, prediction
or sample identifier is written, and the output directory (`paper_figures/` by
default) is ignored by git and by R CMD build. The ablation writes fold metrics
only.

`../fold_metrics.R` gathers the fold-level and pooled metrics of the random 10-fold,
window, leave-one-dataset-out and ablation runs into one CSV (fold sizes and
accuracy only), from which Figs. 3-5, 7 and 8 can be rebuilt without
retraining.

Figures are written as PNG (500 dpi, 190 mm wide) and PDF.
