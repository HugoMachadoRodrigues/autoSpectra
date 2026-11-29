#!/usr/bin/env bash
# Rebuild every manuscript figure from the trained models and the official
# OSSL files. Run from the package root. Every intermediate file is an
# aggregate (per-band quantiles, fold metrics, counts per bin): no spectrum,
# laboratory value or sample identifier is written.
#
#   MODELS_CV10       10-fold CV runs of Cubist and PCA-VAE (whole OSSL)
#   MODELS_KSSL_CV10  the same for the KSSL subset
#   MODELS_PAPER      LODO runs and window 10-fold runs (train_ossl.R --cv10 [--lodo])
#   MODELS_FINAL      final models (single 80/20 split), for intervals and domain
#   FIG_DIR           output directory (default paper_figures)
set -euo pipefail
: "${MODELS_CV10:?}" "${MODELS_KSSL_CV10:?}" "${MODELS_PAPER:?}" "${MODELS_FINAL:?}"
export FIG_DIR="${FIG_DIR:-paper_figures}"; AGG="$FIG_DIR/agg"; mkdir -p "$AGG"

python3 tools/figures/fig1_workflow.py

Rscript tools/figures/data_spectra.R
Rscript tools/figures/fig_spectra.R

Rscript tools/s2_comparison.R --ossl-dir "$MODELS_CV10" --kssl-dir "$MODELS_KSSL_CV10" --csv "$AGG/cv10_cubist_pcavae.csv" > /dev/null
Rscript tools/figures/data_vae_vs_cubist.R
Rscript tools/window_cv_table.R --dir "$MODELS_PAPER" --full-dir "$MODELS_CV10" --csv "$AGG/window_cv10.csv" > /dev/null
Rscript tools/figures/fig_map.R

Rscript tools/figures/data_uncertainty.R
Rscript tools/figures/fig_uncertainty.R

Rscript tools/lodo_table.R --dir "$MODELS_PAPER" --csv "$AGG/lodo_metrics.csv" > /dev/null
Rscript tools/figures/fig_transfer.R
echo "Figures in $FIG_DIR"
