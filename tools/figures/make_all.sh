#!/usr/bin/env bash
# Rebuild every manuscript figure from the trained models and the official
# OSSL files. Run from the package root. Every intermediate file is an
# aggregate (per-band quantiles, fold metrics, counts per bin): no spectrum,
# laboratory value or sample identifier is written.
#
#   MODELS_CV10       10-fold CV runs of Cubist and PCA-VAE (whole OSSL)
#   MODELS_KSSL_CV10  the same for the KSSL subset
#   MODELS_PAPER      window 10-fold runs (train_ossl.R --cv10)
#   MODELS_LODO       leave-one-dataset-out runs (train_ossl.R --lodo; default $MODELS_PAPER)
#   MODELS_FINAL      final models (single 80/20 split), for intervals, domain and NeoSpectra;
#                     they must carry the Hotelling T2 limit (models v0.5.1, or run
#                     Rscript tools/t2_limits.R --model-dir $MODELS_FINAL once)
#   ABLATION_DIR      fold metrics of the ablation (default $MODELS_PAPER/ablation);
#                     run once with OUT=$ABLATION_DIR Rscript tools/ablation.R, which
#                     trains 400 networks, then Rscript tools/ablation_table.R $ABLATION_DIR
#   FIG_DIR           output directory (default paper_figures)
set -euo pipefail
: "${MODELS_CV10:?}" "${MODELS_KSSL_CV10:?}" "${MODELS_PAPER:?}" "${MODELS_FINAL:?}"
export FIG_DIR="${FIG_DIR:-paper_figures}"; AGG="$FIG_DIR/agg"; mkdir -p "$AGG"
export ABLATION_DIR="${ABLATION_DIR:-$MODELS_PAPER/ablation}"
MODELS_LODO="${MODELS_LODO:-$MODELS_PAPER}"
grep -q ucl_t2 "$MODELS_FINAL/OSSL_VisNIR_PCAVAE_1350/models/oc_metrics.json" ||
  { echo "No Hotelling T2 limit in $MODELS_FINAL (see header)"; exit 1; }
test -f "$ABLATION_DIR/ablation_summary.csv" || { echo "Missing $ABLATION_DIR/ablation_summary.csv (see header)"; exit 1; }

# Aggregates
Rscript tools/figures/data_spectra.R
Rscript tools/figures/data_uncertainty.R
Rscript tools/figures/data_neospectra.R
OUT="$AGG" Rscript tools/coverage_delivered.R > /dev/null
Rscript tools/s2_comparison.R --ossl-dir "$MODELS_CV10" --kssl-dir "$MODELS_KSSL_CV10" --csv "$AGG/cv10_cubist_pcavae.csv" > /dev/null
Rscript tools/window_cv_table.R --dir "$MODELS_PAPER" --full-dir "$MODELS_CV10" --csv "$AGG/window_cv10.csv" > /dev/null
Rscript tools/figures/data_tests.R
Rscript tools/lodo_table.R --dir "$MODELS_LODO" --csv "$AGG/lodo_metrics.csv" > /dev/null

# Figures 1-9
python3 tools/figures/fig_workflow.py
for f in fig_spectra fig_replication fig_vae fig_windows fig_intervals fig_lodo_heatmap fig_transfer fig_neospectra; do
  Rscript "tools/figures/$f.R"
done
echo "Figures in $FIG_DIR"
