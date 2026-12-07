# Paired tests behind Figs. 4a-b, 3d and 5a, in the form the figure scripts read.
# Inputs are the tables written by tools/s2_comparison.R and
# tools/window_cv_table.R, which already hold the corrected resampled t-test
# (Nadeau and Bengio, 2003) on the ten paired fold R2 and its Benjamini-Hochberg
# adjustment within each family of tests (PCA-VAE against Cubist; windows
# against the full range). Writes only R2 differences, p-values and verdicts.
suppressMessages(library(data.table))
AGG <- file.path(Sys.getenv("FIG_DIR", "paper_figures"), "agg")
cls <- function(x) fifelse(x == "no detectable difference", "tie", x)

LIB <- c(visnir_ossl = "VisNIR, OSSL", mir_ossl = "MIR, OSSL", nir.neospectra_ossl = "NeoSpectra, OSSL",
         visnir_kssl = "VisNIR, KSSL", mir_kssl = "MIR, KSSL")
s2 <- fread(file.path(AGG, "cv10_cubist_pcavae.csv"))
v <- s2[, .(lib = LIB[type], prop = property, d = pcavae_R2 - cubist_R2, p = p_bh, cls = cls(verdict))]
setorder(v, lib, prop)
fwrite(v, file.path(AGG, "vae_vs_cubist_cv10_bh.csv"))

WIN <- c(`800–2500 nm` = "OSSL_VisNIR_PCAVAE_800", `1000–2500 nm` = "OSSL_VisNIR_PCAVAE_1000",
         `1350–2500 nm` = "OSSL_VisNIR_PCAVAE_1350", `700–3800 cm⁻¹` = "OSSL_MIR_PCAVAE_700_3800")
w <- fread(file.path(AGG, "window_cv10.csv"))
w <- w[, .(dom = sensor, prop, scale, window = WIN[window], full_R2, win_R2 = window_R2, diff, p = p_bh,
           verdict = cls(verdict))]
# Row order fixes the jitter of Fig. 5a (set.seed in fig_windows.R)
w[, k := sub("OSSL_[A-Za-z]+_PCAVAE_", "", window)]
setorder(w, k, prop, dom)[, k := NULL]
fwrite(w, file.path(AGG, "window_cv10_bh.csv"))
message(sprintf("Wrote %d PCA-VAE/Cubist and %d window tests to %s", nrow(v), nrow(w), AGG))
