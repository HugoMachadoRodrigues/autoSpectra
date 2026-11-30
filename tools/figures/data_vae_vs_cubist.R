# Per-model PCA-VAE minus Cubist difference in 10-fold R2 and its verdict
# (Figure 3a), taken from the table written by tools/s2_comparison.R --csv;
# one row per library and property, no sample-level values.
AGG <- file.path(Sys.getenv("FIG_DIR", "paper_figures"), "agg")
s2 <- read.csv(file.path(AGG, "cv10_cubist_pcavae.csv"))
libs <- c(visnir_ossl = "VisNIR, OSSL", mir_ossl = "MIR, OSSL", nir.neospectra_ossl = "NeoSpectra, OSSL",
          visnir_kssl = "VisNIR, KSSL", mir_kssl = "MIR, KSSL")
out <- data.frame(lib = unname(libs[s2$type]), prop = s2$property, d = s2$pcavae_R2 - s2$cubist_R2,
                  p = s2$p_bh, cls = s2$verdict)
write.csv(out, file.path(AGG, "vae_vs_cubist_cv10.csv"), row.names = FALSE)
print(table(out$lib, out$cls)); print(table(out$cls))
