# Per-model PCA-VAE minus Cubist difference in 10-fold R2, with the paired
# exact Wilcoxon test on the ten fold R2 values (Figure 3a). Reads the fold
# metrics of the cv10 runs and the table written by tools/s2_comparison.R
# --csv; writes one row per library and property, no sample-level values.
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
AGG <- file.path(Sys.getenv("FIG_DIR", "paper_figures"), "agg")
s2 <- read.csv(file.path(AGG, "cv10_cubist_pcavae.csv"))   # from tools/s2_comparison.R --csv
libs <- c(visnir_ossl = "VisNIR, OSSL", mir_ossl = "MIR, OSSL", nir.neospectra_ossl = "NeoSpectra, OSSL",
          visnir_kssl = "VisNIR, KSSL", mir_kssl = "MIR, KSSL")
dom <- c(visnir_ossl = "VisNIR", mir_ossl = "MIR", nir.neospectra_ossl = "NeoSpectra", visnir_kssl = "VisNIR", mir_kssl = "MIR")
OD <- Sys.getenv("MODELS_CV10", "models"); KD <- Sys.getenv("MODELS_KSSL_CV10", "models_kssl")
dirs <- c(visnir_ossl = OD, mir_ossl = OD, nir.neospectra_ossl = OD, visnir_kssl = KD, mir_kssl = KD)
fr <- function(dir, fam, p, lg) { fp <- file.path(dir, fam, "cv10", paste0(p, ".json"))
  pf <- if (file.exists(fp)) jsonlite::read_json(fp)$per_fold else jsonlite::read_json(file.path(dir, fam, "cv10_summary.json"))$cv10[[p]]$per_fold
  sapply(pf, function(f) as.numeric((if (lg) f$log_scale else f)$R2)) }
out <- do.call(rbind, lapply(seq_len(nrow(s2)), function(i) { r <- s2[i, ]; lg <- r$scale == "log1p"
  cu <- fr(dirs[[r$type]], paste0("OSSL_", dom[[r$type]], "_Cubist"), r$property, lg)
  pv <- fr(dirs[[r$type]], paste0("OSSL_", dom[[r$type]], "_PCAVAE"), r$property, lg)
  p <- suppressWarnings(wilcox.test(pv, cu, paired = TRUE, exact = TRUE)$p.value)
  d <- r$pcavae_R2 - r$cubist_R2
  data.frame(lib = libs[[r$type]], prop = r$property, d = d, p = p,
             cls = if (p < 0.05) (if (median(pv - cu) > 0) "better" else "worse") else "tie") }))
write.csv(out, file.path(AGG, "vae_vs_cubist_cv10.csv"), row.names = FALSE)
print(table(out$lib, out$cls)); print(table(out$cls))

