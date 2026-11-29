# Aggregate OSSL spectra into per-band quantiles (no sample-level output).
suppressPackageStartupMessages(library(data.table))
D <- file.path(tools::R_user_dir("autoSpectra", "data"), "ossl_v1.2")
OUT <- file.path(Sys.getenv("FIG_DIR", "paper_figures"), "agg")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
q <- c(0.10, 0.25, 0.50, 0.75, 0.90)
agg <- function(m, wl, tag) {
  qs <- apply(m, 2, quantile, probs = q, na.rm = TRUE)
  data.table(set = tag, wl = wl, q10 = qs[1, ], q25 = qs[2, ], q50 = qs[3, ], q75 = qs[4, ], q90 = qs[5, ],
             n = colSums(!is.na(m)))
}
snv <- function(m) { mu <- rowMeans(m, na.rm = TRUE); s <- apply(m, 1, sd, na.rm = TRUE); (m - mu) / s }
res <- list()
# VisNIR benchtop
f <- file.path(D, "ossl_visnir_L0_v1.2.csv.gz")
hdr <- names(fread(f, nrows = 0)); vc <- grep("^scan_visnir\\.[0-9]+_ref$", hdr, value = TRUE)
v <- as.matrix(fread(f, select = vc)); wl <- as.numeric(sub("scan_visnir\\.([0-9]+)_ref", "\\1", vc))
v <- v[rowSums(!is.na(v)) > 0.9 * ncol(v), ]
if (max(v, na.rm = TRUE) > 5) v <- v / 100
res$visnir <- agg(v, wl, "visnir_ref")
w <- wl >= 1350 & wl <= 2500
vs <- v[, w]; vs <- vs[rowSums(is.na(vs)) == 0, ]
res$visnir_snv <- agg(snv(vs), wl[w], "visnir_snv_1350")
nv <- nrow(v); rm(v, vs); gc()
# NeoSpectra
f <- file.path(D, "neospectra_nir_v1.2.csv.gz")
hdr <- names(fread(f, nrows = 0)); nc <- grep("^scan_nir\\.[0-9]+_ref$", hdr, value = TRUE)
n <- as.matrix(fread(f, select = nc)); nwl <- as.numeric(sub("scan_nir\\.([0-9]+)_ref", "\\1", nc))
if (max(n, na.rm = TRUE) > 5) n <- n / 100
res$neo <- agg(n, nwl, "neospectra_ref")
w <- nwl >= 1350 & nwl <= 2500
ns <- n[, w]; ns <- ns[rowSums(is.na(ns)) == 0, ]
res$neo_snv <- agg(snv(ns), nwl[w], "neospectra_snv_1350")
nn <- nrow(n); rm(n, ns); gc()
# MIR
f <- file.path(D, "ossl_mir_L0_v1.2.csv.gz")
hdr <- names(fread(f, nrows = 0)); mc <- grep("^scan_mir\\.[0-9]+_abs$", hdr, value = TRUE)
m <- as.matrix(fread(f, select = mc, nThread = 2)); mwl <- as.numeric(sub("scan_mir\\.([0-9]+)_abs", "\\1", mc))
m <- m[rowSums(!is.na(m)) > 0.9 * ncol(m), ]
res$mir <- agg(m, mwl, "mir_abs"); nm <- nrow(m); rm(m); gc()
all <- rbindlist(res)
fwrite(all, file.path(OUT, "spectra_quantiles.csv"))
b <- res$visnir_snv[wl %in% res$neo_snv$wl]; nn2 <- res$neo_snv[wl %in% b$wl]
cat("n visnir", nv, "neo", nn, "mir", nm, "\n")
cat("cor median SNV 1350-2500 benchtop vs neospectra:", cor(b$q50, nn2$q50), "\n")
