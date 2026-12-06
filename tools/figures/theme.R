suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(data.table)})
FIG_DIR <- Sys.getenv("FIG_DIR", "paper_figures")
AGG <- file.path(FIG_DIR, "agg")
dir.create(AGG, recursive = TRUE, showWarnings = FALSE)
# One palette for every figure.
#   model:  Cubist orange, PCA-VAE blue, plain network (MLP) grey-green
#   sensor: VisNIR purple, MIR teal; NeoSpectra handheld amber
#   difference scales: red (worse) - neutral - blue (better)
BLUE <- "#2a6fd1"; ORANGE <- "#d9822b"; RED <- "#cf3f39"; GREEN <- "#4f8a6b"
GREY <- "#9e9c94"; LIGHT <- "#e2e0d8"; PAPER <- "#f6f5f1"; INK <- "#1a1a1a"; QUIET <- "#5a5a5a"
MODEL <- c(Cubist = ORANGE, `PCA-VAE` = BLUE, MLP = GREEN)
SENS  <- c(VisNIR = "#7a52c7", MIR = "#2a9d8f", NeoSpectra = "#c8862a")
LIBS  <- c(`VisNIR, OSSL` = "#7a52c7", `VisNIR, KSSL` = "#b9a3e3", `MIR, OSSL` = "#2a9d8f",
           `MIR, KSSL` = "#8fd0c6", `NeoSpectra, OSSL` = "#c8862a")
LIB_OF <- c(visnir_ossl = "VisNIR, OSSL", visnir_kssl = "VisNIR, KSSL", mir_ossl = "MIR, OSSL",
            mir_kssl = "MIR, KSSL", nir.neospectra_ossl = "NeoSpectra, OSSL", neospectra_ossl = "NeoSpectra, OSSL")
PROP_LAB <- c(oc = "Organic carbon", n.tot = "Total nitrogen", ph.h2o = "pH (water)", clay.tot = "Clay")
# Short readable names for every OSSL property code, so figures need no lookup table
PROP_NAME <- c(acidity = "Exch. acidity", aggstb = "Aggregate stability", al.dith = "Al, dithionite", al.ext = "Exch. Al",
  al.ext.m3 = "Al, Mehlich-3", al.ox = "Al, oxalate", awc.33.1500kPa = "Available water", b.ext = "B, extractable",
  bd = "Bulk density", c.tot = "Total carbon", ca.ext = "Exch. Ca", ca.ext.m3 = "Ca, Mehlich-3", caco3 = "Carbonates",
  cec = "CEC", cf = "Coarse fragments", clay.tot = "Clay", cu.ext = "Cu, extractable", ec = "Electrical cond.",
  fe.dith = "Fe, dithionite", fe.ext = "Fe, extractable", fe.ox = "Fe, oxalate", k.ext = "Exch. K", k.ext.m3 = "K, Mehlich-3",
  mg.ext = "Exch. Mg", mg.ext.m3 = "Mg, Mehlich-3", mn.ext = "Mn, extractable", mn.ext.m3 = "Mn, Mehlich-3",
  n.tot = "Total nitrogen", na.ext = "Exch. Na", na.ext.m3 = "Na, Mehlich-3", oc = "Organic carbon", p.ext = "P, extractable",
  p.ext.bray = "P, Bray", p.ext.m3 = "P, Mehlich-3", ph.cacl2 = "pH (CaCl₂)", ph.h2o = "pH (water)", s.tot = "Total sulfur",
  sand.tot = "Sand", silt.tot = "Silt", wr.1500kPa = "Water at 1500 kPa", wr.33kPa = "Water at 33 kPa", zn.ext = "Zn, extractable")
pname <- function(x) { y <- unname(PROP_NAME[x]); ifelse(is.na(y), x, y) }
theme_ms <- function(base = 8) theme_minimal(base_size = base, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ecebe6", linewidth = 0.3),
        axis.text = element_text(colour = QUIET), axis.title = element_text(colour = INK),
        plot.title = element_text(face = "bold", size = base + 1, colour = INK, margin = margin(b = 2)),
        plot.subtitle = element_text(size = base, colour = QUIET, margin = margin(b = 6), lineheight = 1.1),
        plot.title.position = "plot",
        plot.tag = element_text(face = "bold", size = base + 2), legend.position = "top",
        legend.justification = "left", legend.title = element_text(size = base, colour = INK),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -4, 0),
        strip.text = element_text(face = "bold", colour = INK, hjust = 0, size = base))
save_fig <- function(p, name, w_mm = 190, h_mm = 120) {
  ragg::agg_png(file.path(FIG_DIR, paste0(name, ".png")), width = w_mm, height = h_mm, units = "mm", res = 500)
  print(p); invisible(dev.off())
  # Write the PDF outside the synced folder first; a cloud-sync client can leave an empty file otherwise.
  tmp <- tempfile(fileext = ".pdf")
  ggsave(tmp, p, width = w_mm, height = h_mm, units = "mm", device = cairo_pdf)
  stopifnot(file.size(tmp) > 0)
  file.copy(tmp, file.path(FIG_DIR, paste0(name, ".pdf")), overwrite = TRUE)
  invisible(unlink(tmp))
}
