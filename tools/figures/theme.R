suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(data.table)})
FIG_DIR <- Sys.getenv("FIG_DIR", "paper_figures")
AGG <- file.path(FIG_DIR, "agg")
dir.create(AGG, recursive = TRUE, showWarnings = FALSE)
BLUE <- "#2a6fd1"; ORANGE <- "#d9822b"; RED <- "#cf3f39"; GREY <- "#9e9c94"; LIGHT <- "#e2e0d8"; INK <- "#1a1a1a"; QUIET <- "#5a5a5a"
theme_ms <- function(base = 8) theme_minimal(base_size = base, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ecebe6", linewidth = 0.3),
        axis.text = element_text(colour = QUIET), axis.title = element_text(colour = INK),
        plot.title = element_text(face = "bold", size = base + 1, colour = INK),
        plot.tag = element_text(face = "bold", size = base + 1), legend.position = "top",
        strip.text = element_text(face = "bold", colour = INK, hjust = 0))
save_fig <- function(p, name, w_mm = 190, h_mm = 120) {
  ragg::agg_png(file.path(FIG_DIR, paste0(name, ".png")), width = w_mm, height = h_mm, units = "mm", res = 500)
  print(p); invisible(dev.off())
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), p, width = w_mm, height = h_mm, units = "mm", device = cairo_pdf)
}
