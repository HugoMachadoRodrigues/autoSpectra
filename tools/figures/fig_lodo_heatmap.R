# Leave-one-dataset-out R2 of every model for every property measured in at
# least two OSSL contributing datasets (Fig. 7). Fold-size-weighted
# R2; log1p scale except clay, silt, sand and pH. Colour is clipped to [-1, 1];
# the printed value is exact. Best model per property: bold, outlined.
source("tools/figures/theme.R")
lo <- fread(file.path(AGG, "lodo_metrics.csv"))
MOD <- c(OSSL_VisNIR_Cubist = "Cubist", OSSL_VisNIR_PCAVAE = "PCA-VAE", OSSL_VisNIR_PCAVAE_800 = "800–2500\nnm",
         OSSL_VisNIR_PCAVAE_1000 = "1000–2500\nnm", OSSL_VisNIR_PCAVAE_1350 = "1350–2500\nnm",
         OSSL_MIR_Cubist = "Cubist", OSSL_MIR_PCAVAE = "PCA-VAE", OSSL_MIR_PCAVAE_700_3800 = "700–3800\ncm⁻¹")
lo[, model := MOD[family]]
fmt <- function(x) { r <- round(x, 2); s <- ifelse(abs(x) >= 9.995, sprintf("%.1f", x), sprintf("%.2f", r))
  s <- sub("^-0\\.00$", "0.00", s); gsub("-", "−", s) }

panel <- function(sens, tag, title) {
  d <- lo[sensor == sens]
  d[, model := factor(model, levels = unique(MOD[grepl(sens, names(MOD))]))]
  d[, r2 := round(R2, 2)][, best := r2 == max(r2), by = prop]
  ord <- d[, .(m = max(R2), folds = folds[1], share = largest_share[1]), by = prop][order(m)]
  ord[, lab := sprintf("%s  (%d · %d%%)", pname(prop), folds, round(100 * share))]
  d <- merge(d, ord[, .(prop, lab)], by = "prop")
  d[, lab := factor(lab, levels = ord$lab)]
  d[, fillv := pmin(pmax(R2, -1), 1)]
  d[, txtcol := fifelse(abs(fillv) > 0.6, "white", INK)]
  ggplot(d, aes(model, lab)) +
    geom_tile(aes(fill = fillv), colour = "white", linewidth = 0.6) +
    geom_tile(data = d[best == TRUE], fill = NA, colour = INK, linewidth = 0.45, width = 0.94, height = 0.88) +
    geom_text(aes(label = fmt(R2), colour = txtcol, fontface = ifelse(best, "bold", "plain")), size = 2.15) +
    geom_vline(xintercept = 2.5, colour = INK, linewidth = 0.3) +
    scale_colour_identity() +
    scale_fill_gradient2(low = RED, mid = "#f7f6f2", high = BLUE, midpoint = 0, limits = c(-1, 1),
                         breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("≤ −1", "−0.5", "0", "0.5", "1"),
                         name = "R², leave one\ndataset out") +
    scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL, tag = tag, title = title) +
    theme_ms() + theme(panel.grid = element_blank(), axis.text.x.top = element_text(colour = INK, size = 6.5, lineheight = 0.9),
                       axis.text.y = element_text(colour = INK, size = 6.5), legend.key.width = unit(9, "mm"), legend.key.height = unit(2.5, "mm"))
}
pv <- panel("VisNIR", "a", "VisNIR, 17 properties")
pm <- panel("MIR", "b", "MIR, 34 properties")
pv <- pv + theme(legend.position = "bottom", legend.justification = "left", legend.title.position = "top")
pm <- pm + theme(legend.position = "none")
p <- (pv / plot_spacer() + plot_layout(heights = c(17, 11))) | pm
p <- p + plot_layout(widths = c(1.15, 1)) +
  plot_annotation(title = "On a withheld dataset, no model is consistently best, and many properties are not predictable at all",
                  subtitle = paste0("Leave-one-dataset-out R², fold-size-weighted. Left of the black line: the two full-range models; right of it: the PCA-VAE trained on an\n",
                                    "instrument window. Outlined bold: best model for the property (two decimals). Red: worse than the withheld dataset's mean; colour\n",
                                    "is capped at −1, the number is not. In brackets: contributing datasets (folds) · share of all test samples in the largest one."),
                  theme = theme_ms() + theme(plot.title = element_text(face = "bold", size = 9)))
save_fig(p, "Fig_lodo_heatmap", 190, 205)
