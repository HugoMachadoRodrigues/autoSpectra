# PCA-VAE against Cubist, random 10-fold CV.
# (a) R2 gain of the PCA-VAE ensemble over Cubist for every published model,
#     coloured by the verdict of tools/s2_comparison.R (corrected resampled
#     t-test, Benjamini-Hochberg).
# (b) Ablation on four properties (tools/ablation.R, tools/ablation_table.R):
#     where the gain comes from. Steps share the
#     folds; the gain is expressed as the reduction in mean squared error
#     relative to Cubist, 1 - (1 - R2) / (1 - R2_Cubist), so properties with
#     very different R2 sit on one axis.
source("tools/figures/theme.R")
AB_DIR <- Sys.getenv("ABLATION_DIR", file.path(Sys.getenv("MODELS_PAPER", "models_paper"), "ablation"))

# ---- a ----
v <- fread(file.path(AGG, "vae_vs_cubist_cv10_bh.csv"))
v[, lib := factor(lib, levels = rev(names(LIBS)))]
v[, cls := factor(cls, levels = c("better", "tie", "worse"),
                  labels = c("PCA-VAE better (adjusted p < 0.05)", "No significant difference", "Cubist better"))]
cnt <- v[, .(n = .N, b = sum(cls == levels(cls)[1]), med = median(d)), by = lib]
cnt[, txt := sprintf("%d of %d better", b, n)][, yi := as.integer(lib)]
v[, yi := as.integer(lib)]
set.seed(3); v[, yj := yi + runif(.N, -0.2, 0.2)]
top <- v[order(-d), head(.SD, 2), by = lib][d > 0.07]
set.seed(3)
pa <- ggplot(v, aes(d, yi)) +
  geom_vline(xintercept = 0, colour = GREY, linewidth = 0.4) +
  geom_segment(data = cnt, aes(x = med, xend = med, y = yi - 0.32, yend = yi + 0.32),
               colour = INK, linewidth = 0.5) +
  geom_point(aes(y = yj, colour = cls), size = 1.3, alpha = 0.85) +
  ggrepel::geom_text_repel(data = top, aes(y = yj, label = pname(prop)), size = 2.1, colour = QUIET, nudge_y = 0.36, direction = "x",
                           segment.colour = GREY, segment.size = 0.2, min.segment.length = 0, seed = 3) +
  scale_colour_manual(values = c(BLUE, "#b9b7ae", RED), name = NULL, drop = TRUE) +
  scale_x_continuous(limits = c(-0.1, 0.23), breaks = seq(-0.05, 0.2, 0.05), labels = function(x) sprintf("%+.2f", x)) +
  scale_y_continuous(breaks = seq_along(levels(v$lib)), labels = cnt[order(yi), paste0(lib, "\n", txt)], expand = expansion(add = 0.5)) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2, alpha = 1))) +
  labs(x = expression(R^2~"(PCA-VAE)" - R^2~"(Cubist)"), y = NULL, tag = "a",
       title = sprintf("Under random CV the PCA-VAE beats Cubist in %d of %d models and loses in none", v[cls == levels(cls)[1], .N], nrow(v)),
       subtitle = "Same folds, spectra and principal components; only the regression differs. Each dot is one property; vertical bar = median.\nColour: paired test across the 10 folds (corrected resampled t-test, Benjamini–Hochberg, 5%).") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7.5, lineheight = 1),
                     legend.position = "bottom", legend.justification = "left")

# ---- b ----
ab <- fread(file.path(AB_DIR, "ablation_summary.csv"))
cv <- fread(file.path(AGG, "cv10_cubist_pcavae.csv"))[type %in% c("visnir_ossl", "mir_ossl")]
cv[, sensor := sub("_ossl", "", type)]
ab <- merge(ab, cv[, .(sensor, prop = property, Cubist = cubist_R2)], by = c("sensor", "prop"))
STEP <- c(VAE1 = "1 PCA-VAE", VAE5 = "5 PCA-VAEs (released)", MLP1 = "1 plain network", MLP5 = "5 plain networks")
l <- melt(ab[, c("sensor", "prop", "Cubist", names(STEP)), with = FALSE], id.vars = c("sensor", "prop", "Cubist"), variable.name = "step", value.name = "R2")
l[, red := 100 * (1 - (1 - R2) / (1 - Cubist))]
l[, step := factor(STEP[as.character(step)], levels = STEP)]
l[, sensor := factor(fifelse(sensor == "mir", "MIR", "VisNIR"), levels = c("VisNIR", "MIR"))]
l[, plab := factor(PROP_LAB[prop], levels = rev(PROP_LAB))]
rng <- l[, .(lo = min(red), hi = max(red)), by = .(sensor, plab)]
n_win <- ab[, sum(MLP1 >= VAE1) + sum(MLP5 >= VAE5)]
STEP_COL <- setNames(c("#9cbde9", BLUE, "#a9cdb8", GREEN), STEP)
STEP_SHP <- setNames(c(21, 16, 21, 16), STEP)
pb <- ggplot(l, aes(red, as.integer(plab))) +
  geom_vline(xintercept = 0, colour = GREY, linewidth = 0.4) +
  geom_segment(data = rng, aes(x = lo, xend = hi, y = as.integer(plab), yend = as.integer(plab)), colour = LIGHT, linewidth = 4, lineend = "round") +
  geom_point(aes(y = as.integer(plab) + fifelse(grepl("VAE", step), 0.13, -0.13), colour = step, shape = step), size = 2.4, stroke = 0.9, fill = "white") +
  annotate("text", x = 0, y = 4.45, label = "Cubist", size = 2.2, colour = QUIET, hjust = 0.5) +
  facet_wrap(~sensor, nrow = 1) +
  scale_colour_manual(values = STEP_COL, name = NULL) + scale_shape_manual(values = STEP_SHP, name = NULL) +
  scale_x_continuous(labels = function(x) paste0(x, "%"), breaks = seq(-10, 60, 10), expand = expansion(add = c(3, 3))) +
  scale_y_continuous(breaks = 1:4, labels = levels(l$plab), expand = expansion(add = c(0.5, 0.9))) +
  guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) +
  labs(x = "Reduction in mean squared error relative to Cubist (same folds)", y = NULL, tag = "b",
       title = "The gain comes from neural networks and ensembling, not from the VAE",
       subtitle = sprintf("Ablation on four properties per sensor, same 10 folds for every model. Green (plain network, no decoder) lies right of blue (PCA-VAE)\nfor the same number of networks in %d of %d comparisons; filled points (five networks) lie right of hollow ones (one network).", n_win, 2L * nrow(ab))) +
  theme_ms() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7.5),
                     legend.position = "bottom", legend.justification = "left", panel.spacing = unit(6, "mm"))

p <- pa / pb + plot_layout(heights = c(1.25, 0.75))
save_fig(p, "Fig_vae", 190, 175)
