# PCA-VAE against Cubist, random 10-fold CV.
# (a) R2 gain of the PCA-VAE ensemble over Cubist for every published model,
#     coloured by the verdict of tools/s2_comparison.R (corrected resampled
#     t-test, Benjamini-Hochberg).
# (b) Paired-test verdict per library, stacked, and (c) mean R2 per library
#     (formerly Table 3).
# (d) Ablation on four properties (tools/ablation.R, tools/ablation_table.R):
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
  scale_y_continuous(breaks = seq_along(levels(v$lib)), labels = cnt[order(yi), as.character(lib)], limits = c(0.5, length(levels(v$lib)) + 0.5), expand = c(0, 0)) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2, alpha = 1))) +
  labs(x = expression(R^2~"(PCA-VAE)" - R^2~"(Cubist)"), y = NULL, tag = "a") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7.5, lineheight = 1),
                     legend.position = "bottom", legend.justification = "left")

hdr <- ggplot() + theme_void() + theme_ms() + theme(panel.grid = element_blank()) +
  labs(title = sprintf("Under random CV the PCA-VAE beats Cubist in %d of %d models and loses in none", v[cls == levels(cls)[1], .N], nrow(v)),
       subtitle = paste0("Same folds, spectra and principal components; only the regression differs. (a) Each dot is one property; vertical bar = median;\n",
                         "colour: paired test across the 10 folds (corrected resampled t-test, Benjamini–Hochberg, 5%). (b) Properties per verdict;\n",
                         "no property favoured Cubist. (c) Mean R² per library: published models (pooled r², hollow), Cubist and PCA-VAE; number: PCA-VAE."))
# ---- b, c (formerly Table 3) ----
# (b) verdict of the paired test per library, stacked; (c) mean R2 per library
# of the published models (pooled r2), Cubist and the PCA-VAE (1 - SSE/SST).
vb <- v[, .N, by = .(lib, yi, cls)]
vb[, cls := factor(cls, levels = rev(levels(v$cls)))]
setorder(vb, yi, cls); vb[, x1 := cumsum(N), by = yi][, x0 := x1 - N]
pb_cnt <- ggplot(vb) +
  geom_rect(aes(xmin = x0, xmax = x1, ymin = yi - 0.32, ymax = yi + 0.32, fill = cls), colour = "white", linewidth = 0.3) +
  geom_text(data = vb[N >= 3], aes(x = (x0 + x1) / 2, y = yi, label = N, colour = cls), size = 2.3, show.legend = FALSE) +
  scale_fill_manual(values = setNames(c(BLUE, "#b9b7ae", RED), levels(v$cls)), guide = "none") +
  scale_colour_manual(values = setNames(c("white", INK, "white"), levels(v$cls)), guide = "none") +
  scale_x_continuous(breaks = seq(0, 40, 10), expand = expansion(add = c(0, 1))) +
  scale_y_continuous(breaks = seq_along(levels(v$lib)), labels = NULL, limits = c(0.5, length(levels(v$lib)) + 0.5), expand = c(0, 0)) +
  labs(x = "Properties", y = NULL, tag = "b") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
mr <- fread(file.path(AGG, "cv10_cubist_pcavae.csv"))
mr[, lib := factor(LIB_OF[type], levels = levels(v$lib))]
mr <- melt(mr[, .(Safanelli = mean(paper_R2), Cubist = mean(cubist_R2), `PCA-VAE` = mean(pcavae_R2)), by = lib],
           id.vars = "lib", variable.name = "model", value.name = "R2")
mr[, yi := as.integer(lib)]
MR_COL <- c(Safanelli = INK, Cubist = ORANGE, `PCA-VAE` = BLUE)
mrr <- mr[, .(lo = min(R2), hi = max(R2), vae = R2[model == "PCA-VAE"]), by = yi]
pc_mean <- ggplot(mr, aes(R2, yi)) +
  geom_segment(data = mrr, aes(x = lo, xend = hi, y = yi, yend = yi), colour = LIGHT, linewidth = 2.6, lineend = "round") +
  geom_point(aes(colour = model, shape = model), size = 1.9, stroke = 0.8) +
  geom_text(data = mrr, aes(x = hi + 0.018, y = yi, label = sprintf("%.3f", vae)), hjust = 0, size = 2.1, colour = BLUE) +
  scale_colour_manual(values = MR_COL, labels = c("Safanelli et al.", "Cubist", "PCA-VAE"), name = NULL) +
  scale_shape_manual(values = c(Safanelli = 1, Cubist = 16, `PCA-VAE` = 16), labels = c("Safanelli et al.", "Cubist", "PCA-VAE"), name = NULL) +
  scale_x_continuous(limits = c(0.57, 0.99), breaks = seq(0.6, 0.9, 0.1)) +
  scale_y_continuous(breaks = seq_along(levels(v$lib)), labels = NULL, limits = c(0.5, length(levels(v$lib)) + 0.5), expand = c(0, 0)) +
  guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
  labs(x = "Mean R²", y = NULL, tag = "c") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), legend.position = "bottom", legend.justification = "left",
                     legend.key.height = unit(3, "mm"), legend.text = element_text(size = 6.5))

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
  labs(x = "Reduction in mean squared error relative to Cubist (same folds)", y = NULL, tag = "d",
       title = "The gain comes from neural networks and ensembling, not from the VAE",
       subtitle = sprintf("Ablation on four properties per sensor, same 10 folds for every model. Green (plain network, no decoder) lies right of blue (PCA-VAE)\nfor the same number of networks in %d of %d comparisons; filled points (five networks) lie right of hollow ones (one network).", n_win, 2L * nrow(ab))) +
  theme_ms() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7.5),
                     legend.position = "bottom", legend.justification = "left", panel.spacing = unit(6, "mm"))

row1 <- (pa | pb_cnt | pc_mean) + plot_layout(widths = c(2.4, 0.8, 0.95))
p <- wrap_elements(full = hdr) / row1 / pb + plot_layout(heights = c(0.2, 1.15, 0.75))
save_fig(p, "Fig_vae", 190, 198)
