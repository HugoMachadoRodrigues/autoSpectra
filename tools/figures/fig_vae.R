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
v <- fread(file.path(AGG, "cv10_cubist_pcavae.csv"))
v <- v[, .(lib = LIB_OF[type], prop = property, d = pcavae_R2 - cubist_R2,
           cls = fifelse(verdict %in% c("better", "worse"), verdict, "tie"))]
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
  ggrepel::geom_text_repel(data = top, aes(y = yj, label = prop), size = 2.1, colour = QUIET, nudge_y = 0.36, direction = "x",
                           segment.colour = GREY, segment.size = 0.2, min.segment.length = 0, seed = 3) +
  scale_colour_manual(values = c(BLUE, "#b9b7ae", RED), name = NULL, drop = TRUE) +
  scale_x_continuous(limits = c(-0.1, 0.23), breaks = seq(-0.05, 0.2, 0.05), labels = function(x) sprintf("%+.2f", x)) +
  scale_y_continuous(breaks = seq_along(levels(v$lib)), labels = cnt[order(yi), paste0(lib, "\n", txt)], expand = expansion(add = 0.5)) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2, alpha = 1))) +
  labs(x = expression(R^2~"(PCA-VAE)" - R^2~"(Cubist)"), y = NULL, tag = "a",
       title = "The PCA-VAE matches or beats Cubist in every library",
       subtitle = "Each dot is one property; vertical bar = median gain. Paired test across the 10 folds, Benjamini–Hochberg.\nCubist was never significantly better.") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7.5, lineheight = 1),
                     legend.position = "bottom", legend.justification = "left")

# ---- b ----
ab <- fread(file.path(AB_DIR, "ablation_summary.csv"))
cv <- fread(file.path(AGG, "cv10_cubist_pcavae.csv"))[type %in% c("visnir_ossl", "mir_ossl")]
cv[, sensor := sub("_ossl", "", type)]
ab <- merge(ab, cv[, .(sensor, prop = property, Cubist = cubist_R2)], by = c("sensor", "prop"))
STEP <- c(Cubist = "Cubist", VAE1 = "1 PCA-VAE", VAE5 = "5 PCA-VAE\n(released)", MLP1 = "1 plain\nnetwork", MLP5 = "5 plain\nnetworks")
l <- melt(ab[, c("sensor", "prop", names(STEP)), with = FALSE], id.vars = c("sensor", "prop"), variable.name = "step", value.name = "R2")
l <- merge(l, ab[, .(sensor, prop, Rc = Cubist)], by = c("sensor", "prop"))
l[, red := 100 * (1 - (1 - R2) / (1 - Rc))]
l[, step := factor(STEP[as.character(step)], levels = STEP)]
l[, sensor := factor(toupper(sub("visnir", "VisNIR", sensor)), levels = c("VISNIR", "MIR"), labels = c("VisNIR", "MIR"))]
l[, plab := PROP_LAB[prop]]
endl <- l[step == STEP[["MLP5"]]]
n_win <- ab[, sum(MLP1 >= VAE1) + sum(MLP5 >= VAE5)]
pb <- ggplot(l, aes(step, red, group = prop, colour = plab)) +
  annotate("rect", xmin = 1.6, xmax = 3.4, ymin = -Inf, ymax = Inf, fill = "#eef3fb") +
  annotate("rect", xmin = 3.6, xmax = 5.4, ymin = -Inf, ymax = Inf, fill = "#eef5f0") +
  annotate("text", x = 2.5, y = Inf, label = "with VAE", vjust = 1.5, size = 2.3, colour = BLUE, fontface = "bold") +
  annotate("text", x = 4.5, y = Inf, label = "plain network,\nno VAE", vjust = 1.2, size = 2.3, colour = GREEN, fontface = "bold", lineheight = 0.9) +
  geom_hline(yintercept = 0, colour = GREY, linewidth = 0.35) +
  geom_line(linewidth = 0.55) + geom_point(size = 1.4) +
  ggrepel::geom_text_repel(data = endl, aes(label = plab), nudge_x = 0.35, hjust = 0, direction = "y", size = 2.2,
                           segment.colour = NA, min.segment.length = Inf, seed = 1) +
  facet_wrap(~sensor) +
  scale_colour_manual(values = c("#3b3b3b", "#8a6d3b", "#b5523b", "#5b7fa6"), guide = "none") +
  scale_x_discrete(expand = expansion(add = c(0.4, 1.3))) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), limits = c(-10, 60), breaks = seq(-10, 50, 10)) +
  labs(x = NULL, y = "Lower mean squared error\nthan Cubist", tag = "b",
       title = "The gain comes from neural networks and ensembling, not from the VAE",
       subtitle = sprintf("Ablation on four properties per sensor, same 10 folds for every step. A plain network without the VAE\nmatches or beats the PCA-VAE of the same ensemble size in %d of %d comparisons.", n_win, 2L * nrow(ab))) +
  theme_ms() + theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = 6.5, lineheight = 0.9),
                     panel.spacing = unit(5, "mm"))

p <- pa / pb + plot_layout(heights = c(1, 1.05))
save_fig(p, "Fig_vae", 190, 175)
