# Replication of the published OSSL Cubist models (Safanelli et al., 2025, Table S2):
# squared correlation of pooled out-of-fold predictions, published against ours;
# (c, d) the eight benchmark models (formerly Table 2).
source("tools/figures/theme.R")
cv <- fread(file.path(AGG, "cv10_cubist_pcavae.csv"))
cv[, lib := factor(LIB_OF[type], levels = names(LIBS))]
cv[, d := cubist_cor2 - paper_R2]
n_in <- cv[, sum(abs(d) <= 0.02)]; med <- cv[, median(abs(d))]
lab <- cv[abs(d) > 0.05]
lab[, txt := paste0(pname(property), " (", sub(",.*", "", lib), ")")]
lab[, `:=`(nx = ifelse(paper_R2 < 0.5, 0.25, -0.18), ny = ifelse(paper_R2 < 0.5, -0.12 - 0.06 * (rank(paper_R2) - 1), 0.08))]
pa <- ggplot(cv, aes(paper_R2, cubist_cor2)) +
  geom_ribbon(data = data.frame(x = c(0, 1)), aes(x = x, ymin = x - 0.02, ymax = x + 0.02), inherit.aes = FALSE, fill = LIGHT, alpha = 0.9) +
  geom_abline(slope = 1, intercept = 0, colour = GREY, linewidth = 0.4) +
  geom_point(aes(colour = lib), size = 1.5, alpha = 0.9) +
  ggrepel::geom_text_repel(data = lab, aes(label = txt), size = 2.3, colour = QUIET, seed = 2, nudge_x = lab$nx, nudge_y = lab$ny,
                           hjust = 0.5, min.segment.length = 0, segment.colour = GREY, segment.size = 0.25) +
  annotate("text", x = 0.06, y = 0.98, hjust = 0, vjust = 1, size = 2.5, colour = QUIET, lineheight = 1.05,
           label = "Grey band: within ±0.02\nof the published value") +
  scale_colour_manual(values = LIBS, name = NULL) +
  scale_x_continuous(breaks = seq(0, 1, 0.2), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = seq(0, 1, 0.2), expand = c(0.01, 0)) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.2, alpha = 1))) +
  labs(x = "Published (Safanelli et al., 2025)", y = "This study", tag = "a",
       title = "Each of the 141 published models was reproduced",
       subtitle = "Cubist, random 10-fold CV: squared correlation of the\npooled out-of-fold predictions. Colours: library (b)") +
  theme_ms()
cnt <- cv[, .(n = .N, k = sum(abs(d) <= 0.02), med = median(d)), by = lib][, yi := as.integer(factor(lib, levels = rev(names(LIBS))))]
cv[, yi := as.integer(factor(lib, levels = rev(names(LIBS))))]
set.seed(5); cv[, yj := yi + runif(.N, -0.22, 0.22)]
far <- cv[abs(d) > 0.05][order(d)][, txt := pname(property)]
pb <- ggplot(cv, aes(d, yj)) +
  annotate("rect", xmin = -0.02, xmax = 0.02, ymin = -Inf, ymax = Inf, fill = PAPER) +
  geom_vline(xintercept = 0, colour = GREY, linewidth = 0.4) +
  geom_point(aes(colour = lib), size = 1.5, alpha = 0.85) +
  ggrepel::geom_text_repel(data = far, aes(label = txt), size = 2.1, colour = QUIET, nudge_y = c(0.75, 0.45, 0.75)[seq_len(nrow(far))],
                           nudge_x = c(-0.012, 0, 0)[seq_len(nrow(far))], direction = "y", hjust = 0.7,
                           segment.colour = GREY, segment.size = 0.2, min.segment.length = 0, seed = 5) +
  annotate("text", x = 0.019, y = Inf, vjust = 1.4, hjust = 1, size = 2.2, colour = QUIET, label = "±0.02") +
  scale_colour_manual(values = LIBS, guide = "none") +
  scale_y_continuous(breaks = cnt$yi, labels = sprintf("%s\n%d of %d within ±0.02", cnt$lib, cnt$k, cnt$n), expand = expansion(add = c(0.5, 0.8))) +
  scale_x_continuous(breaks = seq(-0.04, 0.08, 0.02), labels = function(x) sprintf("%+.2f", x)) +
  labs(x = "This study minus published", y = NULL, tag = "b",
       title = sprintf("%d of 141 agree within ±0.02", n_in),
       subtitle = sprintf("Median absolute difference %.3f. %d of the %d larger differences\nare in NeoSpectra, the smallest library.", med,
                          cv[abs(d) > 0.02 & grepl("neospectra", type), .N], cv[abs(d) > 0.02, .N])) +
  theme_ms() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7, lineheight = 1))
pa <- pa + theme(legend.position = "none")
# (c, d) The eight benchmark models (formerly Table 2): pooled r2 of the
# published Cubist, our Cubist and the PCA-VAE, with the fold-mean R2 gain and
# its paired test; RMSE of the PCA-VAE relative to our Cubist on the same folds.
BM <- c(oc = "Organic carbon (log1p)", n.tot = "Total nitrogen (log1p)", ph.h2o = "pH (water)", clay.tot = "Clay (%)")
bm <- cv[type %in% c("visnir_ossl", "mir_ossl") & property %in% names(BM)]
bm[, sensor := fifelse(type == "mir_ossl", "MIR", "VisNIR")]
bm[, pl := factor(BM[property], levels = rev(BM))]
bt <- fread(file.path(AGG, "vae_vs_cubist_cv10_bh.csv"))[lib %in% c("VisNIR, OSSL", "MIR, OSSL")]
bt[, sensor := sub(",.*", "", lib)]
bm <- merge(bm, bt[, .(sensor, property = prop, dR2 = d, p)], by = c("sensor", "property"))
bm[, sensor := factor(sensor, levels = c("VisNIR", "MIR"))]
bl <- melt(bm[, .(sensor, pl, Published = paper_R2, Cubist = cubist_cor2, `PCA-VAE` = pcavae_cor2)], id.vars = c("sensor", "pl"),
           variable.name = "model", value.name = "r2")
BM_COL <- c(Published = INK, Cubist = ORANGE, `PCA-VAE` = BLUE)
BM_LAB <- c("Published (Safanelli et al.)", "Cubist, this study", "PCA-VAE")
ptxt <- function(p) ifelse(p < 1e-4, "p < 0.0001", sprintf("p = %.3f", p))
brr <- bl[, .(lo = min(r2), hi = max(r2)), by = .(sensor, pl)]
pc <- ggplot(bl, aes(r2, pl)) +
  geom_segment(data = brr, aes(x = lo, xend = hi, yend = pl), colour = LIGHT, linewidth = 2.6, lineend = "round") +
  geom_point(aes(colour = model, shape = model), size = 1.9, stroke = 0.8) +
  geom_text(data = bm, aes(x = 1.003, label = sprintf("%+.3f, %s", dR2, ptxt(p))), hjust = 0, size = 2.1, colour = QUIET) +
  facet_wrap(~sensor, ncol = 1) +
  scale_colour_manual(values = BM_COL, labels = BM_LAB, name = NULL) +
  scale_shape_manual(values = c(Published = 1, Cubist = 16, `PCA-VAE` = 16), labels = BM_LAB, name = NULL) +
  scale_x_continuous(limits = c(0.8, 1.075), breaks = seq(0.8, 1, 0.05)) +
  labs(x = "r², pooled out-of-fold predictions", y = NULL, tag = "c",
       title = "The benchmark models: replicated, then improved",
       subtitle = "Numbers: PCA-VAE minus Cubist in fold-mean R², and the paired test (FDR-adjusted).") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7),
                     legend.position = "bottom", legend.justification = "left")
bm[, red := 100 * (pcavae_RMSE / cubist_RMSE - 1)]
pd <- ggplot(bm, aes(red, pl)) +
  geom_vline(xintercept = 0, colour = GREY, linewidth = 0.4) +
  geom_col(fill = BLUE, width = 0.55, orientation = "y") +
  geom_text(aes(x = red - 1, label = sprintf("%.2f → %.2f", cubist_RMSE, pcavae_RMSE)), hjust = 1, size = 2.1, colour = QUIET) +
  facet_wrap(~sensor, ncol = 1) +
  scale_x_continuous(limits = c(-45, 2), breaks = seq(-40, 0, 10), labels = function(x) paste0(x, "%")) +
  scale_y_discrete(labels = NULL) +
  labs(x = "RMSE of the PCA-VAE relative to Cubist", y = NULL, tag = "d", title = "RMSE",
       subtitle = "Numbers: Cubist → PCA-VAE, on the\nmodelling scale.") +
  theme_ms() + theme(panel.grid.major.y = element_blank())
p <- (pa + pb + plot_layout(widths = c(1, 1.1))) / (pc + pd + plot_layout(widths = c(1.45, 1))) + plot_layout(heights = c(1, 0.85))
save_fig(p, "Fig_replication", 190, 190)
