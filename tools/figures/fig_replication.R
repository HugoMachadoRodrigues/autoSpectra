# Replication of the published OSSL Cubist models (Safanelli et al., 2025, Table S2):
# squared correlation of pooled out-of-fold predictions, published against ours.
source("tools/figures/theme.R")
cv <- fread(file.path(AGG, "cv10_cubist_pcavae.csv"))
cv[, lib := factor(LIB_OF[type], levels = names(LIBS))]
cv[, d := cubist_cor2 - paper_R2]
n_in <- cv[, sum(abs(d) <= 0.02)]; med <- cv[, median(abs(d))]
lab <- cv[abs(d) > 0.05]
lab[, txt := paste0(property, " (", sub(",.*", "", lib), ")")]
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
       subtitle = "Cubist, random 10-fold CV: squared correlation of\nthe pooled out-of-fold predictions") +
  theme_ms()
pb <- ggplot(cv, aes(d)) +
  annotate("rect", xmin = -0.02, xmax = 0.02, ymin = -Inf, ymax = Inf, fill = PAPER) +
  geom_histogram(aes(fill = lib), binwidth = 0.004, boundary = 0, colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = 0, colour = GREY, linewidth = 0.4) +
  annotate("text", x = 0.03, y = Inf, vjust = 1.4, hjust = 0, size = 2.5, colour = INK, lineheight = 1.05,
           label = sprintf("%d of 141 within ±0.02\nmedian absolute\ndifference %.3f", n_in, med)) +
  scale_fill_manual(values = LIBS, name = NULL, guide = "none") +
  scale_x_continuous(limits = c(-0.1, 0.1), breaks = seq(-0.1, 0.1, 0.05), labels = function(x) sprintf("%+.2f", x), oob = scales::squish) +
  labs(x = "This study minus published", y = "Models", tag = "b",
       title = "Differences are centred on zero",
       subtitle = sprintf("%d of the %d differences beyond ±0.02 are NeoSpectra models,\nthe smallest library", cv[abs(d) > 0.02 & grepl("neospectra", type), .N], cv[abs(d) > 0.02, .N])) +
  theme_ms()
p <- (pa + pb + plot_layout(widths = c(1, 1.05), guides = "collect")) & theme(legend.position = "bottom", legend.justification = "center")
save_fig(p, "Fig_replication", 190, 105)
