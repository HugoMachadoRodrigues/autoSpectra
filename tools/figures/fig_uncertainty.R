source("tools/figures/theme.R")
SENS <- c(VisNIR = "#7a52c7", MIR = "#2a9d8f")
PROP <- c(oc = "Organic carbon", n.tot = "Total nitrogen", ph.h2o = "pH (water)", clay.tot = "Clay")
LTY  <- c("Organic carbon" = "solid", "Total nitrogen" = "22", "pH (water)" = "42", "Clay" = "1343")
cv <- fread(file.path(AGG, "coverage_by_level.csv"))
cv[, dev := 100 * (coverage - level)][, id := paste(sensor, prop)][, prop := factor(PROP[prop], levels = PROP)]
pa <- ggplot(cv, aes(100 * level, dev, group = id, colour = sensor, linetype = prop)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -2, ymax = 2, fill = "#f4f3ef") +
  geom_hline(yintercept = 0, colour = GREY, linewidth = 0.3) +
  geom_line(linewidth = 0.45, alpha = 0.85) +
  scale_colour_manual(values = SENS, name = NULL) +
  scale_linetype_manual(values = LTY, name = NULL) +
  scale_y_continuous(limits = c(-5, 5), breaks = seq(-4, 4, 2), labels = function(x) sprintf("%+d", x)) +
  scale_x_continuous(breaks = seq(50, 100, 10)) +
  labs(x = "Nominal coverage (%)", y = "Empirical − nominal (points)", tag = "a",
       title = "Coverage holds at every level") + theme_ms() + theme(legend.position = c(0.02, 0.02), legend.justification = c(0, 0), legend.box = "horizontal",
        legend.key.width = unit(7, "mm"), legend.spacing.y = unit(0, "mm"), legend.key.height = unit(3, "mm"))
dc <- fread(file.path(AGG, "coverage_by_spread_decile.csv"))[, id := paste(sensor, prop)][, prop := factor(PROP[prop], levels = PROP)]
pb1 <- ggplot(dc, aes(decile, 100 * coverage90, group = id, colour = sensor, linetype = prop)) +
  geom_hline(yintercept = 90, colour = GREY, linewidth = 0.3, linetype = "22") +
  geom_line(linewidth = 0.45, alpha = 0.85) + geom_point(size = 0.7) +
  scale_colour_manual(values = SENS, guide = "none") + scale_linetype_manual(values = LTY, guide = "none") + scale_x_continuous(breaks = 1:10) +
  scale_y_continuous(limits = c(75, 100)) +
  labs(x = NULL, y = "90% interval\ncoverage (%)", tag = "b", title = "From agreeing to disputed predictions") + theme_ms()
UNIT <- c("Organic carbon" = "Organic carbon (%)", "Total nitrogen" = "Total nitrogen (%)", "pH (water)" = "pH (water)", "Clay" = "Clay (%)")
dc[, punit := factor(UNIT[as.character(prop)], levels = UNIT)]
pb2 <- ggplot(dc, aes(decile, width_orig, group = id, colour = sensor)) +
  geom_line(linewidth = 0.45, alpha = 0.85) + geom_point(size = 0.6) +
  facet_wrap(~punit, nrow = 2, scales = "free_y") +
  scale_colour_manual(values = SENS, guide = "none") + scale_x_continuous(breaks = c(1, 5, 10)) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Decile of ensemble spread (held-out evaluation half)", y = "Median 90% interval width\n(original units)") +
  theme_ms() + theme(strip.text = element_text(size = 6.5), panel.spacing = unit(2, "mm"))
h <- fread(file.path(AGG, "domain_hist2d.csv"))
sm <- fread(file.path(AGG, "domain_summary.csv"))
h[, frac := N / sum(N), by = src]
h[, src := factor(src, levels = c("Library, held-out", "NeoSpectra"))]
lab <- sm[, .(src = factor(src, levels = levels(h$src)),
              txt = sprintf("%s scans\ninside both limits: %.1f%%", format(n, big.mark = ","), 100 * in_both))]
pc <- ggplot(h, aes(lq, lt)) +
  geom_tile(aes(fill = frac), width = 0.05, height = 0.05) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0, fill = NA, colour = INK, linewidth = 0.4, linetype = "22") +
  geom_vline(xintercept = 0, colour = INK, linewidth = 0.25) + geom_hline(yintercept = 0, colour = INK, linewidth = 0.25) +
  geom_text(data = lab, aes(x = 3.05, y = -2.7, label = txt), hjust = 1, vjust = 0, size = 2.3, colour = INK, lineheight = 0.9) +
  facet_wrap(~src) +
  scale_fill_gradientn(colours = c("#eef3fb", "#9fbde8", BLUE, "#123a7a"), trans = "sqrt", name = "Share of scans",
                       labels = scales::percent_format(accuracy = 0.1)) +
  scale_x_continuous(limits = c(-2.8, 3.15), breaks = -2:3, labels = scales::math_format(10^.x)) +
  scale_y_continuous(limits = c(-2.8, 3.15), breaks = -2:3, labels = scales::math_format(10^.x)) +
  labs(x = "Q-statistic / its 99th-percentile limit", y = "Hotelling T² / its 99th-percentile limit", tag = "c",
       title = "The handheld scans fall outside the library: 1350–2500 nm model, organic carbon") +
  theme_ms() + theme(legend.position = "right", legend.key.height = unit(8, "mm"), legend.key.width = unit(2.5, "mm"),
                     panel.grid.major = element_blank())
p <- (pa | (pb1 / pb2 + plot_layout(heights = c(1, 1.6)))) / pc + plot_layout(heights = c(1.15, 1))
save_fig(p, "Fig_uncertainty", 190, 195)
