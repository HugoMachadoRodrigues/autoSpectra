# Conformal prediction intervals on the held-out evaluation half (released
# PCA-VAE, full range). Columns: properties. Rows: (a) coverage at every
# nominal level, (b) 90% coverage by decile of ensemble spread, (c) median 90%
# interval width by the same deciles, in original units.
source("tools/figures/theme.R")
SEN <- SENS[c("VisNIR", "MIR")]
UNIT <- c(oc = "Organic carbon (%)", n.tot = "Total nitrogen (%)", ph.h2o = "pH (water)", clay.tot = "Clay (%)")
cv <- fread(file.path(AGG, "coverage_by_level.csv"))
cv[, dev := 100 * (coverage - level)][, punit := factor(UNIT[prop], levels = UNIT)][, sensor := factor(sensor, levels = names(SEN))]
dc <- fread(file.path(AGG, "coverage_by_spread_decile.csv"))
dc[, punit := factor(UNIT[prop], levels = UNIT)][, sensor := factor(sensor, levels = names(SEN))]
mx <- cv[, max(abs(dev))]
row_theme <- theme(strip.text = element_text(size = 7.5), panel.spacing = unit(4, "mm"), legend.position = "none")
pa <- ggplot(cv, aes(100 * level, dev, colour = sensor)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -2, ymax = 2, fill = PAPER) +
  geom_hline(yintercept = 0, colour = GREY, linewidth = 0.3) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~punit, nrow = 1) +
  scale_colour_manual(values = SEN, name = NULL) +
  scale_y_continuous(limits = c(-4, 4), breaks = seq(-4, 4, 2), labels = function(x) sprintf("%+d", x)) +
  scale_x_continuous(breaks = c(50, 75, 100)) +
  labs(x = "Nominal coverage (%)", y = "Observed minus\nnominal (points)", tag = "a",
       title = "The intervals hold their promised coverage at every level",
       subtitle = sprintf("Share of held-out soils inside the interval, minus the level asked for, from 50%% to 99%%. Grey band: ±2 points; largest miss %.1f points.", mx)) +
  theme_ms() + row_theme + theme(legend.position = "top")
pb <- ggplot(dc, aes(decile, 100 * coverage90, colour = sensor)) +
  geom_hline(yintercept = 90, colour = GREY, linewidth = 0.3, linetype = "22") +
  geom_line(linewidth = 0.5) + geom_point(size = 0.8) +
  facet_wrap(~punit, nrow = 1) +
  scale_colour_manual(values = SEN) + scale_x_continuous(breaks = c(1, 5, 10)) +
  scale_y_continuous(limits = c(75, 100), breaks = seq(75, 100, 5)) +
  labs(x = "Decile of ensemble spread (1 = members agree, 10 = members disagree)", y = "90% interval\ncoverage (%)", tag = "b",
       title = "Coverage stays near 90% except where the ensemble disagrees most",
       subtitle = sprintf("Held-out soils grouped by how much the five networks disagree; dashed line: 90%%. Deciles 1–8: %.0f–%.0f%%; deciles 9–10: down to %.0f%%.",
                          dc[decile <= 8, 100 * min(coverage90)], dc[decile <= 8, 100 * max(coverage90)], dc[decile >= 9, 100 * min(coverage90)])) +
  theme_ms() + row_theme
rat <- dc[, .(r = width_orig[decile == 10] / width_orig[decile == 1], y = width_orig[decile == 10]), by = .(punit, sensor)]
pc <- ggplot(dc, aes(decile, width_orig, colour = sensor)) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.8) +
  geom_text(data = rat, aes(x = 10.4, y = y, label = sprintf("×%.1f", r)), hjust = 0, size = 2.2, show.legend = FALSE) +
  facet_wrap(~punit, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = SEN) + scale_x_continuous(breaks = c(1, 5, 10), expand = expansion(add = c(0.5, 1.6))) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Decile of ensemble spread (1 = members agree, 10 = members disagree)", y = "Median 90% interval\nwidth (original units)", tag = "c",
       title = "The interval widens where the ensemble disagrees",
       subtitle = "Numbers: width in the top decile divided by width in the bottom decile.") +
  theme_ms() + row_theme
p <- pa / pb / pc
save_fig(p, "Fig_intervals", 190, 185)
