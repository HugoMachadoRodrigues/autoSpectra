# Conformal prediction intervals on the held-out evaluation half (released
# PCA-VAE, full range). Columns: properties. Rows: (a) coverage at every
# nominal level, (b) 90% coverage by decile of ensemble spread, (c) median 90%
# interval width by the same deciles, in original units; (d) coverage of
# Cubist and PCA-VAE at the three levels predict_soil() offers.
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
# (d) Cubist and PCA-VAE side by side (formerly Table 4): coverage of the
# intervals as predict_soil() delivers them (back-transformed and bounded),
# at the three levels it offers, on the same evaluation half.
fc <- fread(file.path(AGG, "coverage_delivered.csv"))[family %in% c("Cubist", "PCAVAE")]
fc[, dev := 100 * (cov_delivered - level)][, punit := factor(UNIT[prop], levels = UNIT)]
fc[, fam := factor(fifelse(family == "PCAVAE", "PCA-VAE", "Cubist"), levels = c("Cubist", "PCA-VAE"))]
fc[, sens := factor(fifelse(sensor == "mir", "MIR", "VisNIR"), levels = names(SEN))]
fc[, x := match(level, c(0.68, 0.90, 0.95)) + fifelse(fam == "Cubist", -0.17, 0.17) + fifelse(sens == "VisNIR", -0.06, 0.06)]
md <- fc[, max(abs(dev))]
pd <- ggplot(fc, aes(x, dev, colour = fam, shape = sens)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -2, ymax = 2, fill = PAPER) +
  geom_hline(yintercept = 0, colour = GREY, linewidth = 0.3) +
  geom_segment(aes(xend = x, y = 0, yend = dev), linewidth = 0.35, alpha = 0.6, show.legend = FALSE) +
  geom_point(size = 1.5) +
  facet_wrap(~punit, nrow = 1) +
  scale_colour_manual(values = MODEL[c("Cubist", "PCA-VAE")], name = NULL) +
  scale_shape_manual(values = c(VisNIR = 16, MIR = 17), name = NULL) +
  scale_x_continuous(breaks = 1:3, labels = c("68%", "90%", "95%"), expand = expansion(add = 0.45)) +
  scale_y_continuous(limits = c(-2.5, 2.5), breaks = seq(-2, 2, 1), labels = function(x) sprintf("%+d", x)) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  labs(x = "Nominal coverage", y = "Observed minus\nnominal (points)", tag = "d",
       title = "Cubist intervals are as well calibrated as the PCA-VAE's",
       subtitle = sprintf("Both families as predict_soil() delivers them (back-transformed and bounded), same held-out soils. Largest miss %.1f points.", md)) +
  theme_ms() + row_theme + theme(legend.position = "top", panel.grid.major.x = element_blank())
p <- pa / pb / pc / pd
save_fig(p, "Fig_intervals", 190, 240)
