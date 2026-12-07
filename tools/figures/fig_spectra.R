source("tools/figures/theme.R")
q <- fread(file.path(AGG, "spectra_quantiles.csv"))
vis <- q[set == "visnir_ref" & wl >= 400]
win <- data.table(start = c(800, 1000, 1350), lab = c("benchtop FT-NIR  800–2500 nm", "1000–2500 nm", "handheld  1350–2500 nm"), y = c(0.82, 0.755, 0.69))
feat_v <- data.table(x = c(900, 1400, 1900, 2200, 2340), lab = c("Fe oxides", "O–H", "H₂O", "Al–OH\n(clay)", "CO₃"))
pa <- ggplot(vis, aes(wl)) +
  geom_segment(data = win, aes(x = start, xend = 2500, y = y, yend = y), colour = GREY, linewidth = 1.6, lineend = "round") +
  geom_text(data = win, aes(x = start - 15, y = y, label = lab), hjust = 1, size = 2.2, colour = QUIET) +
  geom_vline(data = feat_v, aes(xintercept = x), colour = LIGHT, linewidth = 0.4, linetype = "22") +
  geom_ribbon(aes(ymin = q10, ymax = q90), fill = SENS[["VisNIR"]], alpha = 0.10) +
  geom_ribbon(aes(ymin = q25, ymax = q75), fill = SENS[["VisNIR"]], alpha = 0.22) +
  geom_line(aes(y = q50), colour = SENS[["VisNIR"]], linewidth = 0.6) +
  geom_label(data = feat_v, aes(x = x, y = 0.04, label = lab), size = 2.2, colour = INK, linewidth = 0, fill = "white", lineheight = 0.9) +
  scale_x_continuous(breaks = seq(400, 2500, 300), expand = expansion(0.01)) +
  scale_y_continuous(limits = c(0, 0.87), breaks = seq(0, 0.6, 0.2)) +
  labs(x = "Wavelength (nm)", y = "Reflectance", tag = "a",
       title = sprintf("VisNIR library, %s spectra", format(max(vis$n), big.mark = ",")),
       subtitle = "Line: median; bands: interquartile and 10–90% range. Grey bars: the instrument windows on which models were also trained (Fig. 5).\nLabels: absorption features that carry information on soil properties.") + theme_ms()
pa <- pa + coord_cartesian(clip = "off")
mir <- q[set == "mir_abs"]
feat_m <- data.table(y = c(0.15, 0.15, 2.2, 0.15, 0.15), x = c(3620, 2930, 2515, 1790, 1000), lab = c("Al–OH\n(kaolinite)", "C–H\n(organic)", "CO₃\n(calcite)", "Si–O\n(quartz)", "Si–O"))
pb <- ggplot(mir, aes(wl)) +
  annotate("rect", xmin = 700, xmax = 3800, ymin = -Inf, ymax = Inf, fill = "#f4f3ef") +
    geom_vline(data = feat_m, aes(xintercept = x), colour = LIGHT, linewidth = 0.4, linetype = "22") +
  geom_ribbon(aes(ymin = q10, ymax = q90), fill = SENS[["MIR"]], alpha = 0.10) +
  geom_ribbon(aes(ymin = q25, ymax = q75), fill = SENS[["MIR"]], alpha = 0.22) +
  geom_line(aes(y = q50), colour = SENS[["MIR"]], linewidth = 0.6) +
  geom_label(data = feat_m, aes(x = x, y = y, label = lab), size = 2.2, colour = INK, linewidth = 0, fill = "white", lineheight = 0.9) +
  scale_x_reverse(breaks = seq(4000, 600, -400), expand = expansion(0.01)) +
  scale_y_continuous(limits = c(0, 2.55)) +
  labs(x = "Wavenumber (cm⁻¹)", y = "Absorbance", tag = "b",
       title = sprintf("MIR library, %s spectra", format(max(mir$n), big.mark = ",")),
       subtitle = "As in a. Shaded: the 700–3800 cm⁻¹ window\nalso modelled (Fig. 5).") + theme_ms()
o <- fread(file.path(AGG, "data_origin.csv"))
o <- o[, .(N = max(N), k = .N), by = .(sensor, dataset)]
o[, sensor := factor(fifelse(sensor == "mir", "MIR", "VisNIR"), levels = c("VisNIR", "MIR"))]
o[, ds := sub("\\.SSL$", "", dataset)][, ds := sub("ICRAF.ISRIC", "ICRAF-ISRIC", ds)][, ds := sub("LUCAS.WOODWELL", "LUCAS-Woodwell", ds)]
o[, key := paste(sensor, ds)][, key := factor(key, levels = o[order(sensor, N), key])]
o[, txt := sprintf("%s  ·  %d properties", scales::comma(N), k)]
pc <- ggplot(o, aes(N, key, colour = sensor)) +
  geom_segment(aes(x = 100, xend = N, yend = key), linewidth = 0.5, alpha = 0.5) +
  geom_point(size = 2) +
  geom_text(aes(label = txt), hjust = -0.12, size = 2.1, colour = QUIET) +
  facet_grid(sensor ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_colour_manual(values = SENS, guide = "none") +
  scale_y_discrete(labels = function(x) sub("^(VisNIR|MIR) ", "", x)) +
  scale_x_log10(labels = c("100", "1,000", "10,000", "100,000"), breaks = c(100, 1000, 10000, 1e5), expand = expansion(mult = c(0, 0.95))) +
  labs(x = "Labelled samples (largest over properties; log scale)", y = NULL, tag = "c",
       title = "Where the samples come from",
       subtitle = "Contributing datasets of the OSSL. Leave-one-dataset-out\nwithholds one of these at a time; KSSL and LUCAS dominate.") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), strip.placement = "outside",
                     strip.text.y.left = element_text(angle = 90, face = "bold", hjust = 0.5),
                     axis.text.y = element_text(colour = INK))
# (d) Training and held-out test samples of the four benchmark properties
# (formerly Table 1): grouped 80/20 split, the same for Cubist and PCA-VAE.
z <- fread(file.path(AGG, "split_sizes.csv"))
z[, sensor := factor(fifelse(sensor == "mir", "MIR", "VisNIR"), levels = c("VisNIR", "MIR"))]
z[, prop := factor(PROP_LAB[prop], levels = rev(PROP_LAB))]
zl <- melt(z, id.vars = c("sensor", "prop"), variable.name = "part", value.name = "n")
zl[, part := factor(fifelse(part == "n_train", "Training", "Held-out test"), levels = c("Held-out test", "Training"))]
zl[, fillk := paste(sensor, part)]
FILLS <- c(`VisNIR Training` = SENS[["VisNIR"]], `VisNIR Held-out test` = "#c9b8ea",
           `MIR Training` = SENS[["MIR"]], `MIR Held-out test` = "#a9dcd4")
z[, tot := n_train + n_test]
pd <- ggplot(zl, aes(n, prop, fill = fillk)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.3) +
  geom_text(data = zl[part == "Training"], aes(x = n / 2, label = scales::comma(n)), size = 2.1, colour = "white") +
  geom_text(data = z, aes(x = tot, y = prop, label = sprintf("+ %s test  =  %s", scales::comma(n_test), scales::comma(tot))),
            inherit.aes = FALSE, hjust = -0.05, size = 2.1, colour = QUIET) +
  facet_wrap(~sensor, nrow = 1) +
  scale_fill_manual(values = FILLS, guide = "none") +
  scale_x_continuous(labels = scales::comma, breaks = seq(0, 80000, 20000), expand = expansion(mult = c(0, 0.6))) +
  labs(x = "Labelled samples", y = NULL, tag = "d",
       title = "Training and held-out test samples of the four benchmark properties",
       subtitle = "Grouped 80/20 split of the full-range library, the same for Cubist and PCA-VAE. Dark: training; light: held-out test (number on the right).") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK),
                     panel.spacing.x = unit(8, "mm"), strip.text = element_text(size = 8))
p <- pa / (pb | pc) / pd + plot_layout(heights = c(1, 1.1, 0.42))
save_fig(p, "Fig_spectra", 190, 200)
