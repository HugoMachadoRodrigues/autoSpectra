source("tools/figures/theme.R")
q <- fread(file.path(AGG, "spectra_quantiles.csv"))
vis <- q[set == "visnir_ref" & wl >= 400]
win <- data.table(start = c(800, 1000, 1350), lab = c("800–2500 nm  benchtop FT-NIR", "1000–2500 nm", "1350–2500 nm  handheld range"), y = c(0.82, 0.755, 0.69))
feat_v <- data.table(x = c(900, 1400, 1900, 2200, 2340), lab = c("Fe oxides", "O–H", "H₂O", "Al–OH\n(clay)", "CO₃"))
pa <- ggplot(vis, aes(wl)) +
  geom_segment(data = win, aes(x = start, xend = 2500, y = y, yend = y), colour = GREY, linewidth = 1.6, lineend = "round") +
  geom_text(data = win, aes(x = start, y = y + 0.03, label = lab), hjust = 0, size = 2.3, colour = QUIET) +
  geom_vline(data = feat_v, aes(xintercept = x), colour = LIGHT, linewidth = 0.4, linetype = "22") +
  geom_ribbon(aes(ymin = q10, ymax = q90), fill = BLUE, alpha = 0.10) +
  geom_ribbon(aes(ymin = q25, ymax = q75), fill = BLUE, alpha = 0.22) +
  geom_line(aes(y = q50), colour = BLUE, linewidth = 0.6) +
  geom_label(data = feat_v, aes(x = x, y = 0.04, label = lab), size = 2.2, colour = INK, linewidth = 0, fill = "white", lineheight = 0.9) +
  scale_x_continuous(breaks = seq(400, 2500, 300), expand = expansion(0.01)) +
  scale_y_continuous(limits = c(0, 0.87), breaks = seq(0, 0.6, 0.2)) +
  labs(x = "Wavelength (nm)", y = "Reflectance", tag = "a",
       title = sprintf("VisNIR library, %s spectra: median, interquartile and 10–90%% range", format(max(vis$n), big.mark = ","))) + theme_ms()
mir <- q[set == "mir_abs"]
feat_m <- data.table(x = c(3620, 2930, 2515, 1790, 1000), lab = c("Al–OH\n(kaolinite)", "C–H\n(organic)", "CO₃\n(calcite)", "Si–O\n(quartz)", "Si–O"))
pb <- ggplot(mir, aes(wl)) +
  annotate("rect", xmin = 700, xmax = 3800, ymin = -Inf, ymax = Inf, fill = "#f4f3ef") +
  annotate("text", x = 3780, y = 2.45, label = "700–3800 cm⁻¹ window", hjust = 0, size = 2.3, colour = QUIET) +
  geom_vline(data = feat_m, aes(xintercept = x), colour = LIGHT, linewidth = 0.4, linetype = "22") +
  geom_ribbon(aes(ymin = q10, ymax = q90), fill = BLUE, alpha = 0.10) +
  geom_ribbon(aes(ymin = q25, ymax = q75), fill = BLUE, alpha = 0.22) +
  geom_line(aes(y = q50), colour = BLUE, linewidth = 0.6) +
  geom_label(data = feat_m, aes(x = x, y = 0.15, label = lab), size = 2.2, colour = INK, linewidth = 0, fill = "white", lineheight = 0.9) +
  scale_x_reverse(breaks = seq(4000, 600, -400), expand = expansion(0.01)) +
  scale_y_continuous(limits = c(0, 2.55)) +
  labs(x = "Wavenumber (cm⁻¹)", y = "Absorbance", tag = "b",
       title = sprintf("MIR library, %s spectra", format(max(mir$n), big.mark = ","))) + theme_ms()
s <- rbind(q[set == "visnir_snv_1350", .(wl, q25, q50, q75, src = "Benchtop VisNIR library")],
           q[set == "neospectra_snv_1350", .(wl, q25, q50, q75, src = "NeoSpectra handheld")])
pc <- ggplot(s, aes(wl, colour = src, fill = src)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.18, colour = NA) +
  geom_line(aes(y = q50), linewidth = 0.6) +
  scale_colour_manual(values = c(BLUE, ORANGE), name = NULL) + scale_fill_manual(values = c(BLUE, ORANGE), name = NULL) +
  scale_x_continuous(breaks = seq(1400, 2500, 200)) +
  labs(x = "Wavelength (nm)", y = "SNV reflectance", tag = "c",
       title = "Handheld against benchtop, 1350–2500 nm, after SNV") +
  theme_ms() + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
p <- pa / (pb | pc) + plot_layout(heights = c(1, 1))
save_fig(p, "Fig_spectra", 190, 150)
