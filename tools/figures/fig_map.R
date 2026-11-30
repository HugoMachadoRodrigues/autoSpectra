source("tools/figures/theme.R")
CLS <- list(
  "C and N"   = c("oc", "c.tot", "n.tot", "caco3"),
  "Texture and physical" = c("clay.tot", "silt.tot", "sand.tot", "bd", "cf", "aggstb", "wr.33kPa", "wr.1500kPa", "awc.33.1500kPa"),
  "pH, salts" = c("ph.h2o", "ph.cacl2", "acidity", "ec"),
  "Exchangeable cations" = c("cec", "ca.ext", "mg.ext", "k.ext", "na.ext", "al.ext", "ca.ext.m3", "mg.ext.m3", "k.ext.m3", "na.ext.m3", "al.ext.m3"),
  "Oxides" = c("fe.dith", "fe.ox", "al.dith", "al.ox"),
  "Nutrients and trace elements" = c("p.ext", "p.ext.bray", "p.ext.m3", "s.tot", "b.ext", "cu.ext", "fe.ext", "mn.ext", "mn.ext.m3", "zn.ext"))
key <- data.table(prop = unlist(CLS), class = rep(names(CLS), lengths(CLS)))
key[, class := factor(class, levels = names(CLS))][, prop := factor(prop, levels = unlist(CLS))]
a <- fread(file.path(AGG, "vae_vs_cubist_cv10.csv"))
a <- merge(a[, .(row = lib, prop, d, cls)], key[, .(prop = as.character(prop), class)], by = "prop")
a[, prop := factor(prop, levels = unlist(CLS))]
a[, row := factor(row, levels = rev(c("VisNIR, OSSL", "MIR, OSSL", "NeoSpectra, OSSL", "VisNIR, KSSL", "MIR, KSSL")))]
b <- fread(file.path(AGG, "window_cv10.csv"))
b[, row := fifelse(sensor == "MIR", "MIR 700–3800 cm⁻¹", paste0("VisNIR ", window))]   # from tools/window_cv_table.R --csv
b <- merge(b[, .(row, prop, d = diff, cls = verdict)], key[, .(prop = as.character(prop), class)], by = "prop")
b[, prop := factor(prop, levels = unlist(CLS))]
b[, row := factor(row, levels = rev(c("VisNIR 800–2500 nm", "VisNIR 1000–2500 nm", "VisNIR 1350–2500 nm", "MIR 700–3800 cm⁻¹")))]
lim <- 0.15
fill_sc <- scale_fill_gradient2(low = RED, mid = "#f7f6f2", high = BLUE, midpoint = 0, limits = c(-lim, lim),
                                oob = scales::squish, breaks = c(-0.15, -0.1, -0.05, 0, 0.05, 0.1, 0.15),
                                labels = function(x) sprintf("%+.2f", x), name = "ΔR²")
tile <- function(dt, title, tag) ggplot(dt, aes(prop, row)) +
  geom_tile(aes(fill = d), colour = "white", linewidth = 0.5) +
  geom_point(data = dt[cls == "no detectable difference"], shape = 21, size = 1.1, fill = "white", colour = GREY, stroke = 0.4) +
  geom_point(data = dt[cls == "worse"], shape = 4, size = 1.2, colour = INK, stroke = 0.5) +
  facet_grid(. ~ class, scales = "free_x", space = "free_x") + fill_sc +
  scale_x_discrete(drop = TRUE) + labs(x = NULL, y = NULL, title = title, tag = tag) +
  theme_ms(7.5) + theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
                        strip.text = element_text(size = 7, face = "bold"), panel.spacing.x = unit(1.5, "mm"),
                        legend.key.width = unit(14, "mm"), legend.key.height = unit(2.2, "mm"))
pa <- tile(a, sprintf("PCA-VAE minus Cubist, five libraries (%d better, %d no detectable difference, %d worse)",
                      sum(a$cls == "better"), sum(a$cls == "no detectable difference"), sum(a$cls == "worse")), "a")
pb <- tile(b, "Instrument window minus full range, PCA-VAE", "b")
p <- (pa / pb) + plot_layout(heights = c(5, 4), guides = "collect") &
  theme(legend.position = "bottom", legend.title = element_text(vjust = 0.8))
p <- p + plot_annotation(caption = "Colour: difference in 10-fold R² on identical folds. Open circle: no detectable difference; cross: worse\n(corrected resampled t-test, Benjamini–Hochberg FDR < 0.05). Blank: property not modelled.",
                         theme = theme(plot.caption = element_text(size = 6.3, colour = QUIET, hjust = 0)))
save_fig(p, "Fig_map", 190, 125)
