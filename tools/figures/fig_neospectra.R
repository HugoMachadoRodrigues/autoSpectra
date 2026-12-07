# NeoSpectra handheld: (a) its spectra next to the benchtop library after SNV,
# (b) where its scans fall in the library model's applicability domain,
# (c) observed against predicted on the same held-out soils for a model trained
# on handheld scans and one trained on the benchtop library (1350-2500 nm),
# (d) domain flags and accuracy on all NeoSpectra scans (formerly a table).
source("tools/figures/theme.R")
MOD <- c(`Trained on NeoSpectra scans` = BLUE, `Trained on benchtop library, 1350-2500 nm` = ORANGE)
MOD_LAB <- c(`Trained on NeoSpectra scans` = "Model trained on\nhandheld scans",
             `Trained on benchtop library, 1350-2500 nm` = "Model trained on\nbenchtop library")

# ---- a: spectra ----
q <- fread(file.path(AGG, "spectra_quantiles.csv"))
s <- rbind(q[set == "visnir_snv_1350", .(wl, q25, q50, q75, n, src = "Benchtop library")],
           q[set == "neospectra_snv_1350", .(wl, q25, q50, q75, n, src = "NeoSpectra handheld")])
nlab <- s[, .(n = max(n)), by = src][, txt := sprintf("%s (%s scans)", src, scales::comma(n))]
s[, src := factor(src, levels = nlab$src, labels = nlab$txt)]
pa <- ggplot(s, aes(wl, colour = src, fill = src)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.18, colour = NA) +
  geom_line(aes(y = q50), linewidth = 0.6) +
  scale_colour_manual(values = c(SENS[["VisNIR"]], SENS[["NeoSpectra"]]), name = NULL) +
  scale_fill_manual(values = c(SENS[["VisNIR"]], SENS[["NeoSpectra"]]), name = NULL) +
  scale_x_continuous(breaks = seq(1400, 2500, 200)) +
  guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
  labs(x = "Wavelength (nm)", y = "Reflectance after SNV", tag = "a",
       title = "Different instruments, different spectra",
       subtitle = "Median and interquartile range, 1350–2500 nm.\nThe two sets are different soils.") +
  theme_ms() + theme(legend.position = c(0.02, 0.02), legend.justification = c(0, 0),
                     legend.background = element_rect(fill = "white", colour = NA))

# ---- b: applicability domain ----
h  <- fread(file.path(AGG, "domain_hist2d.csv"))
sm <- fread(file.path(AGG, "domain_summary.csv"))
lev <- c("Library, held-out", "NeoSpectra")
h[, frac := N / sum(N), by = src]
h[, src := factor(src, levels = lev, labels = c("Library scans, held out", "NeoSpectra scans"))]
lb <- sm[, .(src = factor(src, levels = lev, labels = levels(h$src)),
             txt = sprintf("%s scans\n%.0f%% inside both limits", format(n, big.mark = ","), 100 * in_both))]
pb <- ggplot(h, aes(lq, lt)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0, fill = "#eef6f0") +
  geom_tile(aes(fill = frac), width = 0.05, height = 0.05) +
  geom_vline(xintercept = 0, colour = INK, linewidth = 0.25, linetype = "22") +
  geom_hline(yintercept = 0, colour = INK, linewidth = 0.25, linetype = "22") +
  annotate("text", x = -2.7, y = -2.7, label = "inside", hjust = 0, vjust = 0, size = 2.2, colour = GREEN, fontface = "bold") +
  geom_label(data = lb, aes(x = -2.7, y = 3.05, label = txt), hjust = 0, vjust = 1, size = 2.3, colour = INK, lineheight = 0.95, fill = "white", linewidth = 0, label.padding = unit(0.6, "mm")) +
  facet_wrap(~src) +
  scale_fill_gradientn(colours = c("#eef3fb", "#9fbde8", BLUE, "#123a7a"), trans = "sqrt", name = "Share\nof scans",
                       labels = scales::percent_format(accuracy = 0.1)) +
  scale_x_continuous(limits = c(-2.8, 3.15), breaks = -2:3, labels = scales::math_format(10^.x)) +
  scale_y_continuous(limits = c(-2.8, 3.15), breaks = -2:3, labels = scales::math_format(10^.x)) +
  coord_equal() +
  labs(x = "Q-statistic ÷ 99th-percentile limit", y = "Hotelling T² ÷ 99th-percentile limit", tag = "b",
       title = "The library model's domain check flags the handheld scans",
       subtitle = "Benchtop 1350–2500 nm model, organic carbon. Dotted lines: limits;\nshaded corner: inside both.") +
  theme_ms() + theme(legend.position = "right", legend.key.height = unit(7, "mm"), legend.key.width = unit(2.5, "mm"),
                     panel.grid.major = element_blank(), panel.spacing = unit(3, "mm"))

# ---- c: observed against predicted, same held-out soils ----
hh <- fread(file.path(AGG, "neospectra_obs_pred_hist.csv"))
mm <- fread(file.path(AGG, "neospectra_two_models.csv"))
hh[, frac := N / sum(N), by = .(prop, model)]
UNIT <- c(oc = "Organic carbon (%)", n.tot = "Total nitrogen (%)", ph.h2o = "pH (water)", clay.tot = "Clay (%)")
one <- function(pr, first) {
  d <- hh[prop == pr]; m <- mm[prop == pr]
  d[, model := factor(model, levels = names(MOD), labels = MOD_LAB)]
  m[, model := factor(model, levels = names(MOD), labels = MOD_LAB)]
  lo <- d$lo[1]; hi <- d$hi[1]; lg <- d$log[1]
  m[, txt := sprintf("R² %s\nbias %+.2g", ifelse(R2 < -9.95, sprintf("%.0f", R2), sprintf("%.2f", R2)), bias)]
  m[, good := R2 > 0]
  brks <- if (lg) log10(c(0.01, 0.1, 1, 10, 100)) else scales::breaks_pretty(4)(c(lo, hi))
  labf <- if (lg) function(x) format(10^x, drop0trailing = TRUE, scientific = FALSE) else waiver()
  ggplot(d, aes(x, y)) +
    geom_abline(slope = 1, intercept = 0, colour = GREY, linewidth = 0.35) +
    geom_tile(aes(fill = model, alpha = frac), width = d$w[1], height = d$w[1]) +
    geom_label(data = m, aes(x = lo, y = hi, label = txt, colour = good), hjust = 0, vjust = 1, size = 2.2,
               fill = "white", linewidth = 0, lineheight = 0.95, label.padding = unit(0.8, "mm")) +
    facet_wrap(~model, ncol = 1, strip.position = if (first) "left" else "top") +
    scale_fill_manual(values = setNames(MOD, MOD_LAB), guide = "none") +
    scale_alpha_continuous(range = c(0.25, 1), trans = "sqrt", guide = "none") +
    scale_colour_manual(values = c(`TRUE` = INK, `FALSE` = RED), guide = "none") +
    scale_x_continuous(breaks = brks, labels = labf) + scale_y_continuous(breaks = brks, labels = labf) +
    coord_equal(xlim = c(lo, hi), ylim = c(lo, hi), expand = TRUE) +
    labs(x = "Observed", y = if (first) "Predicted" else NULL, title = UNIT[[pr]]) +
    theme_ms(7.5) + theme(plot.title = element_text(size = 8, face = "bold"), plot.title.position = "panel",
                          strip.text = element_blank(), panel.spacing = unit(2, "mm"))
}
props <- c("oc", "n.tot", "ph.h2o", "clay.tot")
cols <- lapply(seq_along(props), function(i) one(props[i], i == 1))
n_soil <- mm[prop == "oc", n_soils][1]
rowlab <- function(txt, col) ggplot() + annotate("text", x = 0, y = 0.5, label = txt, angle = 90, size = 2.6,
                                                   colour = col, fontface = "bold", lineheight = 0.95) + theme_void()
labs_col <- rowlab(MOD_LAB[[1]], BLUE) / rowlab(MOD_LAB[[2]], ORANGE)
pc <- wrap_elements(full = (labs_col | wrap_plots(cols, nrow = 1)) + plot_layout(widths = c(0.07, 1)) +
  plot_annotation(title = "Same held-out soils, two models: only the one trained on handheld scans predicts them",
                  subtitle = sprintf("%d–%d soils never used in training; scans averaged per soil; diagonal = perfect agreement; log scale for carbon and nitrogen.",
                                     min(mm$n_soils), max(mm$n_soils)),
                  theme = theme_ms() + theme(plot.title = element_text(face = "bold", size = 9, margin = margin(l = 9, b = 2)), plot.subtitle = element_text(size = 8, colour = QUIET, margin = margin(l = 9, b = 4)),
                                             plot.title.position = "plot"))) +
  labs(tag = "c") + theme(plot.tag = element_text(face = "bold", size = 10), plot.tag.position = c(0.004, 0.985), plot.tag.location = "panel")

# ---- d: all NeoSpectra scans under the benchtop model (formerly a table) ----
tf <- fread(file.path(AGG, "neospectra_transfer.csv"))
tf[, pl := factor(PROP_LAB[prop], levels = rev(PROP_LAB))]
PARTS <- c("Flagged by Q", "Flagged by T² only", "Accepted by both checks")
bars <- rbind(tf[, .(pl, part = PARTS[1], v = flag_q)], tf[, .(pl, part = PARTS[2], v = flag_q_t2 - flag_q)],
              tf[, .(pl, part = PARTS[3], v = 1 - flag_q_t2)])
bars[, part := factor(part, levels = rev(PARTS))]
f2 <- function(x) gsub("-", "−", ifelse(abs(x) >= 9.995, sprintf("%.1f", x), sprintf("%.2f", x)))
XC <- c(1.08, 1.24, 1.40, 1.56)
cols_d <- rbind(tf[, .(pl, x = XC[1], v = f2(R2_all))], tf[, .(pl, x = XC[2], v = f2(R2_in_q))],
                tf[, .(pl, x = XC[3], v = f2(R2_in_both))], tf[, .(pl, x = XC[4], v = sprintf("%.2f", cor2_all))])
hdr_d <- data.table(x = XC, lab = c("R², all\nscans", "R², accepted\nby Q", "R², accepted\nby both", "r², all\nscans"))
pd <- ggplot(bars, aes(v, pl, fill = part)) +
  geom_col(width = 0.66, colour = "white", linewidth = 0.3) +
  geom_text(data = bars[v >= 0.06], aes(label = scales::percent(v, accuracy = 1)),
            position = position_stack(vjust = 0.5), size = 2.1, colour = "white") +
  geom_text(data = cols_d, aes(x = x, y = pl, label = v), inherit.aes = FALSE, hjust = 0.5, size = 2.3,
            colour = rep(c(RED, RED, RED, INK), each = nrow(tf))) +
  geom_text(data = hdr_d, aes(x = x, y = 4.5, label = lab), inherit.aes = FALSE, hjust = 0.5, vjust = 0, size = 2.1,
            colour = QUIET, lineheight = 0.9) +
  scale_fill_manual(values = c(`Flagged by Q` = RED, `Flagged by T² only` = "#e79a95", `Accepted by both checks` = GREEN),
                    breaks = PARTS, name = NULL) +
  scale_x_continuous(limits = c(0, 1.64), breaks = seq(0, 1, 0.25), labels = scales::percent, expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = c(0.5, 1.5))) + coord_cartesian(clip = "off") +
  labs(x = "Share of NeoSpectra scans", y = NULL, tag = "d",
       title = "Most handheld scans are flagged, and the scans both checks accept are still predicted badly",
       subtitle = "All 8,047–8,067 NeoSpectra scans (2,096–2,106 soils), benchtop 1350–2500 nm PCA-VAE, original units. Bars: share of scans flagged\nby the Q-statistic, flagged only by Hotelling T², and accepted by both (99th-percentile limits). Right: accuracy on all and on accepted scans.") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, lineheight = 0.95),
                     legend.position = "bottom", legend.justification = "left",
                     legend.key.size = unit(3, "mm"), legend.margin = margin(t = -2))
p <- ((pa | pb) + plot_layout(widths = c(1, 1.75))) / pc / pd + plot_layout(heights = c(0.9, 1.45, 0.62))
save_fig(p, "Fig_neospectra", 190, 245)
