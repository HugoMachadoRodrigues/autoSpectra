# Spectral windows: R2 of the PCA-VAE trained on a window minus the full-range
# model, random 10-fold CV; verdicts of tools/window_cv_table.R (corrected
# resampled t-test, Benjamini-Hochberg).
source("tools/figures/theme.R")
w <- fread(file.path(AGG, "window_cv10_bh.csv"))
WIN <- c(OSSL_VisNIR_PCAVAE_800 = "VisNIR 800–2500 nm\nbenchtop FT-NIR range", OSSL_VisNIR_PCAVAE_1000 = "VisNIR 1000–2500 nm",
         OSSL_VisNIR_PCAVAE_1350 = "VisNIR 1350–2500 nm\nhandheld range", OSSL_MIR_PCAVAE_700_3800 = "MIR 700–3800 cm⁻¹")
w[, win := factor(WIN[window], levels = rev(WIN))][, yi := as.integer(win)]
w[, verdict := factor(verdict, levels = c("better", "tie", "worse"),
                      labels = c("Window better", "No significant difference", "Window worse"))]
cnt <- w[, .(n = .N, wo = sum(verdict == "Window worse"), be = sum(verdict == "Window better"), med = median(diff)), by = .(win, yi)]
cnt[, txt := sprintf("%s\n%d worse, %d better, of %d", win, wo, be, n)]
set.seed(4); w[, yj := yi + runif(.N, -0.18, 0.18)]
lab <- w[diff < -0.05][, txt := pname(prop)]
pa <- ggplot(w, aes(diff, yi)) +
  geom_vline(xintercept = 0, colour = GREY, linewidth = 0.4) +
  geom_segment(data = cnt, aes(x = med, xend = med, y = yi - 0.3, yend = yi + 0.3), colour = INK, linewidth = 0.5) +
  geom_point(aes(y = yj, colour = verdict), size = 1.4, alpha = 0.9) +
  ggrepel::geom_text_repel(data = lab, aes(y = yj, label = txt), size = 2.1, colour = QUIET, nudge_y = 0.38, direction = "x",
                           segment.colour = GREY, segment.size = 0.2, min.segment.length = 0, seed = 4) +
  scale_colour_manual(values = c(BLUE, "#b9b7ae", RED), name = NULL) +
  scale_y_continuous(breaks = cnt$yi, labels = cnt$txt, expand = expansion(add = 0.55)) +
  scale_x_continuous(breaks = seq(-0.1, 0.02, 0.02), labels = function(x) sprintf("%+.2f", x)) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2, alpha = 1))) +
  labs(x = expression(R^2~"(window)" - R^2~"(full range)"), y = NULL,
       title = "Cutting the VisNIR range costs accuracy; cutting the MIR range does not",
       subtitle = "PCA-VAE trained on the window minus the same model trained on the full range, same 10 folds. Each dot is one property;\nvertical bar = median. Colour: paired test across folds (corrected resampled t-test, Benjamini–Hochberg, 5%).") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7.5, lineheight = 1),
                     legend.position = "bottom", legend.justification = "left")

# (b) Two skewed properties, fold by fold (Fig. 5b): R2 in original units
# of every fold; bar = mean; right: fold-size-weighted R2 on the log1p scale.
fm <- fread("tools/paper_metrics/fold_metrics.csv")[level == "fold" & property %in% c("s.tot", "na.ext") &
        family %in% c("OSSL_VisNIR_PCAVAE", "OSSL_VisNIR_PCAVAE_800", "OSSL_VisNIR_PCAVAE_1000", "OSSL_VisNIR_PCAVAE_1350") &
        experiment %in% c("cv10_ossl", "cv10_window")]
WB <- c(OSSL_VisNIR_PCAVAE = "400–2500 nm (full)", OSSL_VisNIR_PCAVAE_800 = "800–2500 nm",
        OSSL_VisNIR_PCAVAE_1000 = "1000–2500 nm", OSSL_VisNIR_PCAVAE_1350 = "1350–2500 nm")
fm[, win := factor(WB[family], levels = rev(WB))][, yi := as.integer(win)]
nn <- fm[scale == "original" & family == "OSSL_VisNIR_PCAVAE", .(n = sum(n_test)), by = property]
nn[, pl := sprintf("%s (n = %s)", pname(property), trimws(format(n, big.mark = ",")))]
fm <- merge(fm, nn[, .(property, pl)], by = "property")
fm[, pl := factor(pl, levels = nn[order(property != "s.tot"), pl])]
fo <- fm[scale == "original"]; lg <- fm[scale == "log1p", .(lw = sum(R2 * n_test) / sum(n_test)), by = .(pl, win, yi)]
sm <- fo[, .(m = mean(R2), s = sd(R2), worst = min(R2)), by = .(pl, win, yi)]
sm <- merge(sm, lg, by = c("pl", "win", "yi"))
XL <- 1.1; XR <- 1.95
pb <- ggplot(fo, aes(R2, yi)) +
  geom_vline(xintercept = 0, colour = GREY, linewidth = 0.4) +
  geom_point(colour = BLUE, size = 1.3, alpha = 0.55) +
  geom_segment(data = sm, aes(x = m, xend = m, y = yi - 0.3, yend = yi + 0.3), colour = INK, linewidth = 0.6) +
  geom_text(data = sm, aes(x = XL, label = sprintf("%.2f ± %.2f", m, s)), hjust = 0, size = 2.2, colour = INK) +
  geom_text(data = sm, aes(x = XR, label = sprintf("%.2f", lw)), hjust = 0, size = 2.2, colour = QUIET) +
  annotate("text", x = XL, y = 4.62, label = "mean ± SD", hjust = 0, size = 2.1, colour = QUIET) +
  annotate("text", x = XR, y = 4.62, label = "log1p", hjust = 0, size = 2.1, colour = QUIET) +
  facet_wrap(~pl, nrow = 1) +
  scale_y_continuous(breaks = 1:4, labels = rev(WB), expand = expansion(add = c(0.5, 0.75))) +
  scale_x_continuous(limits = c(-1.55, 2.3), breaks = seq(-1.5, 1, 0.5), labels = function(x) sprintf("%.1f", x)) +
  labs(x = expression(R^2~"of each fold, original units"), y = NULL,
       title = "For skewed properties the full-range model was the unstable one",
       subtitle = "VisNIR PCA-VAE, the same 10 folds for every window. Dots: one fold each; bar: mean. Numbers: mean ± SD over folds in original\nunits, and fold-size-weighted R² on the log1p scale, where no window differed detectably from the full range.") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
                     axis.text.y = element_text(colour = INK, size = 7), panel.spacing.x = unit(6, "mm"))
pa <- pa + labs(tag = "a"); pb <- pb + labs(tag = "b")
save_fig(pa / pb + plot_layout(heights = c(1.55, 1)), "Fig_windows", 190, 150)
