# Spectral windows: R2 of the PCA-VAE trained on a window minus the full-range
# model, random 10-fold CV; verdicts of tools/window_cv_table.R (corrected
# resampled t-test, Benjamini-Hochberg).
source("tools/figures/theme.R")
w <- fread(file.path(AGG, "window_cv10.csv"))  # tools/window_cv_table.R
FAM <- c(`800–2500 nm` = "OSSL_VisNIR_PCAVAE_800", `1000–2500 nm` = "OSSL_VisNIR_PCAVAE_1000",
         `1350–2500 nm` = "OSSL_VisNIR_PCAVAE_1350", `700–3800 cm⁻¹` = "OSSL_MIR_PCAVAE_700_3800")
w[, `:=`(window = FAM[window], verdict = fifelse(verdict %in% c("better", "worse"), verdict, "tie"))]
WIN <- c(OSSL_VisNIR_PCAVAE_800 = "VisNIR 800–2500 nm\nbenchtop FT-NIR range", OSSL_VisNIR_PCAVAE_1000 = "VisNIR 1000–2500 nm",
         OSSL_VisNIR_PCAVAE_1350 = "VisNIR 1350–2500 nm\nhandheld range", OSSL_MIR_PCAVAE_700_3800 = "MIR 700–3800 cm⁻¹")
w[, win := factor(WIN[window], levels = rev(WIN))][, yi := as.integer(win)]
w[, verdict := factor(verdict, levels = c("better", "tie", "worse"),
                      labels = c("Window better", "No significant difference", "Window worse"))]
cnt <- w[, .(n = .N, wo = sum(verdict == "Window worse"), be = sum(verdict == "Window better"), med = median(diff)), by = .(win, yi)]
cnt[, txt := sprintf("%s\n%d worse, %d better, of %d", win, wo, be, n)]
set.seed(4); w[, yj := yi + runif(.N, -0.18, 0.18)]
lab <- w[diff < -0.04][, txt := prop]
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
       subtitle = "PCA-VAE, random 10-fold CV. Each dot is one property; vertical bar = median. Paired test across folds, Benjamini–Hochberg.") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7.5, lineheight = 1),
                     legend.position = "bottom", legend.justification = "left")
save_fig(pa, "Fig_windows", 190, 95)
