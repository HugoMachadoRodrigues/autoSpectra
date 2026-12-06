source("tools/figures/theme.R")
lo <- fread(file.path(AGG, "lodo_metrics.csv"))[family %in% c("OSSL_VisNIR_Cubist", "OSSL_VisNIR_PCAVAE", "OSSL_MIR_Cubist", "OSSL_MIR_PCAVAE")]
lo[, model := fifelse(grepl("Cubist", family), "Cubist", "PCA-VAE")]
cv <- fread(file.path(AGG, "cv10_cubist_pcavae.csv"))[type %in% c("visnir_ossl", "mir_ossl")]
cv <- melt(cv[, .(sensor = fifelse(type == "mir_ossl", "MIR", "VisNIR"), prop = property, Cubist = cubist_R2, `PCA-VAE` = pcavae_R2)],
           id.vars = c("sensor", "prop"), variable.name = "model", value.name = "cv")
d <- merge(lo[, .(sensor, prop, model, lodo = R2, folds)], cv, by = c("sensor", "prop", "model"))
d[, sensor := factor(sensor, levels = c("VisNIR", "MIR"))]
floor_y <- -1
d[, lodo_c := pmax(lodo, floor_y)][, clipped := lodo < floor_y]
nprop <- d[, .(n = uniqueN(prop)), by = sensor]
pa <- ggplot(d, aes(cv, lodo_c)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0, fill = "#f6f5f1") +
  geom_abline(slope = 1, intercept = 0, colour = GREY, linetype = "22", linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = GREY, linewidth = 0.3) +
  geom_line(aes(group = prop), colour = "#cfcdc5", linewidth = 0.3) +
  geom_point(aes(colour = model, shape = clipped), size = 1.4, alpha = 0.9) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 6), guide = "none") +
  scale_colour_manual(values = c(Cubist = ORANGE, `PCA-VAE` = BLUE), name = NULL) +
  facet_wrap(~sensor, labeller = labeller(sensor = function(s) paste0(s, " (", nprop$n[match(s, nprop$sensor)], " properties)"))) +
  scale_x_continuous(limits = c(min(0.3, floor(10 * min(d$cv)) / 10), 1), breaks = seq(0, 1, 0.2)) + scale_y_continuous(limits = c(floor_y, 1), breaks = seq(-1, 1, 0.5)) +
  annotate("text", x = min(0.3, floor(10 * min(d$cv)) / 10) + 0.01, y = 0.97, label = "1:1", hjust = 0, size = 2.3, colour = QUIET) +
  labs(x = "R², random 10-fold CV", y = "R², leave-one-dataset-out", tag = "a",
       title = "Every property loses accuracy on a dataset the model has not seen",
       subtitle = "Leave-one-dataset-out: train on all contributing datasets but one, predict the one left out. Each line joins the two models\nfor one property. Shaded: worse than predicting the mean. Triangles: R² below −1, drawn at −1.") +
  coord_cartesian(clip = "off") + theme_ms() + theme(legend.position = c(0.01, 0.03), legend.justification = c(0, 0), legend.background = element_rect(fill = PAPER, colour = NA), legend.direction = "horizontal")
w <- dcast(d, sensor + prop + folds ~ model, value.var = c("cv", "lodo"))
w[, dcv := `cv_PCA-VAE` - cv_Cubist][, dlo := `lodo_PCA-VAE` - lodo_Cubist]
lim <- 0.6; xr <- c(min(-0.01, min(w$dcv) - 0.005), max(0.16, max(w$dcv) + 0.01))
w[, dlo_c := pmax(pmin(dlo, lim), -lim)][, clip := fifelse(dlo > lim, "up", fifelse(dlo < -lim, "down", "no"))]
q <- w[, .(n = .N), by = .(up = dlo > 0, right = dcv > 0)]
qn <- function(u, r) { v <- q[up == u & right == r, n]; if (length(v)) v else 0L }
pb <- ggplot(w, aes(dcv, dlo_c)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 0, fill = "#fbefee") +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = "#eef3fb") +
  geom_hline(yintercept = 0, colour = GREY, linewidth = 0.3) + geom_vline(xintercept = 0, colour = GREY, linewidth = 0.3) +
  geom_point(aes(colour = sensor, shape = clip), size = 1.6, alpha = 0.9) +
  scale_shape_manual(values = c(no = 16, up = 2, down = 6), guide = "none") +
  ggrepel::geom_text_repel(data = w[abs(dlo) > 0.25 | dcv > 0.1], aes(label = prop), size = 2, colour = QUIET,
                           segment.colour = "#cfcdc5", segment.size = 0.2, min.segment.length = 0, seed = 1, max.overlaps = 30) +
  annotate("text", x = xr[2] - 0.005, y = 0.57, label = sprintf("PCA-VAE ahead in both\n%d properties", qn(TRUE, TRUE)), hjust = 1, vjust = 1, size = 2.3, colour = BLUE, fontface = "bold", lineheight = 0.9) +
  annotate("text", x = xr[2] - 0.005, y = -0.57, label = sprintf("PCA-VAE ahead only under random CV\n%d properties", qn(FALSE, TRUE)), hjust = 1, vjust = 0, size = 2.3, colour = RED, fontface = "bold", lineheight = 0.9) +
  scale_colour_manual(values = c(VisNIR = "#7a52c7", MIR = "#2a9d8f"), name = NULL) +
  scale_x_continuous(limits = xr, breaks = seq(-0.05, 0.3, 0.05), labels = function(x) sprintf("%+.2f", x)) +
  scale_y_continuous(limits = c(-lim, lim), breaks = seq(-0.6, 0.6, 0.3), labels = function(x) sprintf("%+.1f", x)) +
  labs(x = "ΔR², random 10-fold CV", y = "ΔR², leave-one-dataset-out", tag = "b",
       title = "The PCA-VAE's advantage under random CV often disappears on an unseen dataset",
       subtitle = "Each dot is one property: ΔR² = PCA-VAE minus Cubist, under random CV (x) and leave-one-dataset-out (y).\nTriangles: beyond ±0.6, drawn at the edge.") +
  theme_ms() + theme(legend.position = c(0.01, 0.99), legend.justification = c(0, 1), legend.direction = "horizontal")
p <- pa / pb + plot_layout(heights = c(1, 1.1))
save_fig(p, "Fig_transfer", 190, 175)
cat(sprintf("quadrants: both %d, cv-only %d, lodo-only %d, neither %d; total %d\n", qn(TRUE,TRUE), qn(FALSE,TRUE), qn(TRUE,FALSE), qn(FALSE,FALSE), nrow(w)))
fwrite(w, file.path(AGG, "transfer_delta.csv"))
