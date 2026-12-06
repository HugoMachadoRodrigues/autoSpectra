# Summarise the ablation jsons: fold-size weighted R2 for each network kind,
# and corrected resampled t-tests (Nadeau & Bengio 2003) on paired fold R2.
suppressMessages(library(data.table))
OUT <- commandArgs(TRUE)[1]
ttest <- function(d, nte, ntr, k = length(d)) {
  v <- var(d) * (1 / k + mean(nte) / mean(ntr)); t <- mean(d) / sqrt(v)
  2 * pt(-abs(t), k - 1) }
rows <- lapply(list.files(OUT, "\\.json$", full.names = TRUE), function(f) {
  j <- jsonlite::fromJSON(f, simplifyVector = FALSE)
  pf <- rbindlist(lapply(j$per_fold, function(r) data.table(
    fold = r$fold, n = r$n_test,
    VAE1 = r$VAE_single$R2, VAE5 = r$VAE_ens5$R2, MLP1 = r$MLP_single$R2, MLP5 = r$MLP_ens5$R2,
    VAE1_rmse = r$VAE_single$RMSE, VAE5_rmse = r$VAE_ens5$RMSE,
    MLP1_rmse = r$MLP_single$RMSE, MLP5_rmse = r$MLP_ens5$RMSE)))
  N <- sum(pf$n); ntr <- N - pf$n; w <- pf$n / N
  wm <- function(x) sum(w * x)
  data.table(sensor = j$sensor, prop = j$prop, scale = j$scale, folds = nrow(pf),
    VAE1 = wm(pf$VAE1), VAE5 = wm(pf$VAE5), MLP1 = wm(pf$MLP1), MLP5 = wm(pf$MLP5),
    d_MLP5_VAE5 = wm(pf$MLP5 - pf$VAE5), p_MLP5_VAE5 = ttest(pf$MLP5 - pf$VAE5, pf$n, ntr),
    d_ens_VAE = wm(pf$VAE5 - pf$VAE1), p_ens_VAE = ttest(pf$VAE5 - pf$VAE1, pf$n, ntr),
    d_ens_MLP = wm(pf$MLP5 - pf$MLP1), p_ens_MLP = ttest(pf$MLP5 - pf$MLP1, pf$n, ntr),
    MLP5_wins = sum(pf$MLP5 > pf$VAE5))
})
tab <- rbindlist(rows)
ps <- grep("^p_", names(tab), value = TRUE)
for (p in ps) tab[, (p) := p.adjust(get(p), "BH")]
print(tab, digits = 4)
fwrite(tab, file.path(OUT, "ablation_summary.csv"))
