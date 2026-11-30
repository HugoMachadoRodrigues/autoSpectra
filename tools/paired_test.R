# Paired comparison of two models scored on the same cross-validation folds.
#
# The training sets of the folds overlap, so the fold differences are not
# independent. Nadeau & Bengio (2003, doi:10.1023/A:1024068626366) correct the
# variance of the mean difference by (1/k + n_test/n_train), with k - 1 degrees
# of freedom. p-values are adjusted with Benjamini-Hochberg within each family
# of tests; a non-significant result is "no detectable difference", which is
# not evidence that the models are equivalent.

NO_DIFF <- "no detectable difference"

# a, b: fold metrics of the two models; n: fold sizes. Two-sided p-value.
corrected_t_test <- function(a, b, n) {
  if (length(a) < 2 || length(a) != length(b) || length(a) != length(n)) return(NA_real_)
  d <- a - b; k <- length(d)
  if (anyNA(d) || stats::var(d) == 0) return(NA_real_)
  n_te <- mean(n); n_tr <- sum(n) - n_te
  t <- mean(d) / sqrt((1 / k + n_te / n_tr) * stats::var(d))
  2 * stats::pt(-abs(t), df = k - 1)
}

# d: fold-size-weighted difference, which sets the direction.
verdict_of <- function(p, d, alpha = 0.05)
  ifelse(is.finite(p) & p < alpha, ifelse(d > 0, "better", "worse"), NO_DIFF)
