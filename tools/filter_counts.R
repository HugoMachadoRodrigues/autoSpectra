# Laboratory values dropped by the physical-range filter, per sensor and
# property. Aggregates only.
#
# Usage: OUT=<dir> Rscript tools/filter_counts.R
suppressMessages(pkgload::load_all(".", quiet = TRUE)); library(data.table)
OUT <- Sys.getenv("OUT"); rows <- list()
for (s in c("visnir", "mir")) {
  jd <- ossl_prepare(s, properties = ossl_l1_properties)
  for (p in ossl_l1_properties) { if (is.null(jd[[p]])) next
    raw <- suppressWarnings(as.numeric(jd[[p]])); y <- apply_target_transform(raw, p)
    rows[[length(rows) + 1]] <- data.table(sensor = s, prop = p, n_finite = sum(is.finite(raw)), n_kept = sum(is.finite(y)),
      n_removed = sum(is.finite(raw)) - sum(is.finite(y)), range_lo = .physical_range(p)[1], range_hi = .physical_range(p)[2]) }
}
r <- rbindlist(rows)[n_finite > 0]; fwrite(r, file.path(OUT, "filter_counts.csv"))
print(r[n_removed > 0]); cat("total removed:", sum(r$n_removed), "of", sum(r$n_finite), "\n")
