test_that("LODO folds keep every spectrum of the test dataset out of the PCA", {
  lib_groups   <- c("a1", "a2", "a3", "b1", "b2", "c1")
  lib_datasets <- c("A",  "A",  "A",  "B",  "B",  "C")
  # Test fold: the labelled samples of dataset A (a3 has no label for this
  # property, so it is not in the fold, but it is still dataset A)
  keep <- autoSpectra:::.pca_library_rows(lib_groups, c("a1", "a2"),
                                          lib_datasets, c("A", "A"))
  expect_equal(lib_groups[keep], c("b1", "b2", "c1"))
})

test_that("random folds drop only the test samples from the PCA library", {
  lib_groups <- c("a1", "a2", "a3", "b1")
  keep <- autoSpectra:::.pca_library_rows(lib_groups, c("a1", "b1"))
  expect_equal(lib_groups[keep], c("a2", "a3"))
})
