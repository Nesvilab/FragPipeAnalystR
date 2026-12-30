write_kinome_result <- function() {
  adj_p <- c(0.04, 0.0001, 0.2, 0.01)
  file <- tempfile(fileext = ".txt")
  write.table(
    data.frame(
      kinase = c("AKT1", "CDK1", "PKACA", "CK2A1"),
      dominant_enrichment_value_log2 = c(1.5, -2, 3, 0.5),
      dominant_adjusted_p_value_log10_abs = -log10(adj_p)
    ),
    file, sep = "\t", quote = FALSE, row.names = FALSE
  )
  file
}

# kinases that the plot labels
labelled <- function(p) {
  is_text <- vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"), logical(1))
  sort(p$layers[[which(is_text)]]$data$kinase)
}

test_that("visualize_kinome labels kinases that pass the adjusted p-value and enrichment cutoffs", {
  file <- write_kinome_result()
  expect_equal(labelled(visualize_kinome(file)), c("AKT1", "CDK1"))
  expect_equal(labelled(visualize_kinome(file, pval = 0.01)), "CDK1")
  expect_equal(labelled(visualize_kinome(file, log2fc = 0.1)), c("AKT1", "CDK1", "CK2A1"))
  expect_equal(labelled(visualize_kinome(file, legacy = TRUE)), c("AKT1", "CDK1"))
})

test_that("visualize_kinome labels only the requested kinases", {
  expect_equal(labelled(visualize_kinome(write_kinome_result(), labels = "PKACA")), "PKACA")
})
