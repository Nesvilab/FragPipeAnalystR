make_mds_se <- function() {
  set.seed(1)
  mat <- matrix(rnorm(200 * 6, mean = 20), nrow = 200,
                dimnames = list(paste0("P", 1:200), paste0("s", 1:6)))
  mat[1:50, 4:6] <- mat[1:50, 4:6] + 5
  mat[200, 1] <- NA
  SummarizedExperiment::SummarizedExperiment(
    assays = list(mat),
    colData = S4Vectors::DataFrame(
      sample_name = colnames(mat), condition = rep(c("A", "B"), each = 3),
      replicate = rep(1:3, 2), row.names = colnames(mat)
    ),
    metadata = list(exp = "LFQ")
  )
}

test_that("plot_mds is exported", {
  expect_true("plot_mds" %in% getNamespaceExports("FragPipeAnalystR"))
})

test_that("plot_mds coordinates reproduce the sample distances and separate the conditions", {
  se <- make_mds_se()
  res <- plot_mds(se, n = 0, plot = FALSE)
  expect_equal(colnames(res), c("sample", "MDS1", "MDS2", "condition", "replicate"))
  expect_equal(res$sample, colnames(se))
  expect_true(max(res$MDS1[1:3]) < min(res$MDS1[4:6]) || min(res$MDS1[1:3]) > max(res$MDS1[4:6]))

  # classical MDS on euclidean distances is PCA, up to the sign of each axis
  mat <- SummarizedExperiment::assay(se)[-200, ]
  pca <- prcomp(t(mat))$x
  expect_equal(abs(res$MDS1), abs(unname(pca[, 1])), tolerance = 1e-6)
  expect_equal(abs(res$MDS2), abs(unname(pca[, 2])), tolerance = 1e-6)
})

test_that("plot_mds draws static and interactive plots for each distance", {
  se <- make_mds_se()
  for (d in c("euclidean", "correlation", "manhattan")) {
    p <- plot_mds(se, dist_method = d, n = 100, label = TRUE)
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }
  expect_s3_class(plot_mds(se, n = 100, interactive = TRUE), "plotly")
})

test_that("plot_mds rejects unknown columns and dimensions", {
  se <- make_mds_se()
  expect_error(plot_mds(se, indicate = "batch"), "not present")
  expect_error(plot_mds(se, x = 7), "not valid")
})
