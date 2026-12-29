# 60 features in 3 replicates per condition; the first feature is higher in the first condition
make_test_se <- function(conditions) {
  set.seed(1)
  n <- 60
  expdesign <- data.frame(condition = rep(conditions, each = 3), replicate = rep(1:3, length(conditions)))
  expdesign$sample_name <- expdesign$label <- paste(expdesign$condition, expdesign$replicate, sep = "_")
  values <- matrix(rnorm(n * nrow(expdesign), mean = 20, sd = 0.3), nrow = n)
  values[1, 1:3] <- values[1, 1:3] + 5
  row_data <- data.frame(name = paste0("GENE", seq_len(n)), ID = paste0("P", seq_len(n)))
  dimnames(values) <- list(row_data$ID, expdesign$sample_name)
  SummarizedExperiment::SummarizedExperiment(
    assays = list(values),
    rowData = S4Vectors::DataFrame(row_data, row.names = row_data$ID),
    colData = S4Vectors::DataFrame(expdesign, row.names = expdesign$sample_name)
  )
}

test_that("test_limma compares each condition with all others", {
  for (conditions in list(c("A", "B"), c("A", "B", "C"), c("A", "B", "C", "D"))) {
    se <- make_test_se(conditions)
    result <- suppressMessages(test_limma(se, type = "others"))

    expect_equal(rowData(result)$ID, rowData(se)$ID)
    for (condition in conditions) {
      own <- colData(se)$condition == condition
      expected <- rowMeans(assay(se)[, own]) - rowMeans(assay(se)[, !own])
      columns <- paste0(condition, "_vs_others_", c("diff", "CI.L", "CI.R", "p.val", "p.adj"))
      expect_true(all(columns %in% colnames(rowData(result))))
      expect_equal(rowData(result)[[columns[1]]], unname(expected))
      expect_false(anyNA(as.data.frame(rowData(result))[columns]))
    }
    expect_true(rowData(add_rejections(result))$A_vs_others_significant[1])
  }
})
