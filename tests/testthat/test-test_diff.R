# 60 features in 3 replicates per condition; the first feature is higher in the first condition
make_test_se <- function(conditions, row_labels = c("ID", "name")) {
  row_labels <- match.arg(row_labels)
  set.seed(1)
  n <- 60
  expdesign <- data.frame(condition = rep(conditions, each = 3), replicate = rep(1:3, length(conditions)))
  expdesign$sample_name <- expdesign$label <- paste(expdesign$condition, expdesign$replicate, sep = "_")
  values <- matrix(rnorm(n * nrow(expdesign), mean = 20, sd = 0.3), nrow = n)
  values[1, 1:3] <- values[1, 1:3] + 5
  row_data <- data.frame(name = paste0("GENE", seq_len(n)), ID = paste0("P", seq_len(n)))
  dimnames(values) <- list(row_data[[row_labels]], expdesign$sample_name)
  SummarizedExperiment::SummarizedExperiment(
    assays = list(values),
    rowData = S4Vectors::DataFrame(row_data, row.names = row_data[[row_labels]]),
    colData = S4Vectors::DataFrame(expdesign, row.names = expdesign$sample_name)
  )
}

test_that("test_diff returns results whether rows are labelled by ID or by name", {
  for (row_labels in c("ID", "name")) {
    se <- make_test_se(c("A", "B"), row_labels)
    result <- suppressMessages(test_diff(se, type = "manual", test = "A_vs_B"))
    expected <- rowMeans(assay(se)[, 1:3]) - rowMeans(assay(se)[, 4:6])

    expect_equal(rownames(result), rownames(se), info = row_labels)
    expect_equal(rowData(result)$ID, rowData(se)$ID, info = row_labels)
    expect_equal(rowData(result)$A_vs_B_diff, unname(expected), info = row_labels)
    expect_false(anyNA(rowData(result)$A_vs_B_p.val), info = row_labels)
    expect_true(rowData(add_rejections(result))$significant[1], info = row_labels)
  }
})

test_that("test_diff adds the columns of every contrast", {
  se <- make_test_se(c("A", "B", "C"))
  result <- suppressMessages(test_diff(se, type = "all"))
  for (contrast in c("A_vs_B", "A_vs_C", "B_vs_C")) {
    columns <- paste0(contrast, "_", c("diff", "CI.L", "CI.R", "p.val", "p.adj"))
    expect_true(all(columns %in% colnames(rowData(result))))
    expect_false(anyNA(as.data.frame(rowData(result))[columns]))
  }
})
