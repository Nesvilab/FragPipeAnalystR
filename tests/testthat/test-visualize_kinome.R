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

# Results as written by the kinase-library Python package (pandas to_csv). The first column holds the
# kinases and has no name, except in MEA results.
kinases <- c("AKT1", "CDK1", "PKACA", "CK2A1", "ATM")
write_result <- function(data, first_col = "", sep = "\t") {
  file <- tempfile()
  writeLines(paste(c(first_col, colnames(data)), collapse = sep), file)
  write.table(cbind(kinases, data), file, sep = sep, quote = FALSE, row.names = FALSE,
              col.names = FALSE, append = TRUE, na = "")
  file
}
score <- c(1.5, -2, 3, 0.5, NA)
adj_p <- c(0.04, 0.0001, 0.2, 0.01, NA)
differential <- data.frame(log2_freq_factor_upreg = 9, fisher_adj_pval_upreg = 1, most_sig_direction = "+",
                           most_sig_log2_freq_factor = score, most_sig_fisher_pval = adj_p / 2,
                           most_sig_fisher_adj_pval = adj_p)
binary <- data.frame(fg_counts = 5, log2_freq_factor = score, fisher_pval = adj_p / 2, fisher_adj_pval = adj_p)
mea <- data.frame(ES = 0.1, NES = score, `p-value` = adj_p / 2, FDR = adj_p, `Subs fraction` = "4/20",
                  `Leading substrates` = "AAAAAAAsAAAAAAA;CCCCCCCtCCCCCCC", check.names = FALSE)

test_that("visualize_kinome detects the results of the kinase-library Python package", {
  files <- list(
    differential = write_result(differential),
    differential = write_result(differential, sep = ","),
    binary = write_result(binary),
    mea = write_result(mea, first_col = "Kinase"),
    mea = write_result(mea, first_col = "Kinase", sep = ",")
  )
  for (i in seq_along(files)) {
    result <- read_kinome_result(files[[i]])
    expect_equal(result$format, names(files)[i])
    expect_equal(result$data$kinase, kinases[1:4]) # ATM was not tested
    expect_equal(result$data$score, score[1:4])
    expect_equal(result$data$neg_log10_p, -log10(adj_p[1:4]))
    p <- visualize_kinome(files[[i]])
    expect_equal(labelled(p), c("AKT1", "CDK1", "CK2A1")) # no score threshold by default
    expect_equal(labelled(visualize_kinome(files[[i]], log2fc = 1)), c("AKT1", "CDK1"))
    expect_no_error(ggplot2::ggplot_build(p))
  }
  expect_equal(visualize_kinome(files$mea)$labels$y, "-log10(FDR)")
})

test_that("visualize_kinome accepts spaces and capitals in column names", {
  colnames(differential) <- c("A", "B", "Direction", "Most Sig Log2 Freq Factor", "P", "Most Sig Fisher Adj Pval")
  result <- read_kinome_result(write_result(differential, first_col = "Gene Name"))
  expect_equal(result$format, "differential")
  expect_equal(result$data$kinase, kinases[1:4])
})

test_that("visualize_kinome labels at most n_labels kinases per direction, most significant first", {
  binary$log2_freq_factor <- c(2, 3, 4, -2, -3)
  binary$fisher_adj_pval <- c(0.001, 0.01, 0.0001, 0.01, 0.001)
  file <- write_result(binary)
  expect_equal(labelled(visualize_kinome(file)), sort(kinases))
  expect_equal(labelled(visualize_kinome(file, n_labels = 1)), c("ATM", "PKACA"))
})

test_that("visualize_kinome draws p-values of zero at the smallest p-value above zero", {
  binary$fisher_adj_pval[1] <- 0
  expect_equal(read_kinome_result(write_result(binary))$data$neg_log10_p[1], 4)
})

test_that("visualize_kinome reports unknown kinases and unrecognized files", {
  file <- write_result(binary)
  expect_warning(p <- visualize_kinome(file, labels = c("AKT1", "MAPK1")), "MAPK1")
  expect_equal(labelled(p), "AKT1")
  expect_error(visualize_kinome(write_result(data.frame(x = 1:5))), "Columns found: V1, x")
})
