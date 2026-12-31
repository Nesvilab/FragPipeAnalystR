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
mea <- data.frame(ES = 0.1, NES = score, `p-value` = adj_p / 2, FDR = adj_p, `Subs fraction` = "4/20",
                  `Leading substrates` = "AAAAAAAsAAAAAAA;CCCCCCCtCCCCCCC", check.names = FALSE)

test_that("visualize_kinome detects the results of the kinase-library Python package", {
  files <- list(
    differential = write_result(differential),
    differential = write_result(differential, sep = ","),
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

test_that("visualize_kinome reads the Fisher enrichment results of the website", {
  # as downloaded: an empty first column, a subscript 2 in the score column and rounded values
  file <- tempfile(fileext = ".tsv")
  writeLines(enc2utf8(c(
    paste("", "Kinase", "Gene Name", "Kinase Family", "Upregulated Sites (predicted/total)",
          "Downregulated Sites (predicted/total)", "Unregulated Sites (predicted/total)", "Regulated Direction",
          "Log\u2082(Frequency Factor)", "Nominal p-value", "Adjusted p-value", sep = "\t"),
    "\tERK2\tMAPK1\tCMGC\t138 / 1404\t85 / 1825\t2659 / 32456\t+\t0.2627\t0.0183\t0.09036",
    "\tRSK1\tRPS6KA1\tAGC\t51 / 1404\t27 / 1825\t515 / 32456\t+\t1.195\t2.18e-7\t0.00003389",
    "\tTSSK2\tTSSK2\tCAMK\t109 / 1404\t189 / 1825\t2005 / 32456\t-\t-0.7454\t2.852e-11\t8.87e-9"
  )), file, useBytes = TRUE)
  result <- read_kinome_result(file)
  expect_equal(result$format, "fisher")
  expect_equal(result$data$kinase, c("ERK2", "RSK1", "TSSK2"))
  expect_equal(result$data$score, c(0.2627, 1.195, -0.7454))
  expect_equal(result$data$neg_log10_p, -log10(c(0.09036, 0.00003389, 8.87e-9)))
  expect_equal(labelled(visualize_kinome(file)), c("RSK1", "TSSK2"))
})

test_that("visualize_kinome reads the motif enrichment results of the website", {
  file <- tempfile(fileext = ".tsv")
  writeLines(c(
    paste("", "Kinase", "Gene Name", "Kinase Family", "Enrichment Score", "Normalized Enrichment Score",
          "P-Value", "False Discovery Rate", "Subs Fraction", sep = "\t"),
    "\tAAK1\tAAK1\tOther\t0.1886\t1.0106\t0.325\t0.441\t441/2316",
    "\tRSK1\tRPS6KA1\tAGC\t0.3371\t1.6661\t0.001\t0.0001\t213/593",
    "\tCK2A2\tCSNK2A2\tOther\t-0.3233\t-1.6687\t0.001\t0.0001\t1220/3995"
  ), file)
  result <- read_kinome_result(file)
  expect_equal(result$format, "website_mea")
  expect_equal(result$data$kinase, c("AAK1", "RSK1", "CK2A2"))
  expect_equal(result$data$score, c(1.0106, 1.6661, -1.6687))
  expect_equal(result$data$neg_log10_p, -log10(c(0.441, 0.0001, 0.0001)))
  p <- visualize_kinome(file)
  expect_equal(labelled(p), c("CK2A2", "RSK1"))
  expect_equal(p$labels$y, "-log10(FDR)")
})

test_that("visualize_kinome accepts spaces and capitals in column names", {
  colnames(differential) <- c("A", "B", "Direction", "Most Sig Log2 Freq Factor", "P", "Most Sig Fisher Adj Pval")
  result <- read_kinome_result(write_result(differential, first_col = "Gene Name"))
  expect_equal(result$format, "differential")
  expect_equal(result$data$kinase, kinases[1:4])
})

test_that("visualize_kinome labels at most n_labels kinases per direction, most significant first", {
  differential$most_sig_log2_freq_factor <- c(2, 3, 4, -2, -3)
  differential$most_sig_fisher_adj_pval <- c(0.001, 0.01, 0.0001, 0.01, 0.001)
  file <- write_result(differential)
  expect_equal(labelled(visualize_kinome(file)), sort(kinases))
  expect_equal(labelled(visualize_kinome(file, n_labels = 1)), c("ATM", "PKACA"))
})

test_that("visualize_kinome draws p-values of zero at the smallest p-value above zero", {
  differential$most_sig_fisher_adj_pval[1] <- 0
  expect_equal(read_kinome_result(write_result(differential))$data$neg_log10_p[1], 4)
})

test_that("visualize_kinome reports unknown kinases and unrecognized files", {
  file <- write_result(differential)
  expect_warning(p <- visualize_kinome(file, labels = c("AKT1", "MAPK1")), "MAPK1")
  expect_equal(labelled(p), "AKT1")
  expect_error(visualize_kinome(write_result(data.frame(x = 1:5))), "Columns found: V1, x")
})
