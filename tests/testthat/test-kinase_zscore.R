windows <- c("AAAAAAASAAAAAAA", "CCCCCCCTCCCCCCC", "DDDDDDDYDDDDDDD", "EEEEEEESEEEEEEE", "_______SGGGGGGG")

make_phospho_se <- function(sequences = c("AAAAAAAsAAAAAAA", "CCCCCCCtCCCCCCC", "DDDDDDDyDDDDDDD",
                                          "EEEEEEEsEEEEEEE", "_______sGGGGGGG", "HHHHHHHsHHHHHHH"),
                            values = c(2, 1, -1, 0.5, -2, NA)) {
  SummarizedExperiment::SummarizedExperiment(
    assays = list(matrix(0, length(values), 2)),
    rowData = data.frame(SequenceWindow = sequences, A_vs_B_diff = values),
    metadata = list(exp_type = "phospho")
  )
}

write_gmt <- function(...) {
  file <- tempfile(fileext = ".gmt")
  writeLines(vapply(list(...), paste, character(1), collapse = "\t"), file)
  file
}
up <- function(i) paste0(windows[i], "-p;u")
down <- function(i) paste0(windows[i], "-p;d")

labelled <- function(p) {
  is_text <- vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"), logical(1))
  sort(p$layers[[which(is_text)]]$data$kinase)
}

test_that("run_kinase_zscore calculates the z-score of each kinase", {
  gmt <- write_gmt(c("KINASE-X_AKT1", "n=3", up(1:3)), c("KINASE-X_CDK1", "n=2", up(4:5)), c("KINASE-X_ATM", "n=1", up(1)))
  expect_message(result <- run_kinase_zscore(make_phospho_se(), "A_vs_B_diff", gmt, minsize = 2),
                 "2 kinases.* 5 of 5 phosphosites")
  s <- sd(c(2, 1, -1, 0.5, -2))
  z <- c((2 + 1 - 1) / (s * sqrt(3)), (0.5 - 2) / (s * sqrt(2)))
  expect_equal(result$kinase, c("AKT1", "CDK1"))
  expect_equal(result$zscore, z)
  expect_equal(result$n_substrates, c(3, 2))
  expect_equal(result$mean_log2fc, c(2 / 3, -0.75))
  expect_equal(result$p.value, 2 * pnorm(-abs(z)))
  expect_equal(result$FDR, p.adjust(result$p.value, "BH"))
})

test_that("run_kinase_zscore reads PTMsigDB files", {
  gmt <- write_gmt(c("KINASE-PSP_Akt1/AKT1", "n=2", up(1), down(3)), c("PERT-PSP_EGF", "n=2", up(1:2)),
                   c("KINASE-iKiP_AKT1", "n=2", up(2), "AAAAAAAKAAAAAAA-ac;u"))
  result <- suppressMessages(run_kinase_zscore(make_phospho_se(), "A_vs_B_diff", gmt, minsize = 1))
  # a substrate that goes down when the kinase is active counts with the opposite sign
  expect_equal(result$kinase, c("Akt1/AKT1", "AKT1"))
  expect_equal(result$mean_log2fc, c(1.5, 1))
  # the same name from two sources
  gmt <- write_gmt(c("KINASE-PSP_ATM", "n=1", up(1)), c("KINASE-iKiP_ATM", "n=1", up(2)))
  result <- suppressMessages(run_kinase_zscore(make_phospho_se(), "A_vs_B_diff", gmt, minsize = 1))
  expect_equal(result$kinase, c("KINASE-PSP_ATM", "KINASE-iKiP_ATM"))
})

test_that("run_kinase_zscore averages sites with the same sequence window", {
  se <- make_phospho_se(c("AAAAAAAsAAAAAAA", "AAAAAAAsAAAAAAA", "CCCCCCCtCCCCCCC"), c(1, 3, 0))
  result <- suppressMessages(run_kinase_zscore(se, "A_vs_B_diff", write_gmt(c("KINASE-X_AKT1", "", up(1:2))), minsize = 2))
  expect_equal(result$n_substrates, 2)
  expect_equal(result$zscore, 2 / (sd(c(2, 0)) * sqrt(2)))
})

test_that("run_kinase_zscore explains unusable input", {
  gmt <- write_gmt(c("KINASE-X_AKT1", "", up(1:3)))
  se <- make_phospho_se()
  expect_error(run_kinase_zscore(se, "A_vs_C_diff", gmt), "A_vs_C_diff")
  expect_error(run_kinase_zscore(se, "A_vs_B_diff", gmt, minsize = 4), "at least 4 substrates")
  expect_error(run_kinase_zscore(se, "A_vs_B_diff", write_gmt(c("KINASE-X_AKT1", "", "P31749;S473-p;u"))), "sequence windows")
  S4Vectors::metadata(se)$exp_type <- NULL
  expect_error(run_kinase_zscore(se, "A_vs_B_diff", gmt), "phosphorylation dataset")
})

test_that("plot_kinase_zscore labels kinases like the other kinase plots", {
  result <- data.frame(kinase = c("AKT1", "CDK1", "ATM", "SRC"), zscore = c(5, 3, 1, -4), n_substrates = 5,
                       mean_log2fc = c(1, 0.5, 0.1, -1), p.value = c(0, 0.001, 0.3, 0.0001), FDR = c(0, 0.002, 0.3, 0.0002))
  expect_equal(labelled(plot_kinase_zscore(result)), c("AKT1", "CDK1", "SRC"))
  expect_equal(labelled(plot_kinase_zscore(result, n_labels = 1)), c("AKT1", "SRC"))
  expect_equal(labelled(plot_kinase_zscore(result, zscore = 3.5)), c("AKT1", "SRC"))
  expect_warning(p <- plot_kinase_zscore(result, labels = c("ATM", "XYZ"), title = "Test"), "XYZ")
  expect_equal(labelled(p), "ATM")
  expect_equal(p$labels$title, "Test")
  expect_true(all(is.finite(ggplot2::ggplot_build(p)$data[[1]]$y)))
  expect_error(plot_kinase_zscore(result[, 1:2]), "mean_log2fc")
})
