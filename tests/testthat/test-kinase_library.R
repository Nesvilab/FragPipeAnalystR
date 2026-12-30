# Phosphosite results for 200 random windows; the first 60 match the P70S6K motif RxRxxS and go up
make_kinase_se <- function(exp_type = "phospho") {
  set.seed(1)
  n <- 200
  residues <- strsplit("ACDEFGHIKLMNPQRVWY", "")[[1]]
  windows <- matrix(sample(residues, n * 15, replace = TRUE), nrow = n)
  windows[, 8] <- "s"
  motif <- seq_len(n) <= 60
  windows[motif, c(3, 5)] <- "R"
  row_data <- S4Vectors::DataFrame(
    SequenceWindow = apply(windows, 1, paste, collapse = ""),
    A_vs_B_diff = ifelse(motif, 2, 0) + rnorm(n, sd = 0.3),
    A_vs_B_p.adj = ifelse(motif, 0.001, 0.5)
  )
  SummarizedExperiment::SummarizedExperiment(
    assays = list(matrix(0, nrow = n, ncol = 2)), rowData = row_data,
    metadata = list(exp_type = exp_type)
  )
}

test_that("run_kinase_library checks its input before it needs Python", {
  for (exp_type in list(NULL, "global")) {
    expect_error(run_kinase_library(make_kinase_se(exp_type), "A_vs_B_diff", "A_vs_B_p.adj"),
                 "requires a phosphorylation dataset")
  }
  se <- make_kinase_se()
  expect_error(run_kinase_library(se, "A_vs_B_diff"), "'p_col' is required")
  expect_error(run_kinase_library(se, "missing_diff", "A_vs_B_p.adj"), "'missing_diff' not found")
  expect_error(run_kinase_library(se, "A_vs_B_diff", "missing_p"), "'missing_p' not found")
})

test_that("the default kinase-library threshold fits the scoring method", {
  expect_equal(default_kl_thresh("percentile_rank", "ser_thr"), 15)
  expect_equal(default_kl_thresh("percentile_rank", "tyrosine"), 8)
  expect_equal(default_kl_thresh("score_rank", "ser_thr"), 15)
  expect_equal(default_kl_thresh("percentile", "ser_thr"), 90)
  expect_equal(default_kl_thresh("percentile", "tyrosine"), 90)

  se <- make_kinase_se()
  expect_error(run_kinase_library(se, "A_vs_B_diff", "A_vs_B_p.adj", kl_method = "score"), "'kl_thresh' is required")
  expect_error(run_kinase_library(se, "A_vs_B_diff", "A_vs_B_p.adj", kl_method = "rank"), "'kl_method' must be one of")
})

# kinases in the text layer of a plot
plotted_labels <- function(p) {
  is_text <- vapply(p$layers, function(layer) inherits(layer$geom, "GeomTextRepel"), logical(1))
  p$layers[[which(is_text)]]$data$kinase
}

test_that("kinase volcano plots label the most significant kinases in each direction", {
  n <- 50
  mea <- data.frame(kinase = c(paste0("UP", seq_len(n)), paste0("DOWN", seq_len(n))),
                    NES = c(seq(2, 1.1, length.out = n), -seq(2, 1.1, length.out = n)),
                    FDR = rep(c(1e-4, 1e-4, seq(1e-3, 0.2, length.out = n - 2)), 2))
  expect_setequal(plotted_labels(plot_kinase_mea(mea)), c(paste0("UP", 1:10), paste0("DOWN", 1:10)))
  # equal FDR: the larger score wins
  expect_setequal(plotted_labels(plot_kinase_mea(mea, n_labels = 1)), c("UP1", "DOWN1"))
  # only significant kinases are labelled, also when there are fewer than n_labels
  significant <- mea$kinase[mea$FDR < 0.05 & abs(mea$NES) > 1]
  expect_setequal(plotted_labels(plot_kinase_mea(mea, n_labels = 100)), significant)
  expect_setequal(plotted_labels(plot_kinase_mea(mea, labels = c("UP50", "DOWN3"))), c("UP50", "DOWN3"))

  enrichment <- data.frame(kinase = mea$kinase, most_sig_log2_freq_factor = mea$NES,
                           most_sig_fisher_adj_pval = mea$FDR)
  expect_setequal(plotted_labels(plot_kinase_enrichment(enrichment, n_labels = 2)),
                  c("UP1", "UP2", "DOWN1", "DOWN2"))
})

test_that("run_kinase_library finds P70S6K for its motif RxRxxS", {
  skip_on_cran()
  skip_if_not_installed("reticulate")
  skip_if_not(reticulate::py_module_available("kinase_library"), "Python package kinase-library is not installed")
  se <- make_kinase_se()
  utils::capture.output(suppressMessages({
    enrichment <- run_kinase_library(se, "A_vs_B_diff", "A_vs_B_p.adj")
    percentile <- run_kinase_library(se, "A_vs_B_diff", "A_vs_B_p.adj", kl_method = "percentile")
    mea <- run_kinase_library(se, "A_vs_B_diff", method = "mea")
  }))

  for (result in list(enrichment, percentile)) {
    s6k <- result[result$kinase == "P70S6K", ]
    expect_gt(s6k$most_sig_log2_freq_factor, 1)
    expect_lt(s6k$most_sig_fisher_adj_pval, 0.05)
    expect_true(ggplot2::is_ggplot(plot_kinase_enrichment(result)))
  }
  expect_type(mea$NES, "double")
  expect_gt(mea$NES[mea$kinase == "P70S6K"], 1)
  expect_lt(mea$FDR[mea$kinase == "P70S6K"], 0.05)
  expect_true(ggplot2::is_ggplot(plot_kinase_mea(mea)))
})
