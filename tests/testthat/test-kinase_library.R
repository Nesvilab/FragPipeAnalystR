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
