test_that("load data from RData works", {
  data <- readResultRData(test_path("testdata", "ccrcc.rda"))
  expect_equal(dim(data)[1], 10671)
  expect_equal(dim(data)[2], 24)
})

test_that("load experiment annotation file works", {
  data <- readExpDesign(test_path("testdata", "3plex_ccRCC_TMT", "experiment_annotation.tsv"), type = "TMT")
  expect_equal(dim(data)[1], 24)
})

test_that("load quant table works", {
  data <- readQuantTable(test_path("testdata", "3plex_ccRCC_TMT", "ccRCC_prot_abundance_MD_3plex.tsv"), type = "TMT")
  expect_equal(dim(data)[2], 29)
})

test_that("load data from files works", {
  data <- make_se_from_files(test_path("testdata", "3plex_ccRCC_TMT", "ccRCC_prot_abundance_MD_3plex.tsv"),
    test_path("testdata", "3plex_ccRCC_TMT", "experiment_annotation.tsv"),
    type = "TMT", level = "peptide"
  )
  expect_s4_class(data, "SummarizedExperiment")
  expect_equal(dim(data)[1], 10671)
  expect_equal(dim(data)[2], 24)
})

test_that("load data from files works (nccrcc plexes in ccRCC cohort)", {
  data <- make_se_from_files(test_path("testdata", "3plex_panRCC_TMT", "abundance_gene_MD.tsv"),
    test_path("testdata", "3plex_panRCC_TMT", "experiment_annotation.tsv"),
    type = "TMT", level = "peptide"
  )
  expect_s4_class(data, "SummarizedExperiment")
  expect_equal(dim(data)[1], 10608)
  expect_equal(dim(data)[2], 27)
})

test_that("readExpDesign stops when sample_name column is missing", {
  f <- tempfile(fileext = ".tsv")
  write.table(
    data.frame(plex = 1, channel = "126", sample = "S1", condition = "A", replicate = 1),
    f, sep = "\t", quote = FALSE, row.names = FALSE
  )
  expect_error(readExpDesign(f, type = "TMT"), "'sample_name' column is not present")
  expect_error(readExpDesign(f, type = "LFQ"), "'sample_name' column is not present")
})

test_that("readExpDesign stops when sample column is missing", {
  f <- tempfile(fileext = ".tsv")
  write.table(
    data.frame(plex = 1, channel = "126", sample_name = "S1", condition = "A", replicate = 1),
    f, sep = "\t", quote = FALSE, row.names = FALSE
  )
  expect_error(readExpDesign(f, type = "TMT"), "'sample' column is not present")
  expect_error(readExpDesign(f, type = "LFQ"), "'sample' column is not present")
})

test_that("readExpDesign stops on duplicated sample_name", {
  f <- tempfile(fileext = ".tsv")
  write.table(
    data.frame(plex = c(1, 1), channel = c("126", "127N"), sample = c("S1", "S2"),
               sample_name = c("dup", "dup"), condition = c("A", "A"), replicate = c(1, 2)),
    f, sep = "\t", quote = FALSE, row.names = FALSE
  )
  expect_error(readExpDesign(f, type = "TMT"), "Duplicated 'sample_name'")
  expect_error(readExpDesign(f, type = "LFQ"), "Duplicated 'sample_name'")
})

test_that("readExpDesign stops on duplicated sample", {
  f <- tempfile(fileext = ".tsv")
  write.table(
    data.frame(plex = c(1, 1), channel = c("126", "127N"), sample = c("dup", "dup"),
               sample_name = c("S1", "S2"), condition = c("A", "A"), replicate = c(1, 2)),
    f, sep = "\t", quote = FALSE, row.names = FALSE
  )
  expect_error(readExpDesign(f, type = "TMT"), "Duplicated 'sample'")
  expect_error(readExpDesign(f, type = "LFQ"), "Duplicated 'sample'")
})

test_that("readExpDesign stops when file column is missing for DIA", {
  f <- tempfile(fileext = ".tsv")
  write.table(
    data.frame(sample = "S1", sample_name = "S1", condition = "A", replicate = 1),
    f, sep = "\t", quote = FALSE, row.names = FALSE
  )
  expect_error(readExpDesign(f, type = "DIA"), "'file' column is not present")
})

test_that("load data from files works (nccrcc plexes in ccRCC cohort, peptide level)", {
  data <- make_se_from_files(test_path("testdata", "3plex_panRCC_TMT", "abundance_peptide_MD.tsv"),
    test_path("testdata", "3plex_panRCC_TMT", "experiment_annotation.tsv"),
    type = "TMT", level = "peptide"
  )
  expect_s4_class(data, "SummarizedExperiment")
  expect_equal(dim(data)[1], 153408)
  expect_equal(dim(data)[2], 27)

  cols <- colnames(rowData(data))
  expect_true("Gene" %in% cols)
  expect_true("Peptide" %in% cols)
  expect_true(all(!is.na(rowData(data)["Peptide"])))
})

# --- FragPipe DIA (FragDIA) combined reports and DIA-NN matrices ---------------------------------------
fragdia <- function(f) test_path("testdata", "DIA_fragpipe", f)

test_that("FragPipe DIA combined_protein.tsv loads with type DIA (MaxLFQ by default)", {
  data <- make_se_from_files(fragdia("combined_protein.tsv"), fragdia("experiment_annotation.tsv"),
                             type = "DIA", level = "protein")
  expect_s4_class(data, "SummarizedExperiment")
  expect_equal(dim(data), c(3, 4))                      # contaminant removed
  expect_false(any(grepl("contam", rownames(data))))
  expect_equal(colnames(data), c("S1_A_run", "S2_A_run", "S3_B_run", "S4_B_run"))
  expect_equal(unname(assay(data)["ENSP0001", ]), c(10, 10, 12, 12))   # log2 of the MaxLFQ columns
  expect_true(is.na(assay(data)["ENSP0002", "S2_A_run"]))               # zero -> NA
  expect_equal(as.character(colData(data)$condition), c("A", "A", "B", "B"))
  expect_equal(metadata(data)$lfq_type, "MaxLFQ")
  expect_equal(metadata(data)$level, "protein")
  expect_equal(rowData(data)["ENSP0001", "Gene"], "ENSG0001")
})

test_that("FragPipe DIA combined_protein.tsv loads the Intensity columns on request", {
  data <- make_se_from_files(fragdia("combined_protein.tsv"), fragdia("experiment_annotation.tsv"),
                             type = "DIA", level = "protein", lfq_type = "Intensity")
  expect_equal(unname(assay(data)["ENSP0001", ]), log2(c(1000, 1100, 4000, 4400)))
  expect_equal(metadata(data)$lfq_type, "Intensity")
})

test_that("FragPipe DIA combined_gene.tsv and combined_peptide.tsv load with type DIA", {
  gene <- make_se_from_files(fragdia("combined_gene.tsv"), fragdia("experiment_annotation.tsv"),
                             type = "DIA", level = "gene")
  expect_equal(rownames(gene), c("GENEA", "GENEB"))      # all-contaminant gene removed
  expect_equal(unname(assay(gene)["GENEA", ]), c(10, 10, 12, 12))
  pep <- make_se_from_files(fragdia("combined_peptide.tsv"), fragdia("experiment_annotation.tsv"),
                            type = "DIA", level = "peptide")
  expect_equal(nrow(pep), 2)
  expect_equal(unname(assay(pep)["ENSP0001_PEPTIDEK", ]), c(7, 7, 9, 9))
})

test_that("FragPipe DIA combined reports match runs by file, sample or sample_name", {
  anno <- utils::read.delim(fragdia("experiment_annotation.tsv"), check.names = FALSE)
  anno$file <- paste0(anno$sample_name, ".raw")         # file names no longer match the runs
  anno$sample <- c("S1-A_run", "S2-A_run", "S3-B_run", "S4-B_run")
  f <- tempfile(fileext = ".tsv")
  utils::write.table(anno, f, sep = "\t", quote = FALSE, row.names = FALSE)
  data <- make_se_from_files(fragdia("combined_protein.tsv"), f, type = "DIA")
  expect_equal(ncol(data), 4)
  # annotation rows without a run are dropped with a warning
  anno2 <- utils::read.delim(fragdia("experiment_annotation.tsv"), check.names = FALSE)
  anno2 <- rbind(anno2, data.frame(file = "/data/dia/S5_run.mzML", sample = "/data/dia/S5_run.mzML",
                                   sample_name = "S5_run", condition = "B", replicate = 3))
  utils::write.table(anno2, f, sep = "\t", quote = FALSE, row.names = FALSE)
  expect_warning(data <- make_se_from_files(fragdia("combined_protein.tsv"), f, type = "DIA"), "S5_run")
  expect_equal(ncol(data), 4)
})

test_that("FragPipe DIA combined_protein.tsv also loads with type LFQ and MaxLFQ", {
  anno <- utils::read.delim(fragdia("experiment_annotation.tsv"), check.names = FALSE)
  anno$sample <- c("S1-A_run", "S2-A_run", "S3-B_run", "S4-B_run")   # LFQ matches by sample
  f <- tempfile(fileext = ".tsv")
  utils::write.table(anno, f, sep = "\t", quote = FALSE, row.names = FALSE)
  data <- make_se_from_files(fragdia("combined_protein.tsv"), f, type = "LFQ", lfq_type = "MaxLFQ")
  expect_equal(dim(data), c(3, 4))                      # "MaxLFQ Components" is not a quantity column
  expect_equal(unname(assay(data)["ENSP0001", ]), c(10, 10, 12, 12))
})

test_that("DIA-NN report.pg_matrix.tsv still loads with type DIA", {
  data <- make_se_from_files(test_path("testdata", "DIA_diann", "report.pg_matrix.tsv"),
                             test_path("testdata", "DIA_diann", "experiment_annotation.tsv"),
                             type = "DIA", level = "protein")
  expect_s4_class(data, "SummarizedExperiment")
  expect_equal(dim(data), c(3, 4))
  expect_equal(colnames(data), c("S1_A_run", "S2_A_run", "S3_B_run", "S4_B_run"))
  expect_equal(unname(assay(data)[1, ]), c(10, 10, 12, 12))
  expect_true(is.na(assay(data)[2, "S2_A_run"]))
  expect_null(metadata(data)$format)
})
