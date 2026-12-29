# Tests on real FragPipe / DIA-NN output: subsets of the FragPipe-Analyst manuscript datasets
# (https://zenodo.org/records/13147961). See testdata/manuscript/README.md for how they were made.
# Expected values are computed here from the raw tables with base R, not copied from package output.

manuscript <- function(...) test_path("testdata", "manuscript", ...)

raw_table <- function(...) {
  utils::read.delim(manuscript(...), check.names = FALSE, quote = "", comment.char = "",
                    stringsAsFactors = FALSE)
}

# numeric matrix of the given columns, zeros as NA
raw_matrix <- function(table, cols, ids, names = cols) {
  m <- vapply(table[cols], as.numeric, numeric(nrow(table)))
  m[m == 0] <- NA
  dimnames(m) <- list(ids, names)
  m
}

load_apms <- function(...) {
  make_se_from_files(manuscript("AP-MS", "combined_protein.tsv"),
                     manuscript("AP-MS", "experiment_annotation.tsv"),
                     type = "LFQ", level = "protein", ...)
}

load_dia <- function() {
  make_se_from_files(manuscript("DIA_4plex", "diann-output.pg_matrix.tsv"),
                     manuscript("DIA_4plex", "experiment_annotation.tsv"),
                     type = "DIA", level = "protein")
}

load_lip <- function() {
  # max() warns for every peptide without a value in a run; the package turns those into NA
  withCallingHandlers(
    make_se_from_files(manuscript("LiP-MS_latest", "report.pr_matrix.tsv"),
                       manuscript("LiP-MS_latest", "experiment_annotation.tsv"),
                       type = "DIA", level = "peptide"),
    warning = function(w) {
      if (grepl("no non-missing arguments to max", conditionMessage(w))) invokeRestart("muffleWarning")
    }
  )
}

load_tmt <- function(level = "protein", annotation = "experiment_annotation_clean.tsv") {
  file <- if (level == "gene") "abundance_gene_MD.tsv" else "ratio_protein_MD.tsv"
  make_se_from_files(manuscript("TMT_4plex", file), manuscript("TMT_4plex", annotation),
                     type = "TMT", level = level)
}

load_phospho <- function() {
  make_se_from_files(manuscript("TMT_phospho_4plex", "ratio_single-site_MD.tsv"),
                     manuscript("TMT_phospho_4plex", "experiment_annotation.tsv"),
                     type = "TMT", level = "site", exp_type = "phospho")
}

# --- AP-MS: label-free, CCND1 bait against controls -----------------------------------------------------

test_that("AP-MS combined_protein.tsv loads the right columns for each lfq_type", {
  raw <- raw_table("AP-MS", "combined_protein.tsv")
  raw <- raw[!grepl("contam", raw$Protein), ]
  anno <- raw_table("AP-MS", "experiment_annotation.tsv")

  for (type in c("Intensity", "MaxLFQ", "Spectral Count")) {
    suffix <- if (type == "MaxLFQ") "MaxLFQ Intensity" else type
    expected <- raw_matrix(raw, paste(anno$sample, suffix), raw$`Protein ID`, anno$sample_name)
    if (type != "Spectral Count") expected <- log2(expected)
    se <- load_apms(lfq_type = type)
    expect_equal(assay(se), expected, info = type)
    expect_equal(metadata(se)$lfq_type, type)
    expect_equal(as.character(colData(se)$condition), anno$condition)
  }
})

test_that("AP-MS contaminants are removed", {
  raw <- raw_table("AP-MS", "combined_protein.tsv")
  contaminants <- raw$`Protein ID`[grepl("^contam_", raw$Protein)]
  expect_gt(length(contaminants), 0)
  expect_false(any(contaminants %in% rownames(load_apms())))
})

test_that("AP-MS analysis recovers the bait CCND1 and its known partners", {
  se <- load_apms(lfq_type = "MaxLFQ")
  known <- c(CCND1 = "P24385", CDK4 = "P11802", CDK6 = "Q00534", CDKN1A = "P38936", CDKN1B = "P46527")
  expect_equal(rowData(se)[known, "Gene"], names(known))
  controls <- colData(se)$condition == "CONTROL"
  expect_true(all(is.na(assay(se)[known, controls])))

  imputed <- manual_impute(se)
  expect_false(anyNA(assay(imputed)))
  measured <- !is.na(assay(se))
  expect_equal(assay(imputed)[measured], assay(se)[measured])     # measured values are untouched
  expect_equal(assay(manual_impute(se)), assay(imputed))          # default seed is reproducible

  result <- add_rejections(suppressMessages(test_limma(imputed, type = "control", control = "CONTROL")))
  rows <- rowData(result)[known, ]
  expect_true(all(rows$CCND1_vs_CONTROL_significant))
  expect_true(all(rows$CCND1_vs_CONTROL_diff > 1))
  expect_lt(mean(rowData(result)$CCND1_vs_CONTROL_significant), 0.5)
})

# --- DIA: ccRCC tumors and normal adjacent tissue, DIA-NN protein groups ---------------------------------

test_that("DIA-NN pg_matrix with file paths as column names maps to the annotation", {
  raw <- raw_table("DIA_4plex", "diann-output.pg_matrix.tsv")
  anno <- raw_table("DIA_4plex", "experiment_annotation.tsv")
  # the report and the annotation list the runs in different orders
  expect_false(identical(colnames(raw)[-(1:5)], anno$file))

  se <- load_dia()
  expect_equal(assay(se), log2(raw_matrix(raw, anno$file, raw$Protein.Group, anno$sample_name)))
  expect_equal(as.character(colData(se)$condition), anno$condition)
  expect_equal(rowData(se)$Index, raw$Protein.Group)
})

test_that("DIA protein groups without a gene are named by their ID, and names are unique", {
  se <- load_dia()
  no_gene <- rowData(se)$Genes == ""
  expect_equal(sum(no_gene), 4)
  expect_equal(rowData(se)$name[no_gene], rowData(se)$ID[no_gene])
  expect_equal(anyDuplicated(rowData(se)$name), 0)
})

test_that("DIA fold changes are differences of group means, also with missing values", {
  se <- load_dia()
  expect_warning(result <- suppressMessages(test_limma(se, type = "manual", test = "Tumor_vs_NAT")),
                 "Missing values")
  tumor <- colData(se)$condition == "Tumor"
  expected <- rowMeans(assay(se)[, tumor], na.rm = TRUE) - rowMeans(assay(se)[, !tumor], na.rm = TRUE)
  expected[is.nan(expected)] <- NA                      # not measured in one of the groups
  expect_equal(rowData(result)$Tumor_vs_NAT_diff, unname(expected))

  # known in ccRCC: LDHB, CKB and KRT7 are lower in tumors
  result <- add_rejections(result)
  down <- c("P07195", "P12277", "P08729")
  expect_true(all(rowData(result)[down, "Tumor_vs_NAT_significant"]))
  expect_true(all(rowData(result)[down, "Tumor_vs_NAT_diff"] < -1))
})

test_that("DIA imputation makes the tumor-only marker CA9 testable", {
  se <- load_dia()
  nat <- colData(se)$condition == "NAT"
  expect_true(all(is.na(assay(se)["Q16790", nat])))
  test <- function(x) {
    result <- suppressWarnings(suppressMessages(test_limma(x, type = "manual", test = "Tumor_vs_NAT")))
    rowData(add_rejections(result))["Q16790", ]
  }
  expect_true(is.na(test(se)$Tumor_vs_NAT_diff))
  imputed <- test(manual_impute(se))
  expect_gt(imputed$Tumor_vs_NAT_diff, 1)
  expect_true(imputed$Tumor_vs_NAT_significant)
})

# --- LiP-MS: DIA-NN precursors, summarized to peptides ---------------------------------------------------

test_that("DIA-NN pr_matrix precursors collapse to the most intense one per peptide and run", {
  raw <- raw_table("LiP-MS_latest", "report.pr_matrix.tsv")
  anno <- raw_table("LiP-MS_latest", "experiment_annotation.tsv")
  peptide <- paste0(raw$Protein.Ids, "_", raw$Stripped.Sequence)
  expect_gt(sum(duplicated(peptide)), 0)

  se <- load_lip()
  expect_setequal(rownames(se), peptide)
  expect_equal(colnames(se), anno$sample_name)
  intensity <- raw_matrix(raw, anno$file, peptide, anno$sample_name)
  expected <- apply(intensity, 2, function(x) {
    tapply(x, peptide, function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE))
  })
  expect_equal(assay(se), log2(expected[rownames(se), ]))
})

test_that("LiP-MS peptide-level result can be tested and plotted", {
  se <- load_lip()
  expect_equal(metadata(se)$level, "peptide")
  expect_equal(rowData(se)$Gene, rowData(se)$Genes)
  result <- add_rejections(suppressMessages(test_limma(manual_impute(se), type = "all")))
  expect_true("DMSO_vs_RPM_significant" %in% colnames(rowData(result)))
  expect_true(ggplot2::is_ggplot(plot_volcano(result, "DMSO_vs_RPM", add_names = FALSE)))
})

# --- TMT: protein, gene and phosphosite level ------------------------------------------------------------

test_that("TMT annotation rows without a column in the report are dropped", {
  # the pool16-pool19 reference channels are annotated, but are not in the report
  anno <- raw_table("TMT_4plex", "experiment_annotation.tsv")
  raw <- raw_table("TMT_4plex", "ratio_protein_MD.tsv")
  se <- load_tmt(annotation = "experiment_annotation.tsv")
  kept <- anno[anno$sample %in% colnames(raw), ]
  expect_equal(nrow(anno) - nrow(kept), 4)
  expect_equal(colnames(se), kept$sample_name)
  expect_equal(assay(se), raw_matrix(raw, kept$sample, raw$Index, kept$sample_name))
})

test_that("TMT gene and protein reports use their own identifiers", {
  gene <- load_tmt("gene")
  protein <- load_tmt("protein")
  expect_equal(colnames(gene), colnames(protein))
  expect_true("CA9" %in% rownames(gene))
  expect_true("Q16790" %in% rownames(protein))
  expect_equal(rowData(gene)["CA9", "ProteinID"], "Q16790")
  expect_equal(rowData(protein)["Q16790", "Gene"], "CA9")
})

test_that("TMT and DIA agree on known ccRCC markers", {
  se <- load_tmt("protein", annotation = "experiment_annotation.tsv")
  se <- se[, colData(se)$condition %in% c("Tumor", "NAT")]
  result <- suppressWarnings(suppressMessages(test_limma(se, type = "manual", test = "Tumor_vs_NAT")))
  rows <- rowData(add_rejections(result, lfc = 0.5))
  expect_true(all(rows[c("Q16790", "P07195", "P12277", "P08729"), "Tumor_vs_NAT_significant"]))
  expect_gt(rows["Q16790", "Tumor_vs_NAT_diff"], 0)
  expect_true(all(rows[c("P07195", "P12277", "P08729"), "Tumor_vs_NAT_diff"] < 0))
})

test_that("phosphosite report loads at the site level", {
  raw <- raw_table("TMT_phospho_4plex", "ratio_single-site_MD.tsv")
  anno <- raw_table("TMT_phospho_4plex", "experiment_annotation.tsv")
  se <- load_phospho()
  expect_equal(dim(se), c(nrow(raw), sum(anno$sample %in% colnames(raw))))
  expect_equal(rownames(se), raw$Index)
  expect_equal(metadata(se)$level, "site")
  expect_equal(metadata(se)$exp_type, "phospho")
  expect_equal(rowData(se)$SequenceWindow, raw$SequenceWindow)
})

test_that("PTM_normalization on real phosphosites gives the residuals of site ~ protein", {
  phospho <- load_phospho()
  protein <- load_tmt("protein", annotation = "experiment_annotation.tsv")
  utils::capture.output(result <- PTM_normalization(phospho, protein))

  expect_equal(colnames(result), colnames(phospho))
  site <- assay(phospho)
  prot <- assay(protein)[rowData(phospho)$ProteinID, colnames(site)]
  complete <- !is.na(site) & !is.na(prot)
  fit <- stats::lm.fit(cbind(1, prot[complete]), site[complete])
  expected <- site
  expected[] <- NA
  expected[complete] <- fit$residuals
  expected <- expected[rowSums(complete) > 0, ]          # sites without any usable pair are dropped
  expect_setequal(rownames(result), rownames(expected))
  expect_equal(as.matrix(assay(result)), expected[rownames(result), ])
})

# --- functions shared by all data types ------------------------------------------------------------------

test_that("MD and GN normalization align the sample distributions of real data", {
  se <- load_dia()
  medians <- function(x) unname(apply(assay(x), 2, stats::median, na.rm = TRUE))
  mads <- function(x) unname(apply(assay(x), 2, stats::mad, na.rm = TRUE))
  expect_gt(diff(range(medians(se))), 0.1)
  md <- MD_normalization(se)
  gn <- GN_normalization(se)
  expect_equal(medians(md), rep(0, ncol(se)))
  expect_equal(mads(md), mads(se))
  expect_equal(medians(gn), rep(0, ncol(se)))
  expect_equal(mads(gn), rep(stats::median(mads(se)), ncol(se)))
  expect_equal(is.na(assay(gn)), is.na(assay(se)))
})

test_that("QC plots work for LFQ, DIA and TMT data", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  data <- list(LFQ = load_apms(), DIA = load_dia(), peptide = load_lip(), TMT = load_tmt(), site = load_phospho())
  for (n in names(data)) {
    expect_true(ggplot2::is_ggplot(plot_pca(data[[n]])), info = n)
    expect_true(ggplot2::is_ggplot(plot_feature_numbers(data[[n]])), info = n)
    expect_s4_class(plot_missval_heatmap(data[[n]]), "HeatmapList")
    expect_no_error(plot_correlation_heatmap(data[[n]]))
  }
})
