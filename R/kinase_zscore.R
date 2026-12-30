utils::globalVariables(c("mean_log2fc", "neg_log10_fdr", "kinase"))

# Internal: read kinase signatures from a GMT file with sequence windows, such as "KSTGSVDYLALDFQP-p;u" (the
# "flanking" format of PTMsigDB). Returns a data frame with kinase, sequence and mor (1 for up, -1 for down).
read_kinase_signatures <- function(library) {
  if (grepl("^https?://", library)) {
    # keep the download for the rest of the session
    file <- file.path(tempdir(), sub("[?].*$", "", basename(library)))
    if (!file.exists(file)) {
      part <- paste0(file, ".part")
      utils::download.file(library, part, mode = "wb", quiet = TRUE)
      file.rename(part, file)
    }
    library <- file
  }
  fields <- strsplit(readLines(library, encoding = "UTF-8"), "\t", fixed = TRUE)
  fields <- fields[lengths(fields) > 2]
  ids <- vapply(fields, `[`, character(1), 1)
  # PTMsigDB also has signatures of diseases, pathways and perturbations
  is_kinase <- grepl("^KINASE-", ids)
  fields <- fields[is_kinase]
  ids <- ids[is_kinase]
  entries <- lapply(fields, `[`, -(1:2))
  network <- data.frame(kinase = rep(ids, lengths(entries)), entry = unlist(entries), stringsAsFactors = FALSE)
  network <- network[grepl("^[A-Za-z_]+-p;[ud]$", network$entry), ]
  if (nrow(network) == 0) {
    stop("No kinase signatures with sequence windows found in: ", library, call. = FALSE)
  }
  # "KINASE-PSP_CDK1" is shown as "CDK1", unless another source in the file has the same kinase
  short <- sub("^KINASE-[^_]*_", "", ids)
  if (!anyDuplicated(short)) {
    network$kinase <- short[match(network$kinase, ids)]
  }
  network$sequence <- toupper(sub("-p;[ud]$", "", network$entry))
  network$mor <- ifelse(grepl("u$", network$entry), 1, -1)
  network <- network[!duplicated(network[, c("kinase", "sequence")]), c("kinase", "sequence", "mor")]
  rownames(network) <- NULL
  network
}

#' Infer kinase activities with the z-score method
#'
#' Infers the activity of kinases from the changes of their known substrates, using
#' the z-score of RoKAI as implemented in benchmarKIN. Unlike the Kinase Library,
#' which predicts substrates from sequence motifs, it uses curated
#' kinase-substrate pairs.
#'
#' @param se A \code{SummarizedExperiment} object with
#'   \code{metadata(se)$exp_type == "phospho"} and a \code{SequenceWindow}
#'   column in \code{rowData()}.
#' @param col Character string specifying the column name in \code{rowData()}
#'   containing log2 fold change values (e.g., \code{"Treatment_vs_Control_diff"}).
#' @param library Path or URL of a GMT file with the substrates of each kinase as
#'   sequence windows. Default is the curated library of benchmarKIN, which is
#'   downloaded from Zenodo once per session. The "flanking" files of PTMsigDB
#'   can also be used; only their kinase signatures are read.
#' @param minsize Minimum number of substrates of a kinase in the data. Kinases with
#'   fewer are left out. Default is 5.
#'
#' @return A data frame with one row per kinase, highest z-score first:
#'   \itemize{
#'     \item \code{kinase}: kinase name, a gene symbol in the default library
#'     \item \code{zscore}: kinase activity. Positive values mean higher activity in
#'       the first condition of the comparison.
#'     \item \code{n_substrates}: number of substrates in the data
#'     \item \code{mean_log2fc}: mean log2 fold change of the substrates
#'     \item \code{p.value}, \code{FDR}: two-sided p-value of the z-score, and the
#'       p-value adjusted with the Benjamini-Hochberg method
#'   }
#'   Plot it with \code{\link{plot_kinase_zscore}}.
#'
#' @details
#' The z-score of a kinase with \eqn{n} substrates is
#' \eqn{\bar{x} \sqrt{n} / s}{mean(x) * sqrt(n) / s}, where \eqn{\bar{x}}{mean(x)} is the mean log2 fold
#' change of its substrates and \eqn{s} the standard deviation of all phosphosites. Substrates that a
#' signature marks as down count with the opposite sign.
#'
#' Sites are matched by their sequence window, as in PTM-SEA. Sites that share a
#' window are averaged first.
#'
#' benchmarKIN only provides the scores. The p-values are from the standard normal
#' distribution and should be taken as a guide: they assume that the fold changes
#' are centered around 0 and that substrates change independently of each other.
#'
#' The default library contains data from PhosphoSitePlus, which are licensed for
#' non-commercial use.
#'
#' @references
#' Yilmaz S. et al. Robust inference of kinase activity using functional networks.
#' \emph{Nat Commun} 2021. \doi{10.1038/s41467-021-21211-6}
#'
#' Mueller-Dott S. et al. Comprehensive evaluation of phosphoproteomic-based kinase
#' activity inference. \doi{10.1101/2024.06.27.601117}
#'
#' @examples
#' \dontrun{
#' result <- run_kinase_zscore(de_result, col = "Treatment_vs_Control_diff")
#' plot_kinase_zscore(result)
#'
#' # Use the kinase signatures of PTMsigDB
#' result <- run_kinase_zscore(de_result, col = "Treatment_vs_Control_diff",
#'                             library = "ptm.sig.db.all.flanking.human.v2.0.0.gmt")
#' }
#'
#' @seealso \code{\link{plot_kinase_zscore}}, \code{\link{prepare_PTMSEA}}, \code{\link{prepare_kinome}}
#'
#' @export
run_kinase_zscore <- function(se, col,
                              library = "https://zenodo.org/records/25777172/files/benchmarkin.curated.flanking.human.gmt",
                              minsize = 5) {
  # exp_type is NULL unless it was given to make_se_from_files()
  if (!identical(metadata(se)$exp_type, "phospho")) {
    stop("Kinase activity inference requires a phosphorylation dataset (exp_type == 'phospho')")
  }
  rd <- as.data.frame(rowData(se))
  if (!"SequenceWindow" %in% colnames(rd)) {
    stop("rowData must contain a 'SequenceWindow' column")
  }
  if (!col %in% colnames(rd)) {
    stop(sprintf("Column '%s' not found in rowData", col))
  }

  used <- !is.na(rd[[col]]) & !is.na(rd$SequenceWindow)
  values <- tapply(rd[[col]][used], toupper(rd$SequenceWindow[used]), mean)
  s <- stats::sd(values)

  network <- read_kinase_signatures(library)
  network$value <- as.numeric(values[match(network$sequence, names(values))])
  network <- network[!is.na(network$value), ]
  n <- table(network$kinase)
  network <- network[network$kinase %in% names(n)[n >= minsize], ]
  if (nrow(network) == 0) {
    stop("No kinase has at least ", minsize, " substrates in the data. The windows in 'SequenceWindow' must have ",
         "the same length as those in the library.", call. = FALSE)
  }

  changes <- split(network$mor * network$value, network$kinase)
  result <- data.frame(kinase = names(changes),
                       zscore = vapply(changes, function(x) sum(x) / (s * sqrt(length(x))), numeric(1)),
                       n_substrates = lengths(changes),
                       mean_log2fc = vapply(changes, mean, numeric(1)),
                       stringsAsFactors = FALSE)
  result$p.value <- 2 * stats::pnorm(-abs(result$zscore))
  result$FDR <- stats::p.adjust(result$p.value, method = "BH")
  result <- result[order(-result$zscore), ]
  rownames(result) <- NULL
  message("run_kinase_zscore: ", nrow(result), " kinases with at least ", minsize, " substrates, ",
          length(unique(network$sequence)), " of ", length(values), " phosphosites used")
  result
}

#' Plot kinase activities from the z-score method
#'
#' Creates a volcano-style scatter plot for results from
#' \code{\link{run_kinase_zscore}}. X-axis shows the mean log2 fold change of the
#' substrates; y-axis shows -log10 FDR of the z-score.
#'
#' @param result A data frame returned by \code{\link{run_kinase_zscore}}.
#' @param labels Character vector of kinase names to highlight in red.
#'   When \code{NULL} (default), kinases are labeled automatically based on the
#'   \code{zscore} and \code{pval} thresholds.
#' @param zscore Numeric threshold for the absolute z-score used for automatic
#'   labeling. Default is \code{0} (no threshold).
#' @param pval Numeric FDR threshold for automatic labeling. Default is \code{0.05}.
#' @param title Character string for the plot title. Default is \code{NULL}.
#' @param n_labels Number of kinases to label automatically in each direction,
#'   most significant first. Default is \code{10}.
#'
#' @return A \code{ggplot} object.
#'
#' @examples
#' \dontrun{
#' result <- run_kinase_zscore(de_result, col = "Treatment_vs_Control_diff")
#' plot_kinase_zscore(result)
#' plot_kinase_zscore(result, labels = c("AKT1", "MAPK1"))
#' }
#'
#' @seealso \code{\link{run_kinase_zscore}}
#'
#' @importFrom ggplot2 ggplot aes geom_point theme_bw theme element_blank
#'   element_line labs
#' @importFrom ggrepel geom_text_repel
#'
#' @export
plot_kinase_zscore <- function(result, labels = NULL, zscore = 0, pval = 0.05, title = NULL, n_labels = 10) {
  missing_cols <- setdiff(c("kinase", "zscore", "mean_log2fc", "FDR"), colnames(result))
  if (length(missing_cols) > 0) {
    stop("Not a result of run_kinase_zscore(). Columns missing: ", paste(missing_cols, collapse = ", "))
  }
  # an FDR of 0 cannot be drawn on a log scale
  result$neg_log10_fdr <- -log10(pmax(result$FDR, .Machine$double.xmin))
  p <- ggplot(result, aes(x = mean_log2fc, y = neg_log10_fdr, label = kinase)) +
    theme_bw() +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.background = element_blank(), axis.line = element_line(colour = "black")) +
    labs(x = "Mean log2 fold change of substrates", y = "-log10(FDR)", title = title)
  if (is.null(labels)) {
    passed <- result[abs(result$zscore) > zscore & result$FDR < pval, ]
    passed <- passed[order(-abs(passed$zscore)), ]
    top <- rbind(utils::head(passed[passed$zscore > 0, ], n_labels),
                 utils::head(passed[passed$zscore < 0, ], n_labels))
    p + geom_point() + geom_text_repel(data = top, max.overlaps = Inf)
  } else {
    unknown <- setdiff(labels, result$kinase)
    if (length(unknown) > 0) {
      warning("Kinases not found in the results: ", paste(unknown, collapse = ", "), call. = FALSE)
    }
    selected <- result[result$kinase %in% labels, ]
    p + geom_point(data = result[!result$kinase %in% labels, ], color = "black") +
      geom_point(data = selected, color = "red") +
      geom_text_repel(data = selected, color = "red", max.overlaps = Inf)
  }
}
