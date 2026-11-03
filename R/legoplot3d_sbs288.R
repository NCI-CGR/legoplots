#' Plot an SBS288 spectrum by transcriptional strand
#'
#' Read an SBS288 SigProfiler matrix and draw its untranscribed (U),
#' transcribed (T), and non-transcribed (N) channels as SBS96 lego plots. Each
#' selected sample occupies one row with U, T, and N as the three columns. The
#' panels use a shared vertical scale by default.
#'
#' @param contextdata An SBS288 SigProfiler matrix or data frame, or a path to
#'   a tab-delimited SBS288 matrix. Mutation types may be written as prefixed
#'   labels such as `U:A[C>A]A`, or as separate strand and context columns.
#' @param sample One or more sample or signature column names or numbers. The
#'   selected order determines the row order. May be omitted for a one-column
#'   matrix.
#' @param ... Additional arguments passed to [legoplot3d_sbs96()], such as `colors`,
#'   `free_z`, `mar`, `main_line`, `outfile`, `width`, and `height`. The
#'   `sample`, `nrow`, and `ncol` arguments are controlled by this wrapper.
#' @return A named list containing three layout data frames per selected
#'   sample, ordered by sample and then U, T, N. Returned invisibly.
#' @examples
#' mutation_types <- unlist(lapply(
#'   c("U", "T", "N"),
#'   function(strand) paste0(strand, ":", context96$context)
#' ))
#' sbs288 <- data.frame(
#'   MutationType = mutation_types,
#'   Sample1 = seq_along(mutation_types),
#'   check.names = FALSE
#' )
#' legoplot3d_sbs288(sbs288, sample = "Sample1")
#' @export
legoplot3d_sbs288 <- function(contextdata, sample = NULL, ...) {
  sbs288 <- read_sigprofiler_sbs288(contextdata)
  selected <- select_sigprofiler_samples(sbs288, sample = sample)
  strands <- c("U", "T", "N")
  strand_titles <- c("Untranscribed", "Transcribed", "Intergenic")
  nsamples <- ncol(selected)
  npanels <- nsamples * length(strands)

  strand_matrix <- matrix(
    0,
    nrow = nrow(context96),
    ncol = npanels,
    dimnames = list(context96$context, NULL)
  )
  panel_names <- character(npanels)
  panel <- 0L
  for (i in seq_len(nsamples)) {
    for (j in seq_along(strands)) {
      panel <- panel + 1L
      strand_matrix[, panel] <- selected[
        paste0(strands[j], ":", context96$context), i
      ]
      panel_names[panel] <- if (nsamples == 1L) {
        strand_titles[j]
      } else {
        paste0(colnames(selected)[i], ": ", strand_titles[j])
      }
    }
  }
  colnames(strand_matrix) <- panel_names

  legoplot3d_sbs96(
    strand_matrix,
    sample = panel_names,
    nrow = nsamples,
    ncol = 3L,
    ...
  )
}
