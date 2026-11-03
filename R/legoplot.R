#' Plot an SBS96 or SBS288 mutational spectrum
#'
#' Automatically select [legoplot3d_sbs96()] or [legoplot3d_sbs288()] using
#' the same context-label and strand-field detection as [read_sigprofiler()].
#' SBS288 input produces separate U, T, and N panels. Strands are not collapsed.
#'
#' @param contextdata A numeric SBS96 vector, a named SBS288 vector, a
#'   SigProfiler matrix or data frame, or a path to a delimited matrix.
#'   Unnamed vectors must follow the SBS96 order in [context96]. SBS288
#'   vectors require strand-prefixed names such as `U:A[C>A]A`.
#' @param sample One or more sample/signature column names or numbers for
#'   matrix or file input. May be omitted for a single sample. Not used for
#'   vectors.
#' @param sep Field separator used when `contextdata` is a file path.
#' @param ... Arguments forwarded to the selected plotting function, such as
#'   `colors`, `labels`, `main`, `outfile`, and `free_z`. `nrow` and `ncol` can
#'   be set for SBS96; SBS288 always uses one sample per row and three strand
#'   columns. For SBS288, `main` titles each sample's three-panel row while
#'   preserving the individual strand titles.
#' @return The selected plot function's layout data frame or list of layouts,
#'   invisibly.
#' @examples
#' x <- setNames(seq_len(96), context96$context)
#' legoplot(x, main = "SBS96 example")
#' \dontrun{
#' legoplot("project.SBS96.all", sample = "Sample1")
#' legoplot("project.SBS288.all", sample = "Sample1")
#' }
#' @export
legoplot <- function(contextdata, sample = NULL, sep = "\t", ...) {
  if (is.numeric(contextdata) && is.null(dim(contextdata))) {
    if (!is.null(sample)) {
      stop("sample is only used with SigProfiler files, matrices, or data frames.",
           call. = FALSE)
    }
    labels <- names(contextdata)
    if (is.null(labels) || !any(grepl("^[^:]+:", labels))) {
      return(legoplot3d_sbs96(contextdata, ...))
    }
    contextdata <- data.frame(
      MutationType = labels,
      Profile = unname(contextdata),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }

  matrix <- read_sigprofiler(contextdata, sep = sep)
  if (nrow(matrix) == 288L) {
    legoplot3d_sbs288(matrix, sample = sample, ...)
  } else {
    legoplot3d_sbs96(matrix, sample = sample, ...)
  }
}
