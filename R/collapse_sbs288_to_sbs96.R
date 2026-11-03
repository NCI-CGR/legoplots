#' Sum SBS288 strands into SBS96 contexts
#'
#' Sum the U, T, and N values for each SBS96 context. No normalization is
#' applied, so the total count or probability is preserved for every sample.
#'
#' @param x A numeric vector with all 288 unique strand-prefixed context
#'   names, an SBS288 matrix or data frame, or an SBS288 file path.
#' @param sep Field separator used when `x` is a path.
#' @return For a vector, a named numeric vector of length 96. Otherwise a
#'   numeric matrix with 96 rows and the original sample/signature columns.
#'   Rows follow [context96]. Matrix/file inputs use
#'   [read_sigprofiler_sbs288()] missing-channel and duplicate-channel rules.
#' @examples
#' labels <- unlist(lapply(c("U", "T", "N"), function(s) {
#'   paste0(s, ":", context96$context)
#' }))
#' x <- setNames(rep(1, 288), labels)
#' sbs96 <- collapse_sbs288_to_sbs96(x)
#' head(sbs96)
#' @export
collapse_sbs288_to_sbs96 <- function(x, sep = "\t") {
  vector_input <- is.numeric(x) && is.null(dim(x))
  if (vector_input) {
    expected <- unlist(lapply(c("U", "T", "N"), function(s) {
      paste0(s, ":", context96$context)
    }), use.names = FALSE)
    labels <- names(x)
    if (length(x) != 288L || is.null(labels) || anyNA(labels) ||
        any(!nzchar(labels)) || anyDuplicated(labels) ||
        !setequal(labels, expected)) {
      stop("x must have all 288 unique named SBS288 U/T/N contexts.", call. = FALSE)
    }
    if (any(!is.finite(x)) || any(x < 0)) {
      stop("SBS288 values must be finite, non-negative numbers.", call. = FALSE)
    }
    sbs288 <- matrix(x[expected], ncol = 1L,
                     dimnames = list(expected, NULL))
  } else {
    tab <- read_sigprofiler_table(x, sep = sep)
    if (detect_sigprofiler_type(tab) != "SBS288") {
      stop("x must contain SBS288 U/T/N strand contexts.", call. = FALSE)
    }
    sbs288 <- read_sigprofiler_sbs288(tab)
  }

  result <- sbs288[paste0("U:", context96$context), , drop = FALSE] +
    sbs288[paste0("T:", context96$context), , drop = FALSE] +
    sbs288[paste0("N:", context96$context), , drop = FALSE]
  rownames(result) <- context96$context
  if (any(!is.finite(result))) {
    stop("Summed SBS96 values exceed the finite numeric range.", call. = FALSE)
  }
  if (vector_input) {
    return(stats::setNames(as.numeric(result[, 1L]), context96$context))
  }
  result
}
