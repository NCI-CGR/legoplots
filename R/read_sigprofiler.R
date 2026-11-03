#' Read a SigProfiler SBS96 or SBS288 matrix
#'
#' Detect the input representation from its mutation labels and strand fields,
#' then call [read_sigprofiler_sbs96()] or [read_sigprofiler_sbs288()]. SBS288
#' strand channels are preserved. Detection does not rely on row order or the
#' filename. Unsupported strand prefixes and mixtures of prefixed and
#' unprefixed contexts are rejected.
#'
#' @param x Path to a delimited SigProfiler matrix, or a matrix or data frame.
#' @param sep Field separator used when `x` is a path.
#' @return A numeric matrix with 96 or 288 named context rows and sample or
#'   signature columns, in the corresponding reader's canonical order.
#' @examples
#' input <- data.frame(MutationType = context96$context, Sample1 = 1:96)
#' sbs96 <- read_sigprofiler(input)
#' dim(sbs96)
#' @export
read_sigprofiler <- function(x, sep = "\t") {
  tab <- read_sigprofiler_table(x, sep = sep)
  type <- detect_sigprofiler_type(tab)
  if (type == "SBS288") {
    read_sigprofiler_sbs288(tab)
  } else {
    read_sigprofiler_sbs96(tab)
  }
}

read_sigprofiler_table <- function(x, sep = "\t") {
  if (is.character(x) && length(x) == 1L) {
    if (is.na(x) || !nzchar(x) || !file.exists(x) || dir.exists(x)) {
      stop("x must name an existing SigProfiler matrix file.", call. = FALSE)
    }
    if (!is.character(sep) || length(sep) != 1L || is.na(sep)) {
      stop("sep must be a single character string.", call. = FALSE)
    }
    x <- utils::read.table(
      x, header = TRUE, sep = sep, quote = "", comment.char = "",
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }
  if (!is.matrix(x) && !is.data.frame(x)) {
    stop("x must be a file path, matrix, or data frame.", call. = FALSE)
  }
  if (nrow(x) == 0L || ncol(x) == 0L) {
    stop("The SigProfiler matrix must contain rows and columns.", call. = FALSE)
  }
  as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)
}

detect_sigprofiler_type <- function(tab) {
  label_type <- function(labels, axis = FALSE) {
    labels <- trimws(as.character(labels))
    prefixed <- grepl("^[^:]+:", labels)
    contexts <- sub("^[^:]+:", "", labels)
    valid <- contexts %in% context96$context
    if (!any(valid)) return(NULL)
    if (!axis && !all(valid)) {
      # Let the format-specific reader report malformed context labels.
      if (any(prefixed & valid)) return("SBS288")
      return(NULL)
    }
    labels <- labels[valid]
    prefixed <- prefixed[valid]
    if (any(prefixed)) {
      if (!all(prefixed) || any(!grepl("^[UTN]:", labels))) {
        stop("Expected SBS96 contexts or SBS288 U/T/N contexts; mixed or unsupported strand labels were found.",
             call. = FALSE)
      }
      return("SBS288")
    }
    "SBS96"
  }

  # A transposed matrix stores contexts as column names.
  axis_type <- label_type(names(tab), axis = TRUE)
  if (!is.null(axis_type)) return(axis_type)

  # Separate strand fields take precedence over the unprefixed context field.
  strand_names <- tolower(gsub("[^a-z]", "", tolower(names(tab))))
  strand_fields <- which(vapply(tab, function(z) {
    values <- trimws(as.character(z))
    all(values %in% c("U", "T", "N"))
  }, logical(1)))
  declared_strand <- which(strand_names %in%
                             c("strand", "transcriptionstrand", "transcriptionalstrand", "tsb"))
  if (length(declared_strand)) {
    for (i in declared_strand) {
      if (!all(trimws(as.character(tab[[i]])) %in% c("U", "T", "N"))) {
        stop("Only SBS288 U/T/N strand values are supported.", call. = FALSE)
      }
    }
  }
  if (length(strand_fields)) return("SBS288")

  for (column in tab) {
    type <- label_type(column)
    if (!is.null(type)) return(type)
  }
  type <- label_type(rownames(tab))
  if (!is.null(type)) return(type)

  # SBS96 may use separate substitution and trinucleotide columns. The
  # reader validates those fields and reports an error for unrelated tables.
  "SBS96"
}
