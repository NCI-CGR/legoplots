#' Read an SBS288 matrix produced by SigProfiler
#'
#' Preserve the untranscribed (U), transcribed (T), and non-transcribed (N)
#' channels. Mutation types can be strand-prefixed labels such as `U:A[C>A]A`
#' in a column or row names, separate strand/context columns, or separate
#' strand, substitution, and trinucleotide columns. Complete transposed
#' matrices with mutation types as columns are also supported.
#'
#' @param x Path to a tab-delimited SBS288 matrix, or a matrix or data frame.
#' @param sep Field separator used when `x` is a path.
#' @return A numeric matrix with 288 named rows, ordered U, T, N and then by
#'   [context96] within each strand. Sample/signature column names are kept.
#'   Duplicate channels are summed; missing channels are zero-filled with a
#'   warning. Use [collapse_sbs288_to_sbs96()] to sum strands explicitly.
#' @examples
#' labels <- unlist(lapply(c("U", "T", "N"), function(s) {
#'   paste0(s, ":", context96$context)
#' }))
#' input <- data.frame(MutationType = labels, Sample1 = seq_along(labels))
#' sbs288 <- read_sigprofiler_sbs288(input)
#' dim(sbs288)
#' @export
read_sigprofiler_sbs288 <- function(x, sep = "\t") {
  if (is.character(x) && length(x) == 1L) {
    if (is.na(x) || !nzchar(x) || !file.exists(x)) {
      stop("x must name an existing SBS288 matrix file.", call. = FALSE)
    }
    x <- utils::read.table(
      x,
      header = TRUE,
      sep = sep,
      quote = "",
      comment.char = "",
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }

  if (!is.matrix(x) && !is.data.frame(x)) {
    stop("contextdata must be an SBS288 file path, matrix, or data frame.",
         call. = FALSE)
  }
  if (nrow(x) == 0L || ncol(x) == 0L) {
    stop("The SBS288 matrix must contain rows and columns.", call. = FALSE)
  }

  tab <- as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)
  strand_fields <- sigprofiler_strand_fields(tab, allowed = c("U", "T", "N"))

  # Accept transposed matrices whose mutation types are columns.
  column_labels <- parse_sbs288_labels(names(tab))
  if (sum(column_labels$valid) == 288L) {
    context_idx <- which(column_labels$valid)
    sample_idx <- setdiff(seq_along(tab), context_idx)
    validate_sigprofiler_transposed_metadata(names(tab)[sample_idx])
    sample_names <- rownames(tab)
    if (length(sample_idx) == 1L && !is.numeric(tab[[sample_idx]])) {
      sample_names <- as.character(tab[[sample_idx]])
    }
    values <- t(coerce_sigprofiler_values(tab[context_idx]))
    colnames(values) <- sample_names
    return(order_sbs288_matrix(
      values,
      strand = column_labels$strand[context_idx],
      context = column_labels$context[context_idx]
    ))
  }

  strand <- NULL
  contexts <- NULL
  metadata <- integer()

  # Prefer a column containing complete strand-prefixed mutation labels.
  for (i in seq_along(tab)) {
    parsed <- parse_sbs288_labels(tab[[i]])
    if (all(parsed$valid)) {
      validate_sigprofiler_context_strands(
        tab[[i]], tab[strand_fields], allowed = c("U", "T", "N")
      )
      strand <- parsed$strand
      contexts <- parsed$context
      metadata <- c(i, strand_fields)
      break
    }
  }

  # Otherwise identify separate strand and SBS96 context columns.
  if (is.null(contexts)) {
    strand_idx <- which(vapply(tab, function(z) {
      values <- trimws(as.character(z))
      length(values) > 0L && all(values %in% c("U", "T", "N"))
    }, logical(1)))
    context_idx <- which(vapply(tab, function(z) {
      values <- canonical_sigprofiler_context(z)
      length(values) > 0L && all(values %in% context96$context)
    }, logical(1)))

    if (length(strand_idx) && length(context_idx)) {
      strand_idx <- strand_idx[1L]
      context_idx <- context_idx[1L]
      validate_sigprofiler_context_strands(
        tab[[context_idx]], tab[strand_fields], allowed = c("U", "T", "N")
      )
      strand <- trimws(as.character(tab[[strand_idx]]))
      contexts <- canonical_sigprofiler_context(tab[[context_idx]])
      metadata <- c(strand_fields, context_idx)
    }
  }

  # Support files with separate strand, substitution, and trinucleotide fields.
  if (is.null(contexts)) {
    strand_idx <- which(vapply(tab, function(z) {
      values <- trimws(as.character(z))
      length(values) > 0L && all(values %in% c("U", "T", "N"))
    }, logical(1)))
    substitution_idx <- which(vapply(tab, function(z) {
      values <- trimws(as.character(z))
      length(values) > 0L && all(grepl("^[CT]>[ACGT]$", values))
    }, logical(1)))
    trinucleotide_idx <- which(vapply(tab, function(z) {
      values <- trimws(as.character(z))
      length(values) > 0L && all(grepl("^[ACGT]{3}$", values))
    }, logical(1)))

    if (length(strand_idx) && length(substitution_idx) &&
        length(trinucleotide_idx)) {
      strand_idx <- strand_idx[1L]
      substitution_idx <- substitution_idx[1L]
      trinucleotide_idx <- trinucleotide_idx[1L]
      strand <- trimws(as.character(tab[[strand_idx]]))
      substitution <- trimws(as.character(tab[[substitution_idx]]))
      trinucleotide <- trimws(as.character(tab[[trinucleotide_idx]]))
      validate_sigprofiler_reference(substitution, trinucleotide)
      contexts <- paste0(
        substr(trinucleotide, 1L, 1L), "[", substitution, "]",
        substr(trinucleotide, 3L, 3L)
      )
      metadata <- c(strand_fields, substitution_idx, trinucleotide_idx)
    }
  }

  # Numeric matrices commonly store prefixed mutation labels as row names.
  if (is.null(contexts) && !is.null(rownames(tab))) {
    parsed <- parse_sbs288_labels(rownames(tab))
    if (all(parsed$valid)) {
      validate_sigprofiler_context_strands(
        rownames(tab), tab[strand_fields], allowed = c("U", "T", "N")
      )
      strand <- parsed$strand
      contexts <- parsed$context
      metadata <- strand_fields
    }
  }

  if (is.null(contexts)) {
    stop(
      "Could not identify U, T, and N SBS288 mutation types. ",
      "Expected labels such as U:A[C>A]A.",
      call. = FALSE
    )
  }

  value_idx <- setdiff(seq_along(tab), metadata)
  if (!length(value_idx)) {
    stop("No numeric sample or signature columns were found.", call. = FALSE)
  }
  values <- coerce_sigprofiler_values(tab[value_idx])
  order_sbs288_matrix(values, strand = strand, context = contexts)
}

parse_sbs288_labels <- function(x) {
  labels <- trimws(as.character(x))
  prefixed <- grepl("^[UTN]:", labels)
  strand <- ifelse(prefixed, substr(labels, 1L, 1L), NA_character_)
  context <- ifelse(prefixed, substring(labels, 3L), NA_character_)
  valid <- prefixed & context %in% context96$context
  list(strand = strand, context = context, valid = valid)
}

order_sbs288_matrix <- function(x, strand, context) {
  if (length(strand) != nrow(x) || length(context) != nrow(x) ||
      any(!strand %in% c("U", "T", "N")) ||
      any(!context %in% context96$context)) {
    stop("The matrix contains mutation types outside SBS288 U/T/N contexts.",
         call. = FALSE)
  }

  keys <- paste0(strand, ":", context)
  collapsed <- rowsum(x, group = keys, reorder = FALSE)
  if (any(!is.finite(collapsed))) {
    stop("Summed SigProfiler values exceed the finite numeric range.", call. = FALSE)
  }
  expected <- unlist(lapply(
    c("U", "T", "N"),
    function(s) paste0(s, ":", context96$context)
  ), use.names = FALSE)
  result <- matrix(
    0,
    nrow = length(expected),
    ncol = ncol(collapsed),
    dimnames = list(expected, colnames(collapsed))
  )
  result[rownames(collapsed), ] <- collapsed

  missing <- setdiff(expected, rownames(collapsed))
  if (length(missing)) {
    warning(length(missing), " SBS288 context(s) were absent and filled with 0.",
            call. = FALSE)
  }
  result
}
