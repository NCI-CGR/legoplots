#' Calculate cosine similarity between two vectors
#'
#' Calculate the cosine of the angle between two finite, nonzero numeric
#' vectors. When names are present, both vectors must have complete, unique
#' names in exactly the same order. Reorder explicitly before calling this
#' function if the names identify equivalent entries in a different order.
#'
#' @param x,y Numeric vectors of the same positive length.
#' @return A number between -1 and 1. Zero vectors are rejected because their
#'   cosine similarity is undefined.
#' @examples
#' cosine_similarity(c(1, 0), c(0, 1))
#' cosine_similarity(c(a = 1, b = 2), c(a = 2, b = 4))
#' @export
cosine_similarity <- function(x, y) {
  valid_vector <- function(z) {
    is.numeric(z) && is.null(dim(z)) && length(z) > 0L && all(is.finite(z))
  }
  if (!valid_vector(x) || !valid_vector(y) || length(x) != length(y)) {
    stop("x and y must be finite numeric vectors of the same positive length.",
         call. = FALSE)
  }
  nx <- names(x)
  ny <- names(y)
  if (!is.null(nx) || !is.null(ny)) {
    valid_names <- function(nm) {
      !is.null(nm) && !anyNA(nm) && all(nzchar(nm)) && !anyDuplicated(nm)
    }
    if (!valid_names(nx) || !valid_names(ny) || !identical(nx, ny)) {
      stop("Named vectors must both have complete, unique names in the same order.",
           call. = FALSE)
    }
  }

  # Scaling before squaring avoids overflow and underflow in the norms.
  sx <- max(abs(x))
  sy <- max(abs(y))
  if (sx == 0 || sy == 0) {
    stop("Cosine similarity is undefined for a zero vector.", call. = FALSE)
  }
  x <- x / sx
  y <- y / sy
  result <- sum((x / sqrt(sum(x * x))) * (y / sqrt(sum(y * y))))
  max(-1, min(1, result))
}

#' Find the closest COSMIC signatures to an SBS96 profile
#'
#' Rank reference signatures by cosine similarity to one SBS96 signature.
#' Context names are matched explicitly before comparison, so input order
#' does not affect the result. All 96 unique contexts must be supplied.
#'
#' With `catalog = NULL`, the default is COSMIC v3.6 SBS GRCh38, as distributed
#' by SigProfilerAssignment v1.1.5 at commit
#' `ff61b0f56d43c916582b7c505ce72364c883dfbd`. [cache_cosmic_catalog()] stores a
#' checksum-verified copy in a persistent user cache during source installation
#' or on first use. Future R sessions reuse it offline. Set `options(legoplots.cosmic_catalog
#' = "/path/to/catalog.txt")` or supply `catalog` to work offline or use a
#' different version, genome build, or exome-normalized catalog. Reference
#' data are not redistributed with this package. COSMIC data-use terms apply.
#'
#' Similarity to a reference profile does not establish its biological cause
#' or estimate contributions from mixtures of signatures.
#'
#' @param contextdata A finite, non-negative, nonzero SBS96 numeric vector of
#'   length 96, or a named SBS288 numeric vector of length 288. SBS288 vectors
#'   are collapsed to SBS96 before matching. SBS96 names may use standard SBS96
#'   notation or `context96$label`. An unnamed SBS96 vector must follow
#'   `context96$context` order.
#' @param n Number of closest reference signatures to return, from 1 through
#'   the number of signatures in `catalog`.
#' @param catalog A tab-delimited reference file, a data frame with one context
#'   column and numeric signature columns, or a numeric matrix whose row names
#'   contain the 96 contexts and whose column names identify signatures.
#' @param verbose Print a message when a named SBS288 vector is collapsed to
#'   SBS96. Defaults to `TRUE`.
#' @return A data frame with `signature` and `cosine_similarity` columns,
#'   ordered by decreasing similarity. Ties retain catalog column order.
#' @references
#' [COSMIC Mutational Signatures](https://cancer.sanger.ac.uk/signatures/)
#'
#' [SigProfilerAssignment reference data](https://github.com/SigProfilerSuite/SigProfilerAssignment/tree/v1.1.5/SigProfilerAssignment/data/Reference_Signatures/GRCh38)
#'
#' [COSMIC terms and conditions](https://www.cosmickb.org/terms/)
#' @examples
#' reference <- cbind(
#'   Example1 = seq_len(96),
#'   Example2 = rev(seq_len(96))
#' )
#' rownames(reference) <- context96$context
#' cosmic_match(reference[, "Example1"], catalog = reference)
#' @export
cosmic_match <- function(contextdata, n = 1L, catalog = NULL, verbose = TRUE) {
  validate_cosmic_verbose(verbose)
  query <- resolve_cosmic_query(contextdata, verbose = verbose)
  validate_cosmic_n(n)
  reference <- resolve_cosmic_catalog(catalog)
  if (n > ncol(reference)) {
    stop("n must be a positive integer no larger than the number of catalog signatures.",
         call. = FALSE)
  }
  scores <- vapply(seq_len(ncol(reference)), function(i) {
    cosine_similarity(query, reference[, i])
  }, numeric(1))
  selected <- order(-scores, seq_along(scores))[seq_len(n)]
  data.frame(
    signature = colnames(reference)[selected],
    cosine_similarity = unname(scores[selected]),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

validate_cosmic_n <- function(n) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) ||
      n < 1L || n != floor(n)) {
    stop("n must be a positive integer.", call. = FALSE)
  }
  invisible(TRUE)
}

validate_cosmic_verbose <- function(verbose) {
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(TRUE)
}

resolve_cosmic_query <- function(contextdata, verbose = TRUE) {
  validate_cosmic_verbose(verbose)
  if (is.numeric(contextdata) && is.null(dim(contextdata)) &&
      length(contextdata) == 288L) {
    contextdata <- collapse_sbs288_to_sbs96(contextdata)
    if (verbose) message("SBS288 is collapsed to SBS96.")
  }
  if (!is.numeric(contextdata) || !is.null(dim(contextdata)) ||
      length(contextdata) != 96L || any(!is.finite(contextdata)) ||
      any(contextdata < 0) || !any(contextdata > 0)) {
    stop("contextdata must be a finite, non-negative, nonzero SBS96 vector of length 96.",
         call. = FALSE)
  }
  nm <- names(contextdata)
  if (!is.null(nm)) {
    idx <- cosmic_context_indices(nm)
    contextdata <- contextdata[match(seq_len(96L), idx)]
  }
  stats::setNames(as.numeric(contextdata), context96$context)
}

cosmic_context_indices <- function(nm) {
  if (length(nm) != 96L || anyNA(nm) || any(!nzchar(nm))) {
    stop("All 96 unique SBS96 context names must be supplied.", call. = FALSE)
  }
  idx <- match(nm, context96$context)
  missing <- is.na(idx)
  idx[missing] <- match(nm[missing], context96$label)
  if (anyNA(idx) || anyDuplicated(idx)) {
    stop("All 96 unique SBS96 context names must be supplied.", call. = FALSE)
  }
  idx
}

resolve_cosmic_catalog <- function(catalog = NULL) {
  if (is.null(catalog)) {
    catalog <- getOption("legoplots.cosmic_catalog")
  }
  if (is.null(catalog)) catalog <- cache_cosmic_catalog()
  if (is.character(catalog) && length(catalog) == 1L && !is.na(catalog)) {
    if (!file.exists(catalog)) {
      stop("catalog must name an existing reference file.", call. = FALSE)
    }
    catalog <- utils::read.table(
      catalog, header = TRUE, sep = "\t", quote = "", comment.char = "",
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }
  if ((!is.matrix(catalog) && !is.data.frame(catalog)) ||
      nrow(catalog) != 96L || ncol(catalog) < 1L) {
    stop("catalog must contain all 96 SBS96 contexts and at least one signature.",
         call. = FALSE)
  }
  if (is.data.frame(catalog)) {
    context_column <- which(vapply(catalog, function(z) {
      labels <- as.character(z)
      all(labels %in% c(context96$context, context96$label))
    }, logical(1)))
    if (length(context_column)) {
      context_column <- context_column[1L]
      context_names <- as.character(catalog[[context_column]])
      catalog <- catalog[-context_column]
    } else {
      context_names <- rownames(catalog)
    }
    if (!ncol(catalog) || !all(vapply(catalog, is.numeric, logical(1)))) {
      stop("Every catalog signature column must be numeric.", call. = FALSE)
    }
    catalog <- as.matrix(catalog)
    rownames(catalog) <- context_names
  }
  if (!is.numeric(catalog) || any(!is.finite(catalog)) || any(catalog < 0) ||
      any(colSums(catalog > 0) == 0L)) {
    stop("Catalog signatures must be finite, non-negative, and nonzero.",
         call. = FALSE)
  }
  indices <- cosmic_context_indices(rownames(catalog))
  signature_names <- colnames(catalog)
  if (is.null(signature_names) || anyNA(signature_names) ||
      any(!nzchar(signature_names)) || anyDuplicated(signature_names)) {
    stop("Catalog columns must have complete, unique signature names.", call. = FALSE)
  }
  catalog <- catalog[match(seq_len(96L), indices), , drop = FALSE]
  rownames(catalog) <- context96$context
  catalog
}
