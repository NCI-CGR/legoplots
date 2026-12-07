#' Compare a signature with its closest COSMIC SBS96 matches
#'
#' Plot the query signature followed by its closest COSMIC profiles as
#' side-by-side lego plots. Every profile is normalized to sum to one and
#' all panels use a shared vertical scale by default. Set `free_z = TRUE` for
#' a separate scale per panel. Panel titles report each match's rank, name,
#' and cosine similarity.
#'
#' @param contextdata A numeric SBS96 signature vector or a named SBS288 vector.
#'   SBS288 vectors are collapsed to SBS96 before plotting. Named SBS96 vectors
#'   may use SBS96 contexts or the expanded labels in [context96]. Unnamed SBS96
#'   vectors must follow `context96$context` order. All 96 contexts are required.
#' @param n Number of closest matches to plot, defaulting to one.
#' @param catalog A COSMIC SBS96 catalog accepted by [cosmic_match()].
#' @param query_name Title of the query panel, defaulting to `"Query"`.
#'   A `main` argument in `...` overrides all automatically generated titles.
#' @param verbose Print a message when a named SBS288 vector is collapsed to
#'   SBS96. Defaults to `TRUE`.
#' @param ... Named arguments passed to [legoplot3d_sbs96()], such as `colors`,
#'   `labels`, `outfile`, `width`, `height`, `main`, and `free_z`. `width` and
#'   `height` are per-panel dimensions. `free_z` defaults to `FALSE`; set it to
#'   `TRUE` for independent vertical scales. Cannot combine `free_z = TRUE`
#'   with `zmax`. Use `nrow` and `ncol` to control the panel grid. The default
#'   is one row with one column per panel.
#' @return The matching data frame returned by [cosmic_match()], invisibly.
#' @examples
#' # A small custom reference catalog for an offline comparison.
#' references <- cbind(
#'   ExampleA = seq_len(96),
#'   ExampleB = rev(seq_len(96))
#' )
#' rownames(references) <- context96$context
#' query <- references[, "ExampleA"]
#' plot_cosmic_match(query, catalog = references, query_name = "My signature")
#' @export
plot_cosmic_match <- function(contextdata, n = 1, catalog = NULL,
                                query_name = "Query", verbose = TRUE, ...) {
  if (!is.character(query_name) || length(query_name) != 1L ||
      is.na(query_name) || !nzchar(trimws(query_name))) {
    stop("query_name must be one non-empty character string.", call. = FALSE)
  }
  dots <- list(...)
  dot_names <- names(dots)
  if (length(dots) &&
      (is.null(dot_names) || anyNA(dot_names) || any(!nzchar(dot_names)) ||
       anyDuplicated(dot_names))) {
    stop("Arguments in ... must have unique, non-empty names.", call. = FALSE)
  }
  controlled <- c("contextdata", "sample")
  supported <- union(
    setdiff(names(formals(legoplot3d_sbs96)), controlled),
    c("nrow", "ncol")
  )
  invalid <- setdiff(dot_names, supported)
  if (length(invalid)) {
    stop("Unsupported or controlled plotting argument(s): ",
         paste(invalid, collapse = ", "), ".", call. = FALSE)
  }

  validate_cosmic_verbose(verbose)
  query <- resolve_cosmic_query(contextdata, verbose = verbose)
  validate_cosmic_n(n)
  references <- resolve_cosmic_catalog(catalog)
  matches <- cosmic_match(query, n = n, catalog = references, verbose = FALSE)

  profiles <- cbind(query, references[, matches$signature, drop = FALSE])
  # Scaling by each column's maximum avoids overflow for large counts.
  for (i in seq_len(ncol(profiles))) {
    profile <- profiles[, i] / max(profiles[, i])
    profiles[, i] <- profile / sum(profile)
  }
  colnames(profiles) <- make.unique(c(query_name, matches$signature))

  titles <- c(
    query_name,
    sprintf("%d. %s\nCosine = %.4f", seq_len(nrow(matches)),
            matches$signature, matches$cosine_similarity)
  )
  defaults <- list(main = titles, zsub = "Proportion", free_z = FALSE)
  if (!any(c("nrow", "ncol") %in% dot_names)) {
    defaults$nrow <- 1L
    defaults$ncol <- ncol(profiles)
  }
  plot_args <- c(
    list(contextdata = profiles, sample = seq_len(ncol(profiles))),
    defaults[setdiff(names(defaults), dot_names)],
    dots
  )
  do.call(legoplot3d_sbs96, plot_args)
  invisible(matches)
}
