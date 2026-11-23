#' Plot COSMIC reference signatures by name
#'
#' Draw one or more SBS96 reference signatures as lego plots. Signature names
#' are used as titles and the base-substitution color legend is shown by default.
#' Uses the same cached COSMIC v3.6 SBS GRCh38 reference and
#' `legoplots.cosmic_catalog` option as [cosmic_match()].
#'
#' @param signatures A non-empty character vector of signature names, matching
#'   catalog column names exactly, such as `"SBS1"` or `c("SBS1", "SBS4")`.
#' @param catalog A COSMIC SBS96 catalog accepted by [cosmic_match()]. With
#'   `NULL`, use the configured catalog or the verified local cache, downloading
#'   the pinned reference if needed.
#' @param main Plot title(s), defaulting to the selected signature names. Supply
#'   one title to reuse or one per signature. Use `""` to hide titles.
#' @param legend Draw the base-substitution color legend. Defaults to `TRUE`.
#' @param labels Draw the axis labels. Defaults to `TRUE`.
#' @param ... Additional arguments passed to [legoplot()], such as `colors`,
#'   `ncol`, `free_z`, and `outfile`.
#' @return For one signature, the computed layout data frame. For multiple
#'   signatures, a named list of layout data frames. Returned invisibly.
#' @seealso [cache_cosmic_catalog()], [plot_cosmic_match()]
#' @examples
#' # A small custom reference catalog for an offline example.
#' references <- cbind(ExampleA = seq_len(96), ExampleB = rev(seq_len(96)))
#' rownames(references) <- context96$context
#' plot_cosmic("ExampleA", catalog = references)
#' \dontrun{
#' plot_cosmic("SBS1")
#' plot_cosmic(c("SBS1", "SBS4"), ncol = 2, outfile = "references.pdf")
#' }
#' @export
plot_cosmic <- function(signatures, catalog = NULL, main = signatures,
                        legend = TRUE, labels = TRUE, ...) {
  if (!is.character(signatures) || !is.null(dim(signatures)) ||
      !length(signatures) || anyNA(signatures) ||
      any(!nzchar(trimws(signatures)))) {
    stop("signatures must be a non-empty character vector of signature names.",
         call. = FALSE)
  }
  legoplot(resolve_cosmic_catalog(catalog), sample = signatures,
           legend = legend, labels = labels, main = main, ...)
}
