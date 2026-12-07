library(legoplots)

assert_error <- function(expr) {
  result <- tryCatch({
    force(expr)
    NULL
  }, error = identity)
  stopifnot(inherits(result, "error"))
  invisible(result)
}

assert_equal <- function(x, y) {
  stopifnot(isTRUE(all.equal(x, y, tolerance = 1e-12)))
}

required_exports <- c(
  "read_sigprofiler_sbs288", "read_sigprofiler", "collapse_sbs288_to_sbs96",
  "cosine_similarity", "cosmic_match", "plot_cosmic_match"
)
stopifnot(all(required_exports %in% getNamespaceExports("legoplots")))

contexts <- context96$context
labels288 <- unlist(lapply(c("U", "T", "N"), function(strand) {
  paste0(strand, ":", contexts)
}), use.names = FALSE)
catalog96 <- data.frame(
  MutationType = contexts,
  `Sample-1` = seq_len(96),
  `Sample 2` = 2 * seq_len(96),
  check.names = FALSE
)
catalog288 <- data.frame(
  MutationType = labels288,
  `Sample-1` = seq_len(288),
  `Sample 2` = 2 * seq_len(288),
  check.names = FALSE
)
matrix96 <- read_sigprofiler_sbs96(catalog96)
matrix288 <- read_sigprofiler_sbs288(catalog288)
assert_equal(read_sigprofiler(catalog96), matrix96)
assert_equal(read_sigprofiler(catalog288), matrix288)
assert_equal(read_sigprofiler(matrix96), matrix96)
assert_equal(read_sigprofiler(matrix288), matrix288)
assert_equal(read_sigprofiler(t(matrix96)), matrix96)
assert_equal(read_sigprofiler(t(matrix288)), matrix288)

# Strand and context fields must be detected before the SBS96 reader can
# accidentally sum the strand information away.
split288 <- data.frame(
  Strand = rep(c("U", "T", "N"), each = 96),
  MutationType = rep(contexts, 3),
  `Sample-1` = seq_len(288),
  `Sample 2` = 2 * seq_len(288),
  check.names = FALSE
)
assert_equal(read_sigprofiler(split288), matrix288)

input_files <- c(tempfile(fileext = ".txt"), tempfile(fileext = ".txt"))
utils::write.table(catalog96, input_files[1], sep = "\t", quote = FALSE,
                   row.names = FALSE)
utils::write.table(catalog288, input_files[2], sep = "\t", quote = FALSE,
                   row.names = FALSE)
assert_equal(read_sigprofiler(input_files[1]), matrix96)
assert_equal(read_sigprofiler(input_files[2]), matrix288)
assert_error(read_sigprofiler(data.frame(MutationType = "not an SBS context", Sample1 = 1)))
unsupported384 <- data.frame(
  MutationType = c(labels288, paste0("B:", contexts)),
  Sample1 = rep(1, 384)
)
assert_error(read_sigprofiler(unsupported384))
mixed_labels <- catalog288
mixed_labels$MutationType[1] <- contexts[1]
assert_error(read_sigprofiler(mixed_labels))

expected96 <- matrix(
  c(seq_len(96) + 97:192 + 193:288,
    2 * (seq_len(96) + 97:192 + 193:288)),
  nrow = 96,
  dimnames = list(contexts, colnames(matrix288))
)
collapsed96 <- collapse_sbs288_to_sbs96(matrix288)
assert_equal(collapsed96, expected96)
assert_equal(colSums(collapsed96), colSums(matrix288))
assert_equal(collapse_sbs288_to_sbs96(matrix288[288:1, , drop = FALSE]), expected96)
assert_equal(collapse_sbs288_to_sbs96(catalog288), expected96)
assert_equal(collapse_sbs288_to_sbs96(input_files[2]), expected96)
vector288 <- stats::setNames(matrix288[, 1], rownames(matrix288))
assert_equal(collapse_sbs288_to_sbs96(vector288), expected96[, 1])
assert_equal(collapse_sbs288_to_sbs96(vector288[288:1]), expected96[, 1])
assert_error(collapse_sbs288_to_sbs96(unname(vector288)))
assert_error(collapse_sbs288_to_sbs96(matrix96))

# Cosine is invariant to magnitude, including numbers whose unscaled dot
# products would overflow or underflow.
assert_equal(cosine_similarity(c(1, 2), c(2, 4)), 1)
assert_equal(cosine_similarity(c(1, 0), c(0, 1)), 0)
assert_equal(cosine_similarity(c(1, 0), c(-1, 0)), -1)
assert_equal(cosine_similarity(c(1e300, 2e300), c(1e300, 2e300)), 1)
assert_equal(cosine_similarity(c(1e-300, 2e-300), c(1e-300, 2e-300)), 1)
named_x <- c(first = 1, second = 2)
named_y <- c(first = 2, second = 4)
assert_equal(cosine_similarity(named_x, named_y), 1)
assert_error(cosine_similarity(named_x, named_y[2:1]))
assert_error(cosine_similarity(named_x, unname(named_y)))
assert_error(cosine_similarity(c(a = 1, a = 2), c(a = 1, a = 2)))
assert_error(cosine_similarity(stats::setNames(c(1, 2), c("", "second")), named_y))
assert_error(cosine_similarity(c(1, 2), 1))
assert_error(cosine_similarity(numeric(), numeric()))
assert_error(cosine_similarity(c(0, 0), c(1, 2)))
assert_error(cosine_similarity(c(NA_real_, 1), c(1, 2)))
assert_error(cosine_similarity(c(Inf, 1), c(1, 2)))
assert_error(cosine_similarity(c("1", "2"), c(1, 2)))
assert_error(cosine_similarity(matrix(c(1, 2), nrow = 1), c(1, 2)))

# A synthetic catalog gives known rankings without needing network access.
query <- stats::setNames(c(100, rep(0, 95)), contexts)
references <- cbind(
  Exact = c(2, rep(0, 95)),
  Mixed = c(1, 1, rep(0, 94)),
  Orthogonal = c(0, 1, rep(0, 94))
)
rownames(references) <- contexts
best <- cosmic_match(query, catalog = references)
stopifnot(
  identical(names(best), c("signature", "cosine_similarity")),
  nrow(best) == 1L,
  best$signature == "Exact"
)
assert_equal(best$cosine_similarity, 1)
ranked <- cosmic_match(query, n = 3, catalog = references)
stopifnot(identical(ranked$signature, c("Exact", "Mixed", "Orthogonal")))
assert_equal(ranked$cosine_similarity, c(1, 1 / sqrt(2), 0))
assert_equal(cosmic_match(query[96:1], n = 3, catalog = references[96:1, ]), ranked)
assert_equal(cosmic_match(stats::setNames(query, context96$label), catalog = references), best)
tied_references <- cbind(Second = references[, 1], First = references[, 1])
stopifnot(identical(cosmic_match(query, n = 2, catalog = tied_references)$signature,
                    c("Second", "First")))

query288 <- stats::setNames(rep(query, 3), labels288)
message_output <- capture.output(
  matched288 <- cosmic_match(query288, catalog = references, verbose = TRUE),
  type = "message"
)
stopifnot(any(grepl("SBS288 is collapsed to SBS96", message_output, fixed = TRUE)))
assert_equal(matched288, cosmic_match(collapse_sbs288_to_sbs96(query288),
                                      catalog = references, verbose = FALSE))
silent_output <- capture.output(
  cosmic_match(query288, catalog = references, verbose = FALSE),
  type = "message"
)
stopifnot(length(silent_output) == 0L)
assert_error(cosmic_match(query, catalog = references, verbose = NA))

plot_capture <- new.env(parent = environment(plot_cosmic_match))
plot_capture$legoplot3d_sbs96 <- function(...) invisible(NULL)
plot_wrapper <- plot_cosmic_match
environment(plot_wrapper) <- plot_capture
plot_message <- capture.output(
  plot_wrapper(query288, catalog = references, verbose = TRUE),
  type = "message"
)
stopifnot(any(grepl("SBS288 is collapsed to SBS96", plot_message, fixed = TRUE)))
plot_silent <- capture.output(
  plot_wrapper(query288, catalog = references, verbose = FALSE),
  type = "message"
)
stopifnot(length(plot_silent) == 0L)

local({
  old_options <- options(legoplots.cosmic_catalog = references)
  on.exit(options(old_options))
  assert_equal(cosmic_match(query), best)
})

references_file <- tempfile(fileext = ".txt")
utils::write.table(data.frame(MutationType = contexts, references, check.names = FALSE),
                   references_file, sep = "\t", quote = FALSE, row.names = FALSE)
assert_equal(cosmic_match(query, catalog = references_file), best)
assert_error(cosmic_match(query, n = 0, catalog = references))
assert_error(cosmic_match(query, n = 1.5, catalog = references))
assert_error(cosmic_match(query, n = 4, catalog = references))
assert_error(cosmic_match(query, n = .Machine$double.xmax, catalog = references))
assert_error(cosmic_match(query, catalog = references[-1, ]))
assert_error(cosmic_match(query, catalog = references * 0))
assert_error(cosmic_match(query[-1], catalog = references))
assert_error(cosmic_match(query * 0, catalog = references))
assert_error(cosmic_match(replace(query, 1, -1), catalog = references))
assert_error(plot_cosmic_match(query, catalog = references, free_z = TRUE, zmax = 1))
assert_error(plot_cosmic_match(query, catalog = references, unsupported_option = TRUE))

# Inspect the public plot wrapper's handoff without changing its namespace.
# Raw counts and reference probabilities need the same normalization for a
# valid visual comparison.
captured_plot <- new.env(parent = environment(plot_cosmic_match))
captured_plot$legoplot3d_sbs96 <- function(contextdata, ...) {
  captured_plot$profiles <- contextdata
  captured_plot$options <- list(...)
  invisible(NULL)
}
capture_wrapper <- plot_cosmic_match
environment(capture_wrapper) <- captured_plot
capture_wrapper(query, n = 2, catalog = references)
assert_equal(unname(colSums(captured_plot$profiles)), rep(1, 3))
assert_equal(unname(captured_plot$profiles[, 1]), c(1, rep(0, 95)))
assert_equal(unname(captured_plot$profiles[, 3]), c(0.5, 0.5, rep(0, 94)))
stopifnot(identical(captured_plot$options$free_z, FALSE),
          identical(captured_plot$options$nrow, 1L),
          identical(captured_plot$options$ncol, 3L))

grid_capture <- new.env(parent = environment(plot_cosmic_match))
grid_capture$legoplot3d_sbs96 <- function(contextdata, ...) {
  grid_capture$options <- list(...)
  invisible(NULL)
}
grid_wrapper <- plot_cosmic_match
environment(grid_wrapper) <- grid_capture
grid_wrapper(query, n = 2, catalog = references, nrow = 2, ncol = 2)
stopifnot(identical(grid_capture$options$nrow, 2),
          identical(grid_capture$options$ncol, 2))
grid_wrapper(query, n = 2, catalog = references, nrow = 3)
stopifnot(identical(grid_capture$options$nrow, 3),
          is.null(grid_capture$options$ncol))

plot_file <- tempfile(fileext = ".pdf")
plot_result <- withVisible(plot_cosmic_match(
  query, n = 2, catalog = references, outfile = plot_file,
  width = 400, height = 320, res = 100
))
stopifnot(
  !plot_result$visible,
  file.exists(plot_file),
  file.info(plot_file)$size > 0,
  rawToChar(readBin(plot_file, "raw", n = 4L)) == "%PDF"
)
assert_equal(plot_result$value, ranked[1:2, , drop = FALSE])

device_file <- tempfile(fileext = ".pdf")
grDevices::pdf(device_file, width = 12, height = 5)
graphics::par(mfrow = c(2, 1), mar = c(2, 2, 2, 2))
old_mar <- graphics::par("mar")
old_mfrow <- graphics::par("mfrow")
for (free_z in c(FALSE, TRUE)) {
  result <- plot_cosmic_match(query, n = 2, catalog = references, free_z = free_z)
  assert_equal(result, ranked[1:2, , drop = FALSE])
  assert_equal(graphics::par("mar"), old_mar)
  assert_equal(graphics::par("mfrow"), old_mfrow)
}
grDevices::dev.off()

unlink(c(input_files, references_file, plot_file, device_file))
