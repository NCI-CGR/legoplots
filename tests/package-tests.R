library(legoplots)

expect_error <- function(expr, pattern = NULL) {
  error <- tryCatch({
    force(expr)
    NULL
  }, error = identity)
  stopifnot(inherits(error, "error"))
  if (!is.null(pattern)) stopifnot(grepl(pattern, conditionMessage(error)))
  invisible(error)
}

stopifnot(
  is.data.frame(context96),
  nrow(context96) == 96L,
  identical(lego_palette(), lego_palette("sanger")),
  identical(formals(legoplot3d_sbs96)$colors, "sanger"),
  identical(formals(animate_legoplot3d)$colors, "sanger"),
  identical(names(lego_palette("mike")),
            c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"))
)
expect_error(lego_palette(c(rep("black", 5), "not-a-color")), "invalid")

values <- stats::setNames(seq_len(96) / 96, context96$context)
layout <- compute_lego_layout(values)

stopifnot(
  nrow(layout) == 96L,
  identical(layout$value, unname(values)),
  all(layout$row %in% seq_len(8L)),
  all(layout$col %in% seq_len(12L))
)

shuffled <- values[rev(seq_along(values))]
stopifnot(identical(compute_lego_layout(shuffled)$value, unname(values)))

partial_names <- values
names(partial_names)[1] <- ""
expect_error(resolve_context_values(partial_names), "completely named")
expect_error(resolve_context_values(replace(values, 1, NA_real_)), "must not contain")
expect_error(resolve_context_values(replace(values, 1, -1)), "negative")
expect_error(resolve_context_values(stats::setNames(values, rep(context96$context[1], 96))),
             "duplicate")

# SigProfiler context-by-sample format, including file input.
sigprofiler <- data.frame(
  `Mutation Types` = context96$context,
  Sample1 = seq_len(96),
  Sample2 = seq_len(96) * 2,
  check.names = FALSE
)
sigprofiler_matrix <- read_sigprofiler_sbs96(sigprofiler)
stopifnot(
  identical(dim(sigprofiler_matrix), c(96L, 2L)),
  identical(rownames(sigprofiler_matrix), context96$context),
  identical(unname(sigprofiler_matrix[, "Sample1"]), as.numeric(seq_len(96)))
)

sigprofiler_file <- tempfile(fileext = ".txt")
utils::write.table(sigprofiler, sigprofiler_file, sep = "\t", row.names = FALSE,
                   quote = FALSE)
stopifnot(identical(read_sigprofiler_sbs96(sigprofiler_file), sigprofiler_matrix))
expect_error(legoplot3d_sbs96(sigprofiler_matrix), "multiple columns")
expect_error(
  legoplot3d_sbs96(sigprofiler_matrix, sample = c("Sample1", "missing")),
  "missing"
)

# Separate mutation/trinucleotide fields used by some MatrixGenerator outputs.
split_format <- data.frame(
  MutationType = sub(".*\\[([CT]>[ACGT])\\].*", "\\1", context96$context),
  Trinucleotide = paste0(substr(context96$context, 1, 1),
                         substr(context96$context, 3, 3),
                         substr(context96$context, 7, 7)),
  Sample1 = seq_len(96),
  check.names = FALSE
)
stopifnot(identical(read_sigprofiler_sbs96(split_format),
                    sigprofiler_matrix[, "Sample1", drop = FALSE]))

# Strand-aware contexts are collapsed by summing strands.
strand_format <- data.frame(
  MutationType = c(paste0("T:", context96$context), paste0("U:", context96$context)),
  Sample1 = c(rep(1, 96), rep(2, 96)),
  check.names = FALSE
)
strand_matrix <- read_sigprofiler_sbs96(strand_format)
stopifnot(all(strand_matrix[, 1] == 3))

# A transposed matrix with samples in rows is accepted.
transposed <- as.data.frame(t(sigprofiler_matrix), check.names = FALSE)
stopifnot(identical(read_sigprofiler_sbs96(transposed), sigprofiler_matrix))

# Raster and vector devices all produce non-empty files.
png_file <- tempfile(fileext = ".png")
pdf_file <- tempfile(fileext = ".pdf")
svg_file <- tempfile(fileext = ".svg")
result <- legoplot3d_sbs96(values, outfile = png_file, width = 500, height = 400)
legoplot3d_sbs96(sigprofiler_matrix, sample = "Sample1", outfile = pdf_file,
           width = 500, height = 400)
multi_pdf_file <- tempfile(fileext = ".pdf")
multi_result <- legoplot3d_sbs96(
  sigprofiler_matrix,
  sample = c("Sample2", "Sample1"),
  outfile = multi_pdf_file,
  width = 500,
  height = 400,
  ncol = 1
)
free_z_pdf_file <- tempfile(fileext = ".pdf")
legoplot3d_sbs96(
  sigprofiler_matrix,
  sample = c("Sample1", "Sample2"),
  free_z = TRUE,
  outfile = free_z_pdf_file,
  width = 500,
  height = 400
)
stopifnot(
  file.exists(png_file), file.info(png_file)$size > 0,
  file.exists(pdf_file), file.info(pdf_file)$size > 0,
  file.exists(multi_pdf_file), file.info(multi_pdf_file)$size > 0,
  file.exists(free_z_pdf_file), file.info(free_z_pdf_file)$size > 0,
  rawToChar(readBin(pdf_file, "raw", n = 4L)) == "%PDF",
  rawToChar(readBin(multi_pdf_file, "raw", n = 4L)) == "%PDF",
  nrow(result) == 96L,
  is.list(multi_result),
  identical(names(multi_result), c("Sample2", "Sample1")),
  identical(multi_result$Sample2$value, as.numeric(seq_len(96) * 2)),
  identical(multi_result$Sample1$value, as.numeric(seq_len(96)))
)
stopifnot(
  identical(legoplots:::resolve_panel_grid(5L), c(nrow = 1L, ncol = 5L)),
  identical(legoplots:::resolve_panel_grid(5L, ncol = 2L),
            c(nrow = 3, ncol = 2L)),
  identical(legoplots:::resolve_panel_grid(5L, nrow = 2L),
            c(nrow = 2L, ncol = 3))
)
expect_error(
  legoplot3d_sbs96(sigprofiler_matrix, sample = c("Sample1", "Sample2"),
             nrow = 1, ncol = 1),
  "enough panels"
)
expect_error(
  legoplot3d_sbs96(sigprofiler_matrix, sample = c("Sample1", "Sample2"),
             free_z = TRUE, zmax = 100),
  "cannot be supplied"
)
expect_error(legoplot3d_sbs96(values, free_z = NA), "TRUE or FALSE")
svg_available <- tryCatch({
  suppressWarnings(legoplot3d_sbs96(values, outfile = svg_file, width = 500, height = 400))
  file.exists(svg_file)
}, error = function(e) FALSE)
if (svg_available) {
  stopifnot(any(grepl("<svg", readLines(svg_file, n = 10L, warn = FALSE))))
}
expect_error(legoplot3d_sbs96(values, outfile = tempfile(fileext = ".jpg")), "extension")

# Plotting on the current device does not change its graphics parameters.
device_file <- tempfile(fileext = ".pdf")
grDevices::pdf(device_file)
old_mar <- graphics::par("mar")
legoplot3d_sbs96(values, main = "Compact title", main_line = -1,
           mar = c(1, 1, 3, 1))
stopifnot(identical(graphics::par("mar"), old_mar))
grDevices::dev.off()
expect_error(legoplot3d_sbs96(values, mar = c(1, 1, 1)), "four non-negative")
expect_error(legoplot3d_sbs96(values, main_line = Inf), "one finite")

# SBS288 input is split into U, T, and N panels in that order.
sbs288_labels <- unlist(lapply(
  c("U", "T", "N"),
  function(strand) paste0(strand, ":", context96$context)
), use.names = FALSE)
sbs288 <- data.frame(
  MutationType = sbs288_labels,
  Sample1 = seq_len(288),
  Sample2 = seq_len(288) * 2,
  check.names = FALSE
)
sbs288_file <- tempfile(fileext = ".txt")
utils::write.table(sbs288, sbs288_file, sep = "\t", row.names = FALSE,
                   quote = FALSE)
sbs288_png <- tempfile(fileext = ".png")
sbs288_result <- legoplot3d_sbs288(
  sbs288_file,
  sample = "Sample1",
  outfile = sbs288_png,
  width = 400,
  height = 320
)
stopifnot(
  identical(names(sbs288_result),
            c("Untranscribed", "Transcribed", "Intergenic")),
  identical(sbs288_result$Untranscribed$value, as.numeric(seq_len(96))),
  identical(sbs288_result$Transcribed$value, as.numeric(97:192)),
  identical(sbs288_result$Intergenic$value, as.numeric(193:288)),
  file.exists(sbs288_png),
  file.info(sbs288_png)$size > 0
)

# Multiple samples occupy rows, with U, T, and N as columns.
sbs288_multi_png <- tempfile(fileext = ".png")
sbs288_multi_result <- legoplot3d_sbs288(
  sbs288,
  sample = c("Sample2", "Sample1"),
  outfile = sbs288_multi_png,
  width = 300,
  height = 240
)
stopifnot(
  identical(
    names(sbs288_multi_result),
    c("Sample2: Untranscribed", "Sample2: Transcribed", "Sample2: Intergenic",
      "Sample1: Untranscribed", "Sample1: Transcribed", "Sample1: Intergenic")
  ),
  identical(sbs288_multi_result[["Sample2: Untranscribed"]]$value,
            as.numeric(seq_len(96) * 2)),
  identical(sbs288_multi_result[["Sample1: Intergenic"]]$value,
            as.numeric(193:288)),
  file.exists(sbs288_multi_png),
  file.info(sbs288_multi_png)$size > 0
)

# Separate strand and context fields produce the same ordered matrix.
sbs288_split <- data.frame(
  Strand = rep(c("U", "T", "N"), each = 96),
  MutationType = rep(context96$context, 3),
  Sample1 = seq_len(288),
  check.names = FALSE
)
stopifnot(identical(
  legoplots:::read_sigprofiler_sbs288(sbs288_split),
  legoplots:::read_sigprofiler_sbs288(sbs288[, c("MutationType", "Sample1")])
))
sbs288_matrix <- legoplots:::read_sigprofiler_sbs288(
  sbs288[, c("MutationType", "Sample1", "Sample2")]
)
stopifnot(identical(
  legoplots:::read_sigprofiler_sbs288(
    as.data.frame(t(sbs288_matrix), check.names = FALSE)
  ),
  sbs288_matrix
))
expect_error(legoplot3d_sbs288(sbs288), "multiple columns")

# Consecutive calls advance through a base-R multi-panel layout.
mfrow_file <- tempfile(fileext = ".pdf")
grDevices::pdf(mfrow_file)
graphics::par(mfrow = c(1, 2))
legoplot3d_sbs96(values)
first_panel <- graphics::par("mfg")
legoplot3d_sbs96(values * 2)
second_panel <- graphics::par("mfg")
stopifnot(
  identical(first_panel, c(1L, 1L, 1L, 2L)),
  identical(second_panel, c(1L, 2L, 1L, 2L))
)
grDevices::dev.off()

# Animation path and argument validation do not require a GIF encoder.
camera <- legoplots:::orbit_camera_path(8L, 45, 35, 15, 7)
stopifnot(
  identical(dim(camera), c(8L, 2L)),
  max(camera$azimuth) <= 60,
  min(camera$azimuth) >= 30,
  max(camera$elevation) <= 42,
  min(camera$elevation) >= 28
)

# World-z lines and bar edges remain parallel at every animation angle.
for (i in seq_len(nrow(camera))) {
  vertical <- legoplots:::iso_project(
    x = c(4, 4), y = c(6, 6), z = c(0, 3),
    elevation = camera$elevation[i], azimuth = camera$azimuth[i]
  )
  stopifnot(
    abs(diff(vertical$sx)) < sqrt(.Machine$double.eps),
    abs(diff(vertical$sy) - 3 * cos(camera$elevation[i] * pi / 180)) <
      sqrt(.Machine$double.eps)
  )
}

expect_error(
  animate_legoplot3d(values, outfile = tempfile(fileext = ".png")),
  "gif extension"
)

gif_file <- tempfile(fileext = ".gif")
if (requireNamespace("gifski", quietly = TRUE)) {
  animate_legoplot3d(
    values,
    outfile = gif_file,
    n_frames = 3L,
    fps = 3,
    width = 300,
    height = 240,
    res = 72,
    progress = FALSE
  )
  stopifnot(
    file.exists(gif_file),
    file.info(gif_file)$size > 0,
    rawToChar(readBin(gif_file, "raw", n = 6L)) %in% c("GIF87a", "GIF89a")
  )
}

unlink(c(sigprofiler_file, png_file, pdf_file, multi_pdf_file, free_z_pdf_file,
         svg_file, device_file, mfrow_file, gif_file, sbs288_file, sbs288_png,
         sbs288_multi_png))
