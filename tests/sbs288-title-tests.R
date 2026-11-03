library(legoplots)

labels <- unlist(lapply(c("U", "T", "N"), function(s) {
  paste0(s, ":", context96$context)
}), use.names = FALSE)
input <- matrix(seq_len(576), ncol = 2,
                 dimnames = list(labels, c("Sample1", "Sample2")))
strand_titles <- c("Untranscribed", "Transcribed", "Intergenic")

# Check the SBS288 wrapper's titles before rendering: main must title a row,
# not replace each strand heading, and sample selection must preserve order.
capture <- new.env(parent = environment(legoplot3d_sbs288))
capture$legoplot3d_sbs96 <- function(contextdata, sample, nrow, ncol,
                                    main, row_titles, ...) {
  capture$panel_titles <- main
  capture$row_titles <- row_titles
  invisible(NULL)
}
wrapper <- legoplot3d_sbs288
environment(wrapper) <- capture
wrapper(input, sample = "Sample1", main = "Tumor")
stopifnot(identical(capture$panel_titles, strand_titles),
          identical(capture$row_titles, "Tumor"))
wrapper(input, sample = c("Sample2", "Sample1"),
         main = c("Tumor", "Normal"))
stopifnot(identical(capture$panel_titles, rep(strand_titles, 2)),
          identical(capture$row_titles, c("Tumor", "Normal")))
wrapper(input, sample = c("Sample2", "Sample1"))
stopifnot(identical(capture$row_titles, c("Sample2", "Sample1")))
wrapper(input, sample = "Sample1", main = "")
stopifnot(identical(capture$row_titles, ""),
          identical(capture$panel_titles, strand_titles))
bad_title <- tryCatch(wrapper(input, sample = "Sample1", main = c("A", "B")),
                       error = identity)
stopifnot(inherits(bad_title, "error"))

# Each heading is drawn exactly once at the end of its row. Exercise the real
# base graphics path and retain the caller's margins, layout, and text size.
record <- new.env(parent = environment(legoplot3d_sbs96))
record$titles <- character()
record$panels <- list()
record$draw_lego_row_title <- function(title, line) {
  record$titles <- c(record$titles, title)
  record$panels[[length(record$panels) + 1L]] <- graphics::par("mfg")
  legoplots:::draw_lego_row_title(title, line)
}
plotter <- legoplot3d_sbs96
environment(plotter) <- record
profiles <- matrix(seq_len(576), ncol = 6,
                    dimnames = list(context96$context, paste0("Panel", 1:6)))
output <- tempfile(fileext = ".pdf")
grDevices::pdf(output, width = 12, height = 8)
graphics::par(mfrow = c(2, 2), mar = c(2, 2, 3, 2))
before <- graphics::par(c("mfrow", "mar", "oma", "cex", "xpd"))
plotter(profiles, sample = 1:6, nrow = 2, ncol = 3,
         main = rep(strand_titles, 2), row_titles = c("Tumor", "Normal"))
after <- graphics::par(names(before))
stopifnot(identical(record$titles, c("Tumor", "Normal")),
          identical(record$panels[[1]], c(1L, 3L, 2L, 3L)),
          identical(record$panels[[2]], c(2L, 3L, 2L, 3L)),
          isTRUE(all.equal(before, after)))
grDevices::dev.off()
stopifnot(file.info(output)$size > 0)

# The automatic entry point forwards main as the SBS288 group title and
# retains the same strand-specific values and return names as an untitled row.
generic_output <- tempfile(fileext = ".pdf")
result <- legoplot(input, sample = "Sample1", main = "Tumor",
                    outfile = generic_output, width = 400, height = 320)
stopifnot(identical(names(result), strand_titles),
          identical(result$Untranscribed$value, as.numeric(1:96)),
          identical(result$Intergenic$value, as.numeric(193:288)),
          file.info(generic_output)$size > 0)

unlink(c(output, generic_output))
