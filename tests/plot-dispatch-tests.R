library(legoplots)

expect_plot_error <- function(expr) {
  result <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(result, "error"))
}

contexts <- context96$context
x <- stats::setNames(seq_len(96), contexts)
matrix96 <- cbind(Sample1 = x, Sample2 = 2 * x)
labels288 <- unlist(lapply(c("U", "T", "N"), function(s) {
  paste0(s, ":", contexts)
}), use.names = FALSE)
matrix288 <- matrix(seq_len(288), ncol = 1,
                     dimnames = list(labels288, "Sample1"))

files <- rep(NA_character_, 6)
for (i in seq_along(files)) files[i] <- tempfile(fileext = ".pdf")

# Generic dispatch preserves both the legacy single-vector return and strand
# channels, including values in shuffled and transposed input matrices.
single <- withVisible(legoplot(x, outfile = files[1], width = 400, height = 320))
stopifnot(!single$visible, identical(single$value$value, as.numeric(x)))
multiple <- legoplot(matrix96, sample = c("Sample2", "Sample1"),
                     outfile = files[2], width = 400, height = 320)
stopifnot(identical(names(multiple), c("Sample2", "Sample1")),
          identical(multiple[[1]]$value, as.numeric(2 * x)))
strand <- legoplot(t(matrix288[288:1, , drop = FALSE]), outfile = files[3],
                   width = 400, height = 320)
stopifnot(identical(names(strand), c("Untranscribed", "Transcribed", "Intergenic")),
          identical(strand[[1]]$value, as.numeric(1:96)),
          identical(strand[[3]]$value, as.numeric(193:288)))
vector288 <- stats::setNames(matrix288[, 1], labels288)
strand_vector <- withVisible(legoplot(vector288[288:1], outfile = files[4],
                                     width = 400, height = 320))
stopifnot(!strand_vector$visible,
          identical(strand_vector$value[[2]]$value, as.numeric(97:192)))

input_file <- tempfile(fileext = ".csv")
utils::write.table(data.frame(MutationType = labels288, matrix288),
                   input_file, sep = ",", quote = FALSE, row.names = FALSE)
strand_file <- legoplot(input_file, sep = ",", sample = "Sample1",
                        outfile = files[5], width = 400, height = 320)
stopifnot(identical(strand_file, strand))
expect_plot_error(legoplot(unname(vector288)))
expect_plot_error(legoplot(vector288, sample = "Sample1"))
unsupported <- vector288
names(unsupported)[1] <- sub("^U:", "B:", names(unsupported)[1])
expect_plot_error(legoplot(unsupported))

# Retain existing calls without duplicating the SBS96 implementation.
stopifnot(identical(legoplot3d, legoplot3d_sbs96))
stopifnot(all(c("legoplot", "legoplot3d_sbs96") %in%
                getNamespaceExports("legoplots")))

# A custom query name should change only the query's generated title; match
# labels and cosine values must still be included in the reference panels.
references <- cbind(Exact = x, Other = rev(x))
rownames(references) <- contexts
capture <- new.env(parent = environment(plot_cosmic_match))
spy <- legoplot3d_sbs96
body(spy) <- quote({
  profiles <- contextdata
  titles <- main
  capture$profiles <- profiles
  capture$titles <- titles
  invisible(NULL)
})
environment(spy) <- capture
capture$capture <- capture
capture$legoplot3d_sbs96 <- spy
wrapper <- plot_cosmic_match
environment(wrapper) <- capture
wrapper(x, n = 2, catalog = references, query_name = "My SBS signature")
stopifnot(identical(capture$titles[1], "My SBS signature"),
          identical(colnames(capture$profiles)[1], "My SBS signature"),
          grepl("1. Exact", capture$titles[2], fixed = TRUE),
          grepl("Cosine = 1.0000", capture$titles[2], fixed = TRUE))
override <- c("Custom query", "Custom reference")
wrapper(x, catalog = references, query_name = "My signature", main = override)
stopifnot(identical(capture$titles, override))
expect_plot_error(wrapper(x, catalog = references, query_name = NA_character_))
expect_plot_error(wrapper(x, catalog = references, query_name = " "))
expect_plot_error(wrapper(x, catalog = references, query_name = c("A", "B")))
result <- plot_cosmic_match(x, catalog = references, query_name = "My signature",
                            outfile = files[6], width = 400, height = 320)
stopifnot(result$signature == "Exact", all(file.info(files)$size > 0))

unlink(c(files, input_file))
