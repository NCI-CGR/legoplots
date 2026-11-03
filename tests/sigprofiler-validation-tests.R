library(legoplots)

expect_reader_error <- function(expr) {
  result <- tryCatch({
    force(expr)
    NULL
  }, error = identity)
  stopifnot(inherits(result, "error"))
  invisible(result)
}

labels96 <- context96$context
labels288 <- unlist(lapply(c("U", "T", "N"), function(s) {
  paste0(s, ":", labels96)
}), use.names = FALSE)

inputs <- list(
  data.frame(MutationType = labels96, Good = seq_len(96), Bad = seq_len(96)),
  data.frame(MutationType = labels288, Good = seq_len(288), Bad = seq_len(288))
)
readers <- list(read_sigprofiler_sbs96, read_sigprofiler_sbs288)

# An invalid sample column must not disappear while other samples survive.
for (i in seq_along(inputs)) {
  for (bad_value in list(NA_real_, NaN, Inf, "not-a-number")) {
    invalid <- inputs[[i]]
    invalid$Bad[1] <- bad_value
    expect_reader_error(readers[[i]](invalid))
    expect_reader_error(read_sigprofiler(invalid))
  }
  invalid <- inputs[[i]]
  invalid$Bad <- rep(TRUE, nrow(invalid))
  expect_reader_error(readers[[i]](invalid))
  invalid$Bad <- as.list(seq_len(nrow(invalid)))
  expect_reader_error(readers[[i]](invalid))

  # Numeric text and numeric factor labels must preserve their actual values.
  text_input <- inputs[[i]]
  text_input$Bad <- as.character(text_input$Bad)
  factor_input <- inputs[[i]]
  factor_input$Bad <- factor(as.character(factor_input$Bad))
  reference <- readers[[i]](inputs[[i]])
  stopifnot(
    identical(readers[[i]](text_input), reference),
    identical(readers[[i]](factor_input), reference)
  )
}

# Redundant strand fields must agree with complete prefixed labels.
redundant <- data.frame(
  Strand = rep(c("U", "T", "N"), each = 96),
  MutationType = labels288,
  Sample1 = seq_len(288)
)
stopifnot(identical(
  read_sigprofiler(redundant),
  read_sigprofiler_sbs288(redundant[, c("MutationType", "Sample1")])
))
conflicting <- redundant
conflicting$Strand[1] <- "T"
expect_reader_error(read_sigprofiler_sbs288(conflicting))
expect_reader_error(read_sigprofiler_sbs96(conflicting))
expect_reader_error(read_sigprofiler(conflicting))

split <- redundant
split$MutationType <- rep(labels96, 3)
for (prefix in c("U:", "B:")) {
  invalid <- split
  invalid$MutationType[1] <- paste0(prefix, invalid$MutationType[1])
  expect_reader_error(read_sigprofiler_sbs288(invalid))
  expect_reader_error(read_sigprofiler(invalid))
}

# Direct SBS288 import must not silently discard SBS384 B-strand columns.
transposed384 <- matrix(
  1, nrow = 1, ncol = 384,
  dimnames = list("Sample1", c(labels288, paste0("B:", labels96)))
)
expect_reader_error(read_sigprofiler_sbs288(transposed384))
expect_reader_error(read_sigprofiler(transposed384))

# Substitution and trinucleotide reference bases must describe the same event.
split96 <- data.frame(
  MutationType = substr(labels96, 3, 5),
  Trinucleotide = paste0(substr(labels96, 1, 1), substr(labels96, 3, 3),
                         substr(labels96, 7, 7)),
  Sample1 = seq_len(96)
)
split288 <- split96[rep(seq_len(96), 3), ]
rownames(split288) <- NULL
split288$Strand <- rep(c("U", "T", "N"), each = 96)
for (i in seq_along(readers)) {
  input <- list(split96, split288)[[i]]
  stopifnot(nrow(readers[[i]](input)) == c(96L, 288L)[i])
  input$Trinucleotide[1] <- paste0(
    substr(input$Trinucleotide[1], 1, 1), "A",
    substr(input$Trinucleotide[1], 3, 3)
  )
  expect_reader_error(readers[[i]](input))
}
