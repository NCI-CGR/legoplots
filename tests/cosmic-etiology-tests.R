library(legoplots)

local({
  root <- tempfile("legoplots_etiology_tests_")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE, force = TRUE), add = TRUE)
  error <- function(expr) {
    condition <- tryCatch({ force(expr); NULL }, error = identity)
    stopifnot(inherits(condition, "error"))
  }
  namespace <- asNamespace("legoplots")
  parse <- get("parse_cosmic_etiology", namespace)
  write_table <- get("write_cosmic_etiology_table", namespace)

  # A tiny synthetic HTML fixture exercises the official page structure
  # without redistributing COSMIC annotation data or accessing the network.
  html <- paste0(
    '<h1>Human Cancer Signatures</h1><span>Version 3.6</span>',
    '<a href="/signatures/sbs/sbs1/"><h4 style="margin:0">SBS1</h4>',
    '<p><strong>Proposed Aetiology</strong><br>Example &amp; process &#49;</p></a>',
    '<a href="/signatures/sbs/sbs40a/"><h4>SBS40a</h4>',
    '<p><strong>Proposed Aetiology</strong><br>Unknown</p></a>'
  )
  annotations <- parse(html, "SBS")
  stopifnot(nrow(annotations) == 2L,
            annotations$proposed_etiology[1] == "Example & process 1",
            annotations$cosmic_version[1] == "3.6",
            annotations$source_url[1] == "https://cancer.sanger.ac.uk/signatures/sbs/sbs1/")
  error(parse(sub("Version 3.6", "Version 3.7", html, fixed = TRUE), "SBS"))
  error(parse(sub("Proposed Aetiology", "Missing field", html, fixed = TRUE), "SBS"))
  error(parse("<span>Version 3.6</span>", "SBS"))
  error(get("cosmic_html_text", namespace)("&#0;"))

  # Lookups preserve canonical names, request order, repeated names, and
  # distinguish a reported unknown cause from an unrecognized signature.
  requested <- c("sbs40A", " SBS1 ", "SBS40a")
  result <- cosmic_etiology(requested, annotations = annotations)
  stopifnot(identical(result$signature, c("SBS40a", "SBS1", "SBS40a")),
            identical(result$status, c("unknown", "reported", "unknown")),
            result$proposed_etiology[1] == "Unknown")
  warning_seen <- FALSE
  missing <- withCallingHandlers(
    cosmic_etiology(c("SBS999", "SBS1"), annotations = annotations),
    warning = function(w) { warning_seen <<- TRUE; invokeRestart("muffleWarning") }
  )
  stopifnot(warning_seen, missing$status[1] == "not_found",
            is.na(missing$proposed_etiology[1]), is.na(missing$source_url[1]))
  unavailable <- annotations
  unavailable$proposed_etiology[1] <- NA_character_
  stopifnot(cosmic_etiology("SBS1", annotations = unavailable)$status == "unavailable")
  stopifnot(nrow(cosmic_etiology(character())) == 0L)
  error(cosmic_etiology(1))
  error(cosmic_etiology(NA_character_))
  error(cosmic_etiology(" "))
  error(cosmic_etiology("SBS1", annotations = annotations, refresh = NA))
  error(cosmic_etiology("SBS1", annotations = rbind(annotations, annotations)))

  path <- file.path(root, "annotations.tsv")
  write_table(annotations, path)
  stopifnot(identical(cosmic_etiology(requested, annotations = path), result))

  # Run the default-cache path with fixture checksums and a fake fetcher.
  # Separate function environments model fresh R sessions using one disk cache.
  spec <- get("cosmic_etiology_spec", namespace)("SBS")
  spec$md5 <- unname(tools::md5sum(path))
  sha256 <- get0("sha256sum", asNamespace("tools"), inherits = FALSE)
  if (!is.null(sha256)) spec$sha256 <- unname(sha256(path))
  calls <- 0L
  client <- function(offline = FALSE) {
    env <- new.env(parent = namespace)
    lookup <- cosmic_etiology
    environment(lookup) <- env
    env$cosmic_etiology_spec <- function(type) { stopifnot(type == "SBS"); spec }
    env$fetch_cosmic_etiology <- function(dest, url) {
      if (offline) stop("Unexpected network access")
      calls <<- calls + 1L
      stopifnot(file.copy(path, dest, overwrite = TRUE))
    }
    lookup
  }
  old <- options(legoplots.cache_dir = file.path(root, "cache"))
  on.exit(options(old), add = TRUE)
  online <- client()
  stopifnot(identical(online(requested), result), calls == 1L)
  offline <- client(offline = TRUE)
  stopifnot(identical(offline(requested), result), calls == 1L)
  cached <- file.path(getOption("legoplots.cache_dir"), spec$file)
  writeLines("damaged annotations", cached)
  error(offline("SBS1"))
  stopifnot(identical(online(requested, refresh = TRUE), result), calls == 2L)

  # Explicit tables bypass both the cache and the downloader.
  stopifnot(identical(offline(requested, annotations = annotations), result))
})
