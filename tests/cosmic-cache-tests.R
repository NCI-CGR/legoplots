library(legoplots)

local({
  workspace <- tempfile("legoplots_cache_tests_")
  dir.create(workspace)
  on.exit(unlink(workspace, recursive = TRUE, force = TRUE), add = TRUE)

  expect_cache_error <- function(expr, pattern = NULL) {
    error <- tryCatch({
      force(expr)
      NULL
    }, error = identity)
    stopifnot(inherits(error, "error"))
    if (!is.null(pattern)) {
      stopifnot(grepl(pattern, conditionMessage(error), ignore.case = TRUE))
    }
    invisible(error)
  }

  fixture <- file.path(workspace, "reference.txt")
  utils::write.table(
    data.frame(MutationType = context96$context, Example = seq_len(96)),
    fixture, sep = "\t", quote = FALSE, row.names = FALSE
  )
  namespace <- asNamespace("legoplots")
  manifest <- get("cosmic_catalog_spec", namespace)()
  manifest$md5 <- unname(tools::md5sum(fixture))
  sha256 <- get0("sha256sum", envir = asNamespace("tools"), inherits = FALSE)
  if (!is.null(sha256)) manifest$sha256 <- unname(sha256(fixture))

  # Independent environments represent fresh sessions, sharing only a disk
  # cache. Replace the remote fetch with a deterministic local fixture.
  calls <- new.env(parent = emptyenv())
  calls$n <- 0L
  new_client <- function() {
    client <- new.env(parent = namespace)
    helper_names <- c(
      "cache_cosmic_catalog", "cache_cosmic_resource", "cosmic_catalog_spec", "cosmic_cache_dir",
      "cosmic_cache_file", "verify_cosmic_checksum", "fetch_cosmic_catalog"
    )
    for (name in helper_names) {
      helper <- get(name, namespace)
      environment(helper) <- client
      assign(name, helper, envir = client)
    }
    client$cosmic_catalog_spec <- function() manifest
    client$fetch_cosmic_catalog <- function(dest, url) {
      calls$n <- calls$n + 1L
      stopifnot(file.copy(fixture, dest, overwrite = TRUE))
      invisible(dest)
    }
    client
  }

  first <- new_client()
  if (!is.null(sha256)) {
    wrong_sha256 <- manifest
    wrong_sha256$sha256 <- paste(rep("0", 64), collapse = "")
    expect_cache_error(first$verify_cosmic_checksum(fixture, wrong_sha256), "SHA-256")
  }
  expect_cache_error(first$cache_cosmic_catalog(force = NA))
  cache_dir <- file.path(workspace, "cache")
  path <- first$cache_cosmic_catalog(cache_dir = cache_dir)
  stopifnot(
    file.exists(path),
    identical(basename(path), manifest$file),
    calls$n == 1L,
    identical(unname(tools::md5sum(path)), manifest$md5)
  )

  second <- new_client()
  second$fetch_cosmic_catalog <- function(...) {
    stop("A verified persistent cache must not need the network.")
  }
  reused <- second$cache_cosmic_catalog(cache_dir = cache_dir)
  stopifnot(identical(path, reused), calls$n == 1L)

  # Corrupt cached bytes must fail checksum validation before use. An
  # explicit refresh can replace them with a verified copy.
  writeLines("corrupted cache", path)
  expect_cache_error(second$cache_cosmic_catalog(cache_dir = cache_dir), "checksum")
  first$cache_cosmic_catalog(cache_dir = cache_dir, force = TRUE)
  stopifnot(identical(unname(tools::md5sum(path)), manifest$md5), calls$n == 2L)

  # A bad download must never be published, and temporary download files
  # must be cleaned up even when verification fails.
  bad <- new_client()
  bad$fetch_cosmic_catalog <- function(dest, url) {
    writeLines("unexpected reference bytes", dest)
    invisible(dest)
  }
  bad_dir <- file.path(workspace, "bad-cache")
  expect_cache_error(bad$cache_cosmic_catalog(cache_dir = bad_dir), "checksum")
  stopifnot(!length(list.files(bad_dir, all.files = TRUE, no.. = TRUE)))

  # A failed forced refresh must preserve an already valid cached file.
  expect_cache_error(bad$cache_cosmic_catalog(cache_dir = cache_dir, force = TRUE), "checksum")
  stopifnot(identical(unname(tools::md5sum(path)), manifest$md5))
  bad$fetch_cosmic_catalog <- function(dest, url) {
    writeLines("partial download", dest)
    stop("Simulated download failure")
  }
  expect_cache_error(bad$cache_cosmic_catalog(cache_dir = bad_dir))
  stopifnot(!length(list.files(bad_dir, all.files = TRUE, no.. = TRUE)))

  # Directory configuration respects explicit arguments, options, and the
  # environment in that precedence order.
  old_options <- options(legoplots.cache_dir = file.path(workspace, "option-cache"))
  on.exit(options(old_options), add = TRUE)
  old_environment <- Sys.getenv("LEGOPLOTS_CACHE_DIR", unset = NA_character_)
  on.exit({
    if (is.na(old_environment)) {
      Sys.unsetenv("LEGOPLOTS_CACHE_DIR")
    } else {
      Sys.setenv(LEGOPLOTS_CACHE_DIR = old_environment)
    }
  }, add = TRUE)
  Sys.setenv(LEGOPLOTS_CACHE_DIR = file.path(workspace, "environment-cache"))
  stopifnot(
    identical(first$cosmic_cache_dir(), getOption("legoplots.cache_dir")),
    identical(first$cosmic_cache_dir(cache_dir), cache_dir)
  )
  options(legoplots.cache_dir = NULL)
  stopifnot(identical(first$cosmic_cache_dir(), Sys.getenv("LEGOPLOTS_CACHE_DIR")))
  expect_cache_error(first$cosmic_cache_dir(NA_character_))
  expect_cache_error(first$cosmic_cache_dir(c("a", "b")))

  # User-supplied catalogs must bypass the pinned default cache completely.
  resolver_environment <- new.env(parent = namespace)
  resolver_environment$cache_cosmic_catalog <- function(...) {
    stop("An explicit catalog must not access the default cache.")
  }
  resolver_environment$download_cosmic_catalog <- resolver_environment$cache_cosmic_catalog
  resolver <- get("resolve_cosmic_catalog", namespace)
  environment(resolver) <- resolver_environment
  supplied <- matrix(seq_len(96), ncol = 1,
                     dimnames = list(context96$context, "Example"))
  stopifnot(isTRUE(all.equal(resolver(supplied), supplied)))
  option_backup <- options(legoplots.cosmic_catalog = supplied)
  on.exit(options(option_backup), add = TRUE)
  stopifnot(isTRUE(all.equal(resolver(), supplied)))
})
