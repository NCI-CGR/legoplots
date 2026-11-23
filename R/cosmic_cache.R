cosmic_catalog_spec <- function() {
  list(
    file = "COSMIC_v3.6_SBS_GRCh38.txt",
    version = "3.6",
    genome = "GRCh38",
    commit = "ff61b0f56d43c916582b7c505ce72364c883dfbd",
    url = paste0(
      "https://raw.githubusercontent.com/SigProfilerSuite/SigProfilerAssignment/",
      "ff61b0f56d43c916582b7c505ce72364c883dfbd/",
      "SigProfilerAssignment/data/Reference_Signatures/GRCh38/",
      "COSMIC_v3.6_SBS_GRCh38.txt"
    ),
    md5 = "e57ea22969e14bcd695a9c4e5b19f53c",
    sha256 = "a93e33d45fdace6e08778f80ca87c6d784da71a6eb4fa9cf7775380f6daffec7"
  )
}

cosmic_cache_dir <- function(cache_dir = NULL) {
  if (is.null(cache_dir)) cache_dir <- getOption("legoplots.cache_dir")
  if (is.null(cache_dir)) {
    override <- Sys.getenv("LEGOPLOTS_CACHE_DIR", unset = "")
    if (nzchar(override)) cache_dir <- override
  }
  if (is.null(cache_dir)) {
    if ("R_user_dir" %in% getNamespaceExports("tools")) {
      cache_dir <- getExportedValue("tools", "R_user_dir")("legoplots", "cache")
    } else if (.Platform$OS.type == "windows") {
      cache_dir <- file.path(
        Sys.getenv("LOCALAPPDATA", unset = path.expand("~/AppData/Local")),
        "R", "legoplots"
      )
    } else if (Sys.info()[["sysname"]] == "Darwin") {
      cache_dir <- path.expand("~/Library/Caches/org.R-project.R/R/legoplots")
    } else {
      cache_dir <- file.path(
        Sys.getenv("XDG_CACHE_HOME", unset = path.expand("~/.cache")),
        "R", "legoplots"
      )
    }
  }
  if (!is.character(cache_dir) || length(cache_dir) != 1L ||
      is.na(cache_dir) || !nzchar(cache_dir)) {
    stop("cache_dir must be one non-empty directory path.", call. = FALSE)
  }
  path.expand(cache_dir)
}

cosmic_cache_file <- function(cache_dir = NULL) {
  file.path(cosmic_cache_dir(cache_dir), cosmic_catalog_spec()$file)
}

verify_cosmic_checksum <- function(path, spec = cosmic_catalog_spec()) {
  repair <- if (is.null(spec$repair)) {
    "Run cache_cosmic_catalog(force = TRUE) to replace the cached file."
  } else spec$repair
  md5 <- suppressWarnings(unname(tools::md5sum(path)))
  if (length(md5) != 1L || is.na(md5) || !identical(md5, spec$md5)) {
    stop(
      "COSMIC catalog checksum mismatch or unreadable file: ", path, ". ",
      repair,
      call. = FALSE
    )
  }
  if ("sha256sum" %in% getNamespaceExports("tools")) {
    sha256 <- suppressWarnings(unname(getExportedValue("tools", "sha256sum")(path)))
    if (length(sha256) != 1L || is.na(sha256) ||
        !identical(sha256, spec$sha256)) {
      stop("COSMIC catalog SHA-256 checksum mismatch: ", path, ". ",
           repair,
           call. = FALSE)
    }
  }
  invisible(path)
}

fetch_cosmic_catalog <- function(dest, url) {
  result <- tryCatch(
    utils::download.file(url, destfile = dest, quiet = TRUE, mode = "wb"),
    error = function(e) e
  )
  if (inherits(result, "error") || !identical(result, 0L)) {
    stop(
      "Could not download the pinned COSMIC catalog. Retry when online, ",
      "or provide a local reference using catalog = or ",
      "options(legoplots.cosmic_catalog = ...).",
      call. = FALSE
    )
  }
  invisible(dest)
}

#' Download and persist the pinned COSMIC catalog
#'
#' Populate a user cache with COSMIC v3.6 SBS GRCh38 from a pinned
#' SigProfilerAssignment commit. Existing cached files are verified and
#' reused across R sessions and package reinstalls. Every download must match
#' the pinned MD5 checksum and, on R 4.5 or newer, the pinned SHA-256 checksum.
#' Files with mismatching checksums are never used. Downloaded data are kept
#' outside the installed package and are not included in package builds.
#'
#' Source installation attempts to populate this cache unless
#' `LEGOPLOTS_CACHE_COSMIC=false` is set, or installation is running under
#' `R CMD check`. Download failure does not prevent package installation.
#' Binary installation skips the source-install hooks; the cache is then
#' populated explicitly with this function or on the first [cosmic_match()],
#' [plot_cosmic()], or [plot_cosmic_match()] call that uses the default catalog.
#'
#' @param cache_dir Optional directory. Defaults to the
#'   `legoplots.cache_dir` option, then the `LEGOPLOTS_CACHE_DIR` environment
#'   variable, then the platform's user cache directory. A direct argument
#'   applies to this call only; use the option or environment variable for
#'   future matching calls. Missing directories are created.
#' @param force Download again even when the cached file exists. Use this to
#'   replace a corrupted cache. A failed download leaves existing data intact.
#' @return The verified cached file's absolute path, invisibly. The checksum
#'   values and pinned source are recorded in the package source.
#' @seealso [cosmic_match()], [plot_cosmic()]
#' @examples
#' \dontrun{
#' cache_cosmic_catalog()
#' # Configure a shared cache before downloading or matching.
#' options(legoplots.cache_dir = "~/legoplots-cache")
#' cache_cosmic_catalog()
#' }
#' @export
cache_cosmic_catalog <- function(cache_dir = NULL, force = FALSE) {
  cache_cosmic_resource(cosmic_catalog_spec(), cache_dir = cache_dir,
                        force = force, fetch = fetch_cosmic_catalog)
}

cache_cosmic_resource <- function(spec, cache_dir = NULL, force = FALSE, fetch) {
  if (!is.logical(force) || length(force) != 1L || is.na(force)) {
    stop("force must be TRUE or FALSE.", call. = FALSE)
  }
  path <- file.path(cosmic_cache_dir(cache_dir), spec$file)
  if (file.exists(path) && !force) {
    verify_cosmic_checksum(path, spec)
    return(invisible(normalizePath(path, mustWork = TRUE)))
  }
  directory <- dirname(path)
  if (!dir.exists(directory) &&
      !dir.create(directory, recursive = TRUE, showWarnings = FALSE) &&
      !dir.exists(directory)) {
    stop("Could not create the COSMIC cache directory: ", directory, call. = FALSE)
  }

  # Stage on the same filesystem as the destination, then publish only after
  # checksum verification. An interrupted download cannot become a cache hit.
  staged <- tempfile(".cosmic-download-", tmpdir = directory, fileext = ".txt")
  on.exit(unlink(staged), add = TRUE)
  fetch(staged, spec$url)
  verify_cosmic_checksum(staged, spec)

  # Another process may have filled the cache while this one downloaded.
  if (file.exists(path) && isTRUE(tryCatch({
    verify_cosmic_checksum(path, spec)
    TRUE
  }, error = function(e) FALSE))) {
    return(invisible(normalizePath(path, mustWork = TRUE)))
  }

  # Windows cannot rename over an existing file. Preserve a corrupted old
  # copy until the verified replacement is successfully moved into place.
  backup <- NULL
  if (file.exists(path)) {
    backup <- tempfile(".cosmic-previous-", tmpdir = directory)
    if (!file.rename(path, backup)) {
      stop("Could not replace the COSMIC cache file: ", path, call. = FALSE)
    }
  }
  if (!file.rename(staged, path)) {
    if (!is.null(backup)) file.rename(backup, path)
    stop("Could not save the verified COSMIC catalog: ", path, call. = FALSE)
  }
  if (!is.null(backup)) unlink(backup)
  invisible(normalizePath(path, mustWork = TRUE))
}
