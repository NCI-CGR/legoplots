#' Look up proposed etiologies of COSMIC signatures
#'
#' Return COSMIC's concise Proposed Aetiology annotations for human cancer
#' SBS, DBS, ID, CN, and SV signatures. Signature matching is case-insensitive;
#' input order and repeated names are preserved. Reported unknown etiologies
#' are retained as text and distinguished from unrecognized signature names.
#'
#' The default annotations are a checksum-pinned snapshot of the official
#' COSMIC v3.6 collection pages, retrieved on 2026-11-03. On first use, the
#' requested signature collections are downloaded, extracted, verified, and
#' cached in the same persistent user cache as [cache_cosmic_catalog()].
#' Subsequent lookups work offline. Annotation data are not bundled with this
#' package. If the website's annotations change, verification fails instead
#' of silently replacing this snapshot. Supply `annotations` to use another
#' annotation table. COSMIC data-use terms apply.
#'
#' These are proposed associations, not evidence that a process caused a
#' particular sample's mutations. RNA and experimental signatures are outside
#' this lookup's scope.
#'
#' @param signatures A character vector of signature names, such as
#'   `c("SBS1", "SBS4", "SBS40a")`. Empty vectors return zero rows. Missing
#'   or blank names are rejected. Unrecognized names produce a warning.
#' @param annotations Optional data frame or tab-delimited file containing
#'   `signature` and `proposed_etiology` columns. `cosmic_version` and
#'   `source_url` columns are optional. This bypasses default downloads and
#'   allows offline use of a different annotation snapshot.
#' @param refresh Download the requested default annotation collections again,
#'   replacing cached files only after their checksums pass. Ignored when
#'   `annotations` is supplied.
#' @return A data frame with `signature`, `proposed_etiology`, `status`,
#'   `cosmic_version`, and `source_url` columns. Status is `reported`,
#'   `unknown`, `unavailable` (an explicit table has a missing annotation), or
#'   `not_found`. Unrecognized names have missing etiology and provenance.
#' @references
#' [COSMIC SBS annotations](https://cancer.sanger.ac.uk/signatures/sbs/)
#'
#' [COSMIC terms](https://www.cosmickb.org/terms/)
#' @examples
#' # An explicit annotation table can be used offline.
#' reference <- data.frame(
#'   signature = c("SBS1", "SBS40a"),
#'   proposed_etiology = c("Example proposed process", "Unknown")
#' )
#' cosmic_etiology(c("SBS40a", "SBS1"), annotations = reference)
#' \dontrun{
#' cosmic_etiology(c("SBS1", "SBS4", "SBS40a"))
#' cosmic_etiology(cosmic_match(query, n = 3)$signature)
#' }
#' @export
cosmic_etiology <- function(signatures, annotations = NULL, refresh = FALSE) {
  if (!is.character(signatures) || !is.null(dim(signatures)) ||
      anyNA(signatures) || any(!nzchar(trimws(signatures)))) {
    stop("signatures must be a character vector of non-missing, non-blank names.",
         call. = FALSE)
  }
  if (!is.logical(refresh) || length(refresh) != 1L || is.na(refresh)) {
    stop("refresh must be TRUE or FALSE.", call. = FALSE)
  }
  signatures <- trimws(signatures)
  result <- data.frame(
    signature = signatures,
    proposed_etiology = rep(NA_character_, length(signatures)),
    status = rep("not_found", length(signatures)),
    cosmic_version = rep(NA_character_, length(signatures)),
    source_url = rep(NA_character_, length(signatures)),
    stringsAsFactors = FALSE
  )
  if (!length(signatures)) return(result)

  if (is.null(annotations)) {
    keys <- toupper(signatures)
    valid <- grepl("^(SBS|DBS|ID|CN|SV)[0-9]+[A-Z]*$", keys)
    types <- unique(sub("[0-9].*", "", keys[valid]))
    tables <- lapply(types, function(type) {
      spec <- cosmic_etiology_spec(type)
      path <- cache_cosmic_resource(spec, force = refresh,
                                    fetch = fetch_cosmic_etiology)
      read_cosmic_etiology_table(path)
    })
    annotations <- if (length(tables)) do.call(rbind, tables) else NULL
  } else {
    annotations <- read_cosmic_etiology_table(annotations)
  }

  if (!is.null(annotations)) {
    idx <- match(toupper(signatures), toupper(annotations$signature))
    found <- !is.na(idx)
    result$signature[found] <- annotations$signature[idx[found]]
    for (column in c("proposed_etiology", "cosmic_version", "source_url")) {
      result[[column]][found] <- annotations[[column]][idx[found]]
    }
    result$status[found] <- "reported"
    result$status[found & is.na(result$proposed_etiology)] <- "unavailable"
    unknown <- !is.na(result$proposed_etiology) &
      grepl("^unknown\\b", result$proposed_etiology, ignore.case = TRUE)
    result$status[unknown] <- "unknown"
  }
  missing <- result$status == "not_found"
  if (any(missing)) {
    warning("Unrecognized COSMIC signature name(s): ",
            paste(unique(signatures[missing]), collapse = ", "), ".",
            call. = FALSE)
  }
  result
}

cosmic_etiology_spec <- function(type) {
  hashes <- list(
    SBS = c(md5 = "307906168894232b6068a0b33a88e855",
            sha256 = "1b49444610a6690f56cf25fa2ec1198469b74d2f32177530839a11fb35604cd5"),
    DBS = c(md5 = "47175859f3a6f3375994a94b1628dd43",
            sha256 = "3ad4e47385c97bfdaf0a1efcdf7b3f276e54ef3f2d3c10992a0edcdbb9ad4e10"),
    ID = c(md5 = "e9197a3509d0cfd0a5f69683443a07b9",
           sha256 = "f93f3f00aebf832c5e619027f1907d21ee4a56d631876e2d0e3c1d0eac07b74a"),
    CN = c(md5 = "b82e6a7f1051ce1a052dbc48359edbc1",
           sha256 = "7456385a17882a7b2a5b6e869ec38b60a3a57e1ad0d65b4557aa38a1fafaa464"),
    SV = c(md5 = "df1c2612a872f172d2617668430a8e5a",
           sha256 = "8a898efbe5676b9c6e841670375fde972df97b4e1b1ac89a18b62279bce359b9")
  )
  if (!type %in% names(hashes)) stop("Unsupported signature collection.", call. = FALSE)
  list(
    file = paste0("COSMIC_v3.6_", type, "_etiology_2026-11-03.tsv"),
    version = "3.6",
    url = paste0("https://cancer.sanger.ac.uk/signatures/", tolower(type), "/"),
    md5 = unname(hashes[[type]]["md5"]),
    sha256 = unname(hashes[[type]]["sha256"]),
    repair = "Run cosmic_etiology(..., refresh = TRUE) to replace a damaged cache."
  )
}

read_cosmic_etiology_table <- function(x) {
  if (is.character(x) && length(x) == 1L && !is.na(x)) {
    x <- utils::read.delim(x, check.names = FALSE, stringsAsFactors = FALSE,
                           fileEncoding = "UTF-8")
  }
  required <- c("signature", "proposed_etiology")
  if (!is.data.frame(x) || !all(required %in% names(x))) {
    stop("annotations must be a data frame or file with signature and proposed_etiology columns.",
         call. = FALSE)
  }
  for (column in required) {
    if (!is.character(x[[column]]) && !is.factor(x[[column]])) {
      stop("Annotation signature and proposed_etiology columns must be character.",
           call. = FALSE)
    }
    x[[column]] <- trimws(as.character(x[[column]]))
  }
  if (anyNA(x$signature) || any(!nzchar(x$signature)) ||
      anyDuplicated(toupper(x$signature))) {
    stop("Annotation signature names must be complete and unique.", call. = FALSE)
  }
  x$proposed_etiology[!is.na(x$proposed_etiology) &
                        !nzchar(x$proposed_etiology)] <- NA_character_
  for (column in c("cosmic_version", "source_url")) {
    if (!column %in% names(x)) x[[column]] <- rep(NA_character_, nrow(x))
    x[[column]] <- as.character(x[[column]])
  }
  x[, c(required, "cosmic_version", "source_url"), drop = FALSE]
}

cosmic_html_text <- function(x) {
  x <- gsub("(?i)<br\\s*/?>", "; ", x, perl = TRUE)
  x <- gsub("<[^>]*>", " ", x, perl = TRUE)
  entities <- c("&nbsp;" = " ", "&quot;" = "\"", "&apos;" = "'",
                "&#39;" = "'", "&lt;" = "<", "&gt;" = ">", "&amp;" = "&")
  for (entity in names(entities)) x <- gsub(entity, entities[[entity]], x, fixed = TRUE)
  numeric_entities <- unique(unlist(regmatches(
    x, gregexpr("&#(?:[xX][0-9A-Fa-f]+|[0-9]+);", x, perl = TRUE)
  )))
  for (entity in numeric_entities) {
    number <- gsub("^&#|;$", "", entity)
    hexadecimal <- grepl("^[xX]", number)
    code <- if (hexadecimal) strtoi(substring(number, 2), 16L) else strtoi(number, 10L)
    if (is.na(code) || code <= 0L || code > 1114111L ||
        (code >= 55296L && code <= 57343L)) {
      stop("Invalid numeric entity in the COSMIC annotation text.", call. = FALSE)
    }
    decoded <- intToUtf8(code)
    x <- gsub(entity, decoded, x, fixed = TRUE)
  }
  trimws(gsub("[[:space:]]+", " ", x))
}

parse_cosmic_etiology <- function(html, type, expected_version = "3.6") {
  html <- paste(html, collapse = "\n")
  capture <- function(pattern, text) {
    matches <- regmatches(text, regexec(pattern, text, perl = TRUE))[[1]]
    if (length(matches) >= 2L) matches[2] else NA_character_
  }
  version <- capture("(?i)\\bVersion\\s+([0-9]+(?:\\.[0-9]+)*)", html)
  if (is.na(version) || version != expected_version) {
    stop("COSMIC annotation page does not match the expected version ",
         expected_version, ". Supply annotations explicitly for another version.",
         call. = FALSE)
  }
  pattern <- paste0(
    "(?is)<a\\b[^>]*href\\s*=\\s*[\"']/signatures/", tolower(type),
    "/[^\"']+[\"'][^>]*>.*?</a>"
  )
  cards <- regmatches(html, gregexpr(pattern, html, perl = TRUE))[[1]]
  rows <- lapply(cards, function(card) {
    signature <- capture(paste0("(?is)<h4\\b[^>]*>\\s*(", type,
                                "[0-9]+[a-z]*)\\s*</h4>"), card)
    if (is.na(signature)) return(NULL)
    etiology <- capture(paste0(
      "(?is)<strong\\b[^>]*>\\s*Proposed\\s+Aetiology\\s*</strong>",
      "\\s*(?:<br\\s*/?>\\s*)?(.*?)</p>"
    ), card)
    if (is.na(etiology) || !nzchar(cosmic_html_text(etiology))) {
      stop("Missing Proposed Aetiology field for ", signature, ".", call. = FALSE)
    }
    path <- capture("href\\s*=\\s*[\"']([^\"']+)", card)
    data.frame(signature = signature, proposed_etiology = cosmic_html_text(etiology),
                cosmic_version = version,
                source_url = paste0("https://cancer.sanger.ac.uk", path),
                stringsAsFactors = FALSE)
  })
  table <- do.call(rbind, rows)
  if (is.null(table) || !nrow(table)) {
    stop("No COSMIC Proposed Aetiology annotations were found; page format may have changed.",
         call. = FALSE)
  }
  table <- unique(table)
  table <- table[order(table$signature, method = "radix"), , drop = FALSE]
  rownames(table) <- NULL
  read_cosmic_etiology_table(table)
}

write_cosmic_etiology_table <- function(table, path) {
  utils::write.table(table, path, sep = "\t", row.names = FALSE,
                     quote = TRUE, eol = "\n", fileEncoding = "UTF-8")
}

fetch_cosmic_etiology <- function(dest, url) {
  raw <- tempfile("cosmic-etiology-", fileext = ".html")
  on.exit(unlink(raw), add = TRUE)
  result <- tryCatch(utils::download.file(url, raw, mode = "wb", quiet = TRUE),
                     error = function(e) e)
  if (inherits(result, "error") || !identical(result, 0L)) {
    stop("Could not download COSMIC annotations. Retry online or supply annotations explicitly.",
         call. = FALSE)
  }
  type <- toupper(sub(".*/([a-z]+)/$", "\\1", url))
  table <- parse_cosmic_etiology(readLines(raw, warn = FALSE, encoding = "UTF-8"), type)
  write_cosmic_etiology_table(table, dest)
  invisible(dest)
}
