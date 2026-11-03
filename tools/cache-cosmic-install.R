# This runs from the package source root, before the namespace is installed.
# Keep network access out of library(), check runs, and package build output.
cache_flag <- tolower(Sys.getenv("LEGOPLOTS_CACHE_COSMIC", unset = "true"))
checking <- nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_", unset = ""))
if (!checking && !cache_flag %in% c("false", "no", "0", "off")) {
  tryCatch({
    source(file.path("R", "cosmic_cache.R"), local = TRUE)
    path <- cache_cosmic_catalog()
    message("Verified COSMIC catalog cached at: ", path)
  }, error = function(e) {
    message("COSMIC cache setup deferred: ", conditionMessage(e))
    message("Package installation will continue. Run cache_cosmic_catalog() when ready.")
  })
}
