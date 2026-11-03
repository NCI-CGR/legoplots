## Backward-compatible loader for users of the original script collection.
## Installing the package and calling library(legoplots) is preferred.

files <- c("context96.R", "lego_layout.R", "lego_render.R", "sigprofiler_sbs96.R",
           "sigprofiler_sbs288.R", "read_sigprofiler.R", "legoplot3d_sbs96.R",
           "legoplot3d_sbs288.R", "legoplot.R")
for (f in files) source(file.path("R", f))

invisible(NULL)
