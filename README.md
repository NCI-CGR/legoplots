# legoplots

Draws the 96-trinucleotide-context mutational spectrum of a sample or
signature as a "lego plot" — a 3D-style bar plot, in the layout convention
as an alternative to the flat 2D spectrum plots used by COSMIC/Sanger.
The 3D style helps one to see context patterns more easily. 

## Installation

Install the package from a local checkout:

```r
install.packages(".", repos = NULL, type = "source")
```
Alternatively
```r
devtools::install_github("NCI-CGR/legoplots")
```

For development, `devtools::load_all()` also works if devtools is installed.

## Quick start

```r
library(legoplots)

cosmic <- read_sigprofiler_sbs96("COSMIC_v3.6_SBS_GRCh38.txt")

legoplot3d_sbs96(cosmic, sample = "SBS40a", labels = TRUE,
           zsub = "Probability", main = "COSMIC SBS40a",
           outfile = "SBS40a.pdf")
```

![Static lego plot of COSMIC SBS40a](SBS40a_cosmic.png)

This works identically whether you run it in RStudio, from `Rscript` on a
server with no display, or inside a Docker container — `outfile` just opens
a `png()`/`pdf()`/`svg()` device (chosen from the file extension), draws,
and closes it.

## Implementation

`legoplots` projects each 3D bar onto 2D and draws it with
`graphics::polygon()`. Base R's
`png()`/`pdf()` devices need no OpenGL, no X11, no headless-Chrome shim, and
no architecture-specific binaries. They work the same on x86_64 or arm64,
locally or in a minimal container.

## API

- `context96` — the embedded 96-context lookup table (`context`, `label`,
  `order`, `substitution`, `preceding`, and `succeeding`).
- `lego_palette(sixcolors)` — `"broad"` / `"sanger"` / `"mike"`, or your own
  vector of 6 R colors (order: C>A, C>G, C>T, T>A, T>C, T>G).
- `resolve_context_values(contextdata)` — matches a named or positional
  input vector against `context96`; errors clearly on unrecognized names
  instead of silently mis-plotting.
- `compute_lego_layout(contextdata, sixcolors)` — pure data step: returns a
  data frame of grid position, value, and color per context. No graphics.
- `render_lego3d(layout, ...)` — draws a layout data frame. Options include
  `gap`, `zscale`/`zmax` (fix `zmax` across multiple calls to keep the
  vertical scale comparable when plotting several signatures side by side),
  `labels`, `zlabels`, `zsub`, `gridlines`, `main`, face-shading factors,
  and `outfile`/`width`/`height`/`res`.
- `legoplot(contextdata, ...)` — detects SBS96 or SBS288 and selects the
  corresponding plotting function while preserving SBS288 strand panels.
- `legoplot3d_sbs96(contextdata, ...)` — the SBS96 wrapper: layout + render
  in one call, with the combined parameter set above. Selecting multiple
  samples plots them side by side with a shared vertical scale; set
  `free_z = TRUE` to scale each panel independently.
  `legoplot3d()` remains available as a compatibility alias.
- `legoplot3d_sbs288(contextdata, ...)` — splits selected SBS288 samples into
  U, T, and N strand channels, with one sample per row and three strand
  columns.
- `animate_legoplot3d(contextdata, ...)` — renders a gently moving camera path
  as an animated GIF.
- `read_sigprofiler_sbs96(x)` — imports SigProfiler SBS96 files, matrices, or
  data frames and returns a context-by-sample matrix.
- `read_sigprofiler_sbs288(x)` — imports SBS288 while preserving U/T/N strands.
- `read_sigprofiler(x)` — detects SBS96 or SBS288 from labels and strand fields.
- `collapse_sbs288_to_sbs96(x)` — sums matching U/T/N contexts into SBS96.
- `cosine_similarity(x, y)` — compares numeric vectors, checking named order.
- `cosmic_match(x, n = 1)` — returns the top COSMIC matches and cosine scores.
- `plot_cosmic(signatures)` — plots reference signatures by name, with titles
  and color legends enabled by default.
- `plot_cosmic_match(x, n = 1)` — plots the query and matches side by side.
- `cache_cosmic_catalog()` — downloads and verifies the pinned reference in
  a persistent local cache.
- `cosmic_etiology(signatures)` — looks up proposed etiologies by COSMIC
  signature name, including unknown annotations and source links.

## Animated GIFs

Static plots use only base R. Animated GIF encoding requires the optional,
single-purpose `gifski` package; ImageMagick and command-line tools are not
required.

```r
install.packages("gifski")

animate_legoplot3d(
  cosmic,
  sample = "SBS40a",
  outfile = "legoplot.gif",
  n_frames = 48,
  fps = 12,
  azimuth_amplitude = 15,
  elevation_amplitude = 7,
  labels = TRUE,
  zsub = "Probability"
)
```

![Animated lego plot of COSMIC SBS40a](legoplot.gif)

The camera follows a closed elliptical path, so the animation loops without
repeating the first frame at the end. It uses an orthographic projection that
does not introduce elevation-dependent zoom. Temporary PNG frames are deleted
even if rendering or encoding fails.

## SigProfiler Suite

SigProfilerMatrixGenerator and SigProfilerExtractor SBS96 matrices can be
plotted directly. Select a sample or signature when the file has more than
one numeric column:

```r
legoplot3d_sbs96(
  "output/SBS/project.SBS96.all",
  sample = "Sample1",
  labels = TRUE,
  zsub = "Mutation count",
  outfile = "Sample1.pdf"
)
```

You can also import once and reuse the resulting matrix:

```r
sbs96 <- read_sigprofiler_sbs96("output/SBS/project.SBS96.all")
legoplot3d_sbs96(sbs96, sample = "Sample1")
legoplot3d_sbs96(sbs96, sample = c("Sample1", "Sample2"))
legoplot3d_sbs96(sbs96, sample = c("Sample1", "Sample2"), ncol = 1)
legoplot3d_sbs96(sbs96, sample = c("Sample1", "Sample2"), free_z = TRUE)
legoplot3d_sbs96(sbs96, sample = c("Sample1", "Sample2"),
           mar = c(1, 1, 3, 1), main_line = -1)
```

The importer accepts `MutationType` and `Mutation Types` context columns,
contexts stored as row names, transposed matrices with contexts as columns,
and files containing separate substitution and trinucleotide columns.
Strand-prefixed contexts are collapsed to SBS96 by summing strands.

## SBS288 strand plots

Use `legoplot3d_sbs288()` to compare the untranscribed, transcribed, and
non-transcribed channels of one or more SBS288 samples:

```r
legoplot3d_sbs288(
  "output/SBS/project.SBS288.all",
  sample = "Sample1",
  main = "Sample 1",
  labels = TRUE,
  zsub = "Mutation count",
  outfile = "Sample1_SBS288.png"
)

legoplot3d_sbs288(
  "output/SBS/project.SBS288.all",
  sample = c("Sample1", "Sample2"),
  outfile = "Samples_SBS288.png"
)
```

Rows may use strand-prefixed labels such as `U:A[C>A]A`, or separate U/T/N
and SBS96 context columns. The panels use a shared vertical scale by default;
pass `free_z = TRUE` for independent scales.

For SBS288, `main` is centered above the three strand panels for each sample.
The individual titles remain Untranscribed, Transcribed, and Intergenic.
By default, the row title is the sample name. With multiple samples, pass one
title per selected sample, such as `main = c("Tumor", "Normal")`; use
`main = ""` to hide the row titles. This also applies to `legoplot()` when it
detects SBS288 input.

## Importing and collapsing SBS288

Use the generic reader to detect the context type without discarding strands:

```r
sbs288 <- read_sigprofiler("output/SBS/project.SBS288.all")
sbs96 <- collapse_sbs288_to_sbs96(sbs288)
legoplot3d_sbs96(sbs96, sample = "Sample1")

# Or plot either context type directly using automatic detection:
legoplot(sbs96, sample = "Sample1")
legoplot(sbs288, sample = "Sample1")
```

`read_sigprofiler_sbs288()` is also exported for explicit imports. Readers
return matrices with contexts as named rows and samples as columns. The
collapse function preserves each sample's total and accepts named SBS288
vectors as well as matrices, data frames, and file paths.

## COSMIC comparisons

Plot reference signatures directly by name:

```r
plot_cosmic("SBS1")
plot_cosmic(c("SBS1", "SBS4"), ncol = 2)
plot_cosmic("SBS4", main = "My reference", legend = FALSE,
            outfile = "SBS4.pdf")
```

The default title is the signature name and the color legend is shown.
Other plotting options are passed to `legoplot()`. Supply `catalog` to use a
local reference file or matrix, as with `cosmic_match()`.

Compare a full SBS96 vector to the COSMIC catalog:

```r
query <- sbs96[, "Sample1"]
cosmic_match(query)           # closest match, with cosine similarity
cosmic_match(query, n = 3)    # top three
plot_cosmic_match(query, n = 3, query_name = "Sample1",
                  outfile = "cosmic_matches.pdf")
```

`cosmic_match()` and `plot_cosmic_match()` also accept named SBS288 vectors.
They collapse the U, T, and N channels to SBS96 automatically and report this
conversion by default. Use `verbose = FALSE` to suppress the message.

The default reference is COSMIC v3.6 SBS GRCh38, pinned to a
[SigProfilerAssignment release](https://github.com/SigProfilerSuite/SigProfilerAssignment/tree/v1.1.5/SigProfilerAssignment/data/Reference_Signatures/GRCh38).
Source installation attempts to download the reference into a persistent user
cache. The same verified file is reused across R sessions and package
reinstalls. The reference is pinned to commit
`ff61b0f56d43c916582b7c505ce72364c883dfbd` and checked against these hashes:

```text
SHA-256: a93e33d45fdace6e08778f80ca87c6d784da71a6eb4fa9cf7775380f6daffec7
MD5:    e57ea22969e14bcd695a9c4e5b19f53c
```

R 4.5 and newer verify both hashes; older supported R versions verify MD5.
The default cache uses R's platform-specific user cache location, outside the
package and repository. The catalog is checked again before each use.

Offline installation still succeeds. Binary installation does not run the
source-install hooks. In either case, populate the cache explicitly while
online, or let the first COSMIC reference plot or comparison do so:

```r
cache_cosmic_catalog()
```

To choose a cache location for matching calls:

```r
options(legoplots.cache_dir = "~/legoplots-cache")
cache_cosmic_catalog()
```

For installation-time configuration, set `LEGOPLOTS_CACHE_DIR` to the desired
directory. Set `LEGOPLOTS_CACHE_COSMIC=false` to skip the installation-time
download. `R CMD check` also skips that download. A checksum mismatch stops
matching; `cache_cosmic_catalog(force = TRUE)` replaces a damaged cached copy
only after a new download passes verification.

To use another version, genome build, or exome-normalized catalog, provide a
local reference:

```r
catalog <- "COSMIC_v3.6_SBS_GRCh38.txt"
cosmic_match(query, n = 3, catalog = catalog)
plot_cosmic_match(query, n = 3, catalog = catalog,
                  outfile = "cosmic_matches.pdf")

# Optional session-wide default:
options(legoplots.cosmic_catalog = catalog)
```

Catalog matrices must contain all 96 named SBS96 contexts as rows and named
reference signatures as columns. Query and reference rows are matched by
context before comparison. Comparison plots normalize all profiles to
proportions and use a shared height scale by default. Pass `free_z = TRUE`
to `plot_cosmic_match()` for independent scales per panel. A high cosine score
describes profile similarity; it does not establish the underlying cause or
fit a mixture of signatures.
[COSMIC data-use terms](https://www.cosmickb.org/terms/) apply to the reference
catalog.

For a direct comparison of two vectors:

```r
cosine_similarity(query, sbs96[, "Sample2"])
```

This function requires identical ordered names when names are present. It
rejects missing values, zero vectors, and different lengths. Reorder named
vectors explicitly before calling it if needed.

## Proposed etiologies

Retrieve the official Proposed Aetiology annotations by signature name:

```r
cosmic_etiology(c("SBS1", "SBS4", "SBS40a"))

# Annotate the names returned by a similarity search:
matches <- cosmic_match(query, n = 3)
cosmic_etiology(matches$signature)
```

The lookup supports human cancer SBS, DBS, ID, CN, and SV names. It preserves
input order and duplicates, accepts case-insensitive names, and returns
`signature`, `proposed_etiology`, `status`, `cosmic_version`, and `source_url`.
A reported unknown etiology has status `unknown`; an unrecognized name has
status `not_found`, a missing etiology, and a warning. A proposed etiology
describes an association and does not establish the cause in a given sample.

Annotations are extracted from the
[official COSMIC collection pages](https://cancer.sanger.ac.uk/signatures/sbs/),
using the v3.6 snapshot verified on 2026-11-03. Each requested collection is
downloaded on first lookup and its extracted table is checked against pinned
MD5 and SHA-256 hashes (SHA-256 requires R 4.5 or newer). It is then reused
offline from the same user cache as the numerical catalog. The snapshot is
not bundled in the package. `refresh = TRUE` re-downloads and verifies this
same snapshot; upstream annotation changes require an updated package or an
explicit annotation table.

To use a different annotation snapshot offline:

```r
annotations <- read.delim("my_cosmic_annotations.tsv")
cosmic_etiology(c("SBS1", "SBS4"), annotations = annotations)
```

The supplied table must have `signature` and `proposed_etiology` columns;
`cosmic_version` and `source_url` are optional.

## Input format

Named vectors are strongly preferred over positional ones — position-based
input silently produces a wrong-but-plausible-looking plot if it's ever in a
slightly different order than expected, whereas a name typo raises an error.
Two naming schemes are accepted:

- Standard SBS96 notation, e.g. `"A[C>A]A"` (matches COSMIC / SigProfiler /
  MutationalPatterns) — see `context96$context`.
- `sigdata1.txt`-style labels, e.g. `"C>A|G>T_AxA"` — see `context96$label`.

An unnamed numeric vector of exactly 96 elements is still accepted, and must
be in `context96`'s row order (the standard order used throughout
`sigdata1.txt`).

## Tests

```sh
R CMD check .
```

This checks package metadata, examples, layout logic, name matching, and PNG
rendering.
