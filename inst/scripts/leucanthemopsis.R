# Real-data check: Leucanthemopsis (Oberprieler et al. 2017, Fig. 4a)
#
# Runs the full PolyploidNet pipeline on the Leucanthemopsis data set that
# the original MATLAB scripts shipped as Input_Mainz.txt (four nuclear loci
# B12, B20, C12, C16 and one concatenated plastid tree, read as g1..g5),
# prints the result and saves it as an .rds file. The saved run uses the
# gene trees as they are in the original data (unrooted); a second run with
# the gene trees rooted on the outgroup (root_gene_trees()) is printed at
# the end for comparison but not saved (see
# docs/leucanthemopsis-comparison.md in the package repository).
#
# Needs PolyploidNet to be installed first (e.g. from the package source:
# Rscript -e 'devtools::install(quick = TRUE, upgrade = "never")', or with
# remotes::install_github()), since the script calls library(PolyploidNet)
# and reads the data with system.file(). It also needs Java and the
# PhyloNet jar; point the environment variable PHYLONET_JAR at the jar
# before running:
#
#   PHYLONET_JAR=/path/to/PhyloNet.jar Rscript leucanthemopsis.R [outdir]
#
# The optional `outdir` (default: inst/extdata when run from the package
# source, else the working directory) receives leucanthemopsis_result.rds
# and example_result.rds (the small example, used by the vignette when
# PhyloNet is not available).

library(PolyploidNet)

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) {
  args[1]
} else if (dir.exists(file.path("inst", "extdata"))) {
  file.path("inst", "extdata")
} else {
  "."
}

jar <- Sys.getenv("PHYLONET_JAR")
if (!nzchar(jar)) {
  stop("Set the environment variable PHYLONET_JAR to the PhyloNet jar.")
}
set_phylonet(jar)

# Strip the local jar path before saving, so no local paths are shipped.
save_result <- function(res, file) {
  res$settings$jar <- basename(res$settings$jar)
  saveRDS(res, file)
  message("Saved ", file)
}

## Leucanthemopsis --------------------------------------------------------
mainz <- read_matlab_input(
  system.file("extdata", "Input_Mainz.txt", package = "PolyploidNet"),
  polyploids = c(LPS119_7 = 4L, LPS150_1 = 4L, LPS168_9 = 6L, LPS189 = 6L)
)
print(check_alleles(mainz$trees, mainz$alleles, outgroup = "IA2170"))

time <- system.time(
  res <- assign_homoeologs(mainz$trees, mainz$alleles, outgroup = "IA2170")
)
print(res)
print(summary(res))
cat("Elapsed:", round(time[["elapsed"]], 1), "s\n")
save_result(res, file.path(outdir, "leucanthemopsis_result.rds"))

## Small example (for the vignette) ---------------------------------------
ex <- read_matlab_input(
  system.file("extdata", "example.txt", package = "PolyploidNet"),
  polyploids = c(T = 4L)
)
ex_res <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "O")
print(ex_res)
save_result(ex_res, file.path(outdir, "example_result.rds"))

## Leucanthemopsis with rooted gene trees (printed, not saved) -----------
rooted <- root_gene_trees(mainz$trees, mainz$alleles, outgroup = "IA2170")
print(attr(rooted, "rooting"))
res_rooted <- assign_homoeologs(rooted, mainz$alleles, outgroup = "IA2170")
print(res_rooted)
print(summary(res_rooted))
