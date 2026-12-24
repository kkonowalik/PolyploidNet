# Leucanthemopsis (Oberprieler et al. 2017, Fig. 4): four nuclear loci (B12,
# B20, C12, C16) and one plastid tree, read as g1..g5; two tetraploids and two
# hexaploids. Results and discussion: docs/leucanthemopsis-comparison.md in the
# package repository.
#
#   Rscript leucanthemopsis.R            built-in engine (about 3 minutes)
#   Rscript leucanthemopsis.R phylonet   also the original pipeline with
#                                        PhyloNet 3.8.2 (needs Java and
#                                        install_phylonet("3.8.2"))

library(PolyploidNet)
with_phylonet <- "phylonet" %in% commandArgs(trailingOnly = TRUE)

d <- read_matlab_input(
  system.file("extdata", "Input_Mainz.txt", package = "PolyploidNet"),
  polyploids = c(LPS119_7 = 4L, LPS150_1 = 4L, LPS168_9 = 6L, LPS189 = 6L)
)
trees <- root_gene_trees(d$trees, d$alleles, outgroup = "IA2170")
print(check_alleles(trees, d$alleles, outgroup = "IA2170"))

cat("\n### Permutation method (as published)\n")
perm <- assign_homoeologs(trees, d$alleles, outgroup = "IA2170", method = "permutation")
print(perm)

cat("\n### Search method\n")
search <- assign_homoeologs(trees, d$alleles, outgroup = "IA2170", method = "search")
print(search)

cat("\n### How many parents does each polyploid need?\n")
print(compare_subgenomes(trees, d$alleles, outgroup = "IA2170"))

cat("\n### The same question with the coalescent likelihood\n")
who <- infer_parents(trees, d$alleles, outgroup = "IA2170",
                     cores = if (.Platform$OS.type == "windows") 1L else 4L)
print(who)

cat("\n### Two subgenomes for the hexaploids, as in Fig. 4a, one for the tetraploids\n")
few <- c(LPS119_7 = 1, LPS150_1 = 1, LPS168_9 = 2, LPS189 = 2)
res <- assign_homoeologs(trees, d$alleles, outgroup = "IA2170", subgenomes = few)
print(res)
print(mul_to_network(res))

cat("\n### Bootstrap of the loci\n")
print(homoeolog_support(trees, d$alleles, outgroup = "IA2170", type = "bootstrap", replicates = 100,
                        subgenomes = few, starts = 3, iterations = 5, reference = res))

if (with_phylonet) {
  cat("\n### Original pipeline with PhyloNet's own MDC search\n")
  pn <- assign_homoeologs(trees, d$alleles, outgroup = "IA2170", engine = "phylonet")
  print(pn)
}
