# Leucanthemopsis (Oberprieler et al. 2017, Fig. 4): four nuclear loci (B12,
# B20, C12, C16) and one plastid tree, read as g1..g5; two tetraploids and two
# hexaploids. Results and discussion: docs/leucanthemopsis-comparison.md in the
# package repository.
#
#   Rscript leucanthemopsis.R            built-in engine (about 3 minutes)
#   Rscript leucanthemopsis.R probabilities [file]
#                                        parent_probabilities() (some hours on 4
#                                        cores); saves the results in the file
#   Rscript leucanthemopsis.R phylonet   also the original pipeline with
#                                        PhyloNet 3.8.2 (needs Java and
#                                        install_phylonet("3.8.2"))

library(PolyploidNet)
args <- commandArgs(trailingOnly = TRUE)
with_phylonet <- "phylonet" %in% args
cores <- if (.Platform$OS.type == "windows") 1L else 4L

d <- read_matlab_input(
  system.file("extdata", "Input_Mainz.txt", package = "PolyploidNet"),
  polyploids = c(LPS119_7 = 4L, LPS150_1 = 4L, LPS168_9 = 6L, LPS189 = 6L)
)
trees <- root_gene_trees(d$trees, d$alleles, outgroup = "IA2170")
print(check_alleles(trees, d$alleles, outgroup = "IA2170"))

if ("probabilities" %in% args) {
  # species names instead of the codes
  name <- c(IA2170 = "Castrilanthemum", LPS131 = "Hymenostemma", LPS135 = "Prolongoa", LPS134 = "pulverulenta",
            LPS138 = "bilbilitanum", LPS163 = "virescens", LPS166 = "pectinata", LPS064 = "alpina", LPS181 = "tomentosa",
            LPS119_7 = "alpina 4x", LPS150_1 = "spathulifolia", LPS168_9 = "cuneata", LPS189 = "longipectinata")
  a <- d$alleles
  poly <- a$ploidy > 2L
  a$species <- unname(name[a$species])
  a$accession[poly] <- a$species[poly]
  file <- if (length(args) > 1L) args[2L] else "leucanthemopsis-probabilities.rds"
  cat("\n### Probabilities of the parents, all polyploids in one tree\n")
  p <- parent_probabilities(trees, a, outgroup = "Castrilanthemum", leave_out = TRUE, cores = cores,
                            file = paste0(file, ".chains"), progress = TRUE)
  saveRDS(p, file)
  print(p)
  print(p$links, digits = 2, row.names = FALSE)
  print(p$polyploid_parents, digits = 2, row.names = FALSE)
  print(p$leave_out, digits = 2, row.names = FALSE)
  cat("\n### Would more loci help?\n")
  more <- loci_needed(p, loci = c(10, 20), replicates = 8, cores = cores)
  print(more)
  cat("\n### Are there hybrids among the diploids?\n")
  h <- parent_probabilities(trees, a, outgroup = "Castrilanthemum", hybrids = TRUE, cores = cores,
                            file = paste0(file, ".hybrids"), progress = TRUE)
  saveRDS(list(probabilities = p, loci = more, hybrids = h), file)
  print(h)
  quit()
}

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
                     cores = cores)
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
