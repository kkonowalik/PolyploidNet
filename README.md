# PolyploidNet

PolyploidNet finds out where the genomes of polyploids came from. It takes
gene trees with several alleles per individual, assigns the alleles of each
polyploid to parental subgenomes, and builds a species tree in which every
subgenome is a tip of its own (a multilabelled or MUL tree), or a species
network.

It is an R version of the permutation method of Oberprieler, Wagner,
Tomasello & Konowalik (2017, *Methods in Ecology and Evolution* 8: 835-849,
[doi:10.1111/2041-210X.12694](https://doi.org/10.1111/2041-210X.12694)): the
best assignment is the one that needs the fewest deep coalescences ("extra
lineages") in all gene trees together. The package adds a fast built-in
search, any ploidy level up to 22x and more, several gene trees per locus, and
support values.

## Installation

```r
# install.packages("remotes")
remotes::install_github("kkonowalik/PolyploidNet", build_vignettes = TRUE)
vignette("getting-started", package = "PolyploidNet")
```

You need R 4.1 or later and a C++ compiler:
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows, the Xcode
command line tools on macOS (`xcode-select --install` in a terminal). Java and
PhyloNet are **not** needed, except for two optional functions
([below](#phylonet)). `build_vignettes = TRUE` needs the packages `knitr` and
`rmarkdown`; leave it out if you do not want the guide.

## Quick start

The example of the paper: ten gene trees, four diploid species (`O` is the
outgroup) and a tetraploid `T`.

```r
library(PolyploidNet)
ex <- read_matlab_input(
  system.file("extdata", "example.txt", package = "PolyploidNet"),
  polyploids = c(T = 4L)
)
res <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "O")
res                       # alleles of each subgenome, origin, MUL tree
plot(res)

compare_subgenomes(ex$trees, ex$alleles, outgroup = "O")   # one parent or two?
homoeolog_support(ex$trees, ex$alleles, outgroup = "O")    # support values
plot(mul_to_network(res))                                  # as a network
write_mul_tree(res, "mul_tree.tre")
```

## Your own data

```r
trees <- read_gene_trees(c(B12 = "B12.tre", B20 = "B20.tre", C12 = "C12.tre"))
allele_table_template(trees, accessions = c("Acc1", "Acc2", "Poly1"),
                      file = "alleles.csv")   # draft: one row per tip
# Open alleles.csv in a spreadsheet, fill in `species` and `ploidy`, and save
# it as "CSV UTF-8".
tab <- read_allele_table("alleles.csv")
trees <- root_gene_trees(trees, tab, outgroup = "Acc1")
check_alleles(trees, tab, outgroup = "Acc1")   # fix any errors reported
res <- assign_homoeologs(trees, tab, outgroup = "Acc1")
```

- **Tip labels**: the allele table has to use them exactly as R reads them
  (`trees[[1]]$tip.label`). `ape` drops unquoted spaces and keeps the quotes
  of quoted labels. The same label may be used in several gene trees.
- **Encoding**: a plain "CSV" from Excel may not be UTF-8. If it has letters
  such as "ł" or "é", say which encoding it is, for example
  `read_allele_table("alleles.csv", encoding = "cp1250")` (Central European
  Windows) or `"windows-1252"` (Western European).
- **Roots**: trees of MrBayes and many other programs are unrooted. Root them
  with `root_gene_trees()`, or use
  `assign_homoeologs(..., gene_trees = "unrooted")`, which ignores the roots.
- **Polytomies** are kept and never resolved at random: each one counts as
  its best resolution for the species tree.

## Several gene trees per locus

Gene trees are estimates. Instead of one tree per locus you can use a sample
from a Bayesian analysis or all equally parsimonious trees:

```r
sets <- read_tree_sets(list(B12 = c("B12.run1.t", "B12.run2.t"),
                            B20 = c("B20.run1.t", "B20.run2.t")),
                       burnin = 0.25, n = 100)          # MrBayes, BEAST
pars <- read_tree_sets(c(B12 = "B12_mp.tre", B20 = "B20_mp.tre"), burnin = 0)
sets <- root_gene_trees(sets, tab, outgroup = "Acc1")

res <- assign_homoeologs(sets, tab, outgroup = "Acc1")  # all trees together
homoeolog_support(sets, tab, outgroup = "Acc1")         # one random tree per
                                                        # locus and replicate
```

With `sets = "best"`, every locus uses whichever of its trees fits best, which
makes sense for equally parsimonious trees. It is optimistic, so also look at
the support values.

## High ploidies

The published method tries every combination, which is possible up to
hexaploids, or octoploids with few loci. Above that, `assign_homoeologs()`
switches to a search that finds the assignment and the tree together
(`method = "search"`). A 22x polyploid with ten loci takes seconds. For high
polyploids:

- `compare_subgenomes(..., k = 1:11)` shows how many *different* parents the
  data support. Genomes from the same parent cannot be told apart.
- `subgenomes = c(MyAccession = 4)` then uses that number.
- Missing alleles are fine. The closeness of the parents to each other and to
  their relatives matters much more than the ploidy: see
  [`docs/validation.md`](docs/validation.md).

## What to keep in mind

- **Allopolyploid or autopolyploid?** The best assignment puts alleles that
  differ by chance into different subgenomes. The MUL tree therefore often
  shows two parents, also for an autopolyploid, when the possible parents are
  closely related. Check with `compare_subgenomes()`.
- **A low score is not support.** Use `homoeolog_support()`, and simulate data
  like yours with `simulate_gene_trees()`.
- Up to 12 taxa and subgenomes (16 for the final tree) the best tree is found
  with certainty; above that, and with `method = "search"`, by a heuristic.
  The printout says how many starts reached the best score. If only few did,
  increase `starts` and `iterations`.
- Dating, branch lengths and gene flow between species are not modelled.
  Methods that work on the sequences, such as homologizer or AlloppNET, use
  more of the information but take much longer.

The *Leucanthemopsis* data of the paper are analysed again in
[`docs/leucanthemopsis-comparison.md`](docs/leucanthemopsis-comparison.md).

## PhyloNet

[PhyloNet](https://github.com/NakhlehLab/PhyloNet) (Nakhleh lab, Rice
University) is the program that the original scripts used. It is a separate
program and needs Java 8 or later. PolyploidNet can use it for two things:

```r
install_phylonet(c("3.8.5", "3.8.2"))    # downloads it from its authors

# 1. PhyloNet's own network method for allopolyploids, as an independent check
infer_network_phylonet(ex$trees, ex$alleles)                          # 3.8.5
# 2. the original pipeline with PhyloNet's MDC search
assign_homoeologs(ex$trees, ex$alleles, outgroup = "O", engine = "phylonet")
```

The second needs version 3.8.2, because this command stops with an error on
some data sets in 3.8.5. To use a jar you already have, call
`set_phylonet("path/PhyloNet.jar")` or set the environment variable
`PHYLONET_JAR`. Please cite PhyloNet when you use it.

## Original MATLAB code

The original MATLAB scripts by Florian Wagner are kept for reference in
[`inst/matlab`](inst/matlab). They were published with the paper on Dryad:
[doi:10.5061/dryad.t8dm8](https://doi.org/10.5061/dryad.t8dm8). The example
(`example.txt`) and the *Leucanthemopsis* data (`Input_Mainz.txt`) from that
archive are in `inst/extdata`. On the example the package tries the same
candidates in the same order and gives the published result. One deliberate
difference: the MATLAB scripts resolved polytomies at random in steps 1 and 2.

## Citation

If you use PolyploidNet, please cite the paper that describes the method
(`citation("PolyploidNet")`):

> Oberprieler C, Wagner F, Tomasello S, Konowalik K (2017). A permutation
> approach for inferring species networks from gene trees in polyploid
> complexes by minimising deep coalescences. *Methods in Ecology and
> Evolution* 8: 835-849. <https://doi.org/10.1111/2041-210X.12694>

## Licence

GPL (>= 3).
