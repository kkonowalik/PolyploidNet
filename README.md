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
search, any ploidy level up to 22x and more, several gene trees per locus,
support values, and polyploids that are parents of other polyploids.

`infer_parents()` goes a step further. It calculates how probable the gene trees
are with one, two, three or more parents, and so tells auto- from allopolyploids,
finds the parents and how many chromosome sets each of them contributed, and says
how sure all this is. `parent_probabilities()` gives the probability of *every* possible
parent, also of other polyploids, and of parents that were not sampled.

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

**Without a compiler:** look at the
[releases](https://github.com/kkonowalik/PolyploidNet/releases). If the latest
one has a file for your system and version of R (such as "Windows, for R 4.5"),
download it, keep its name, and install it with

```r
install.packages("ape")
install.packages(file.choose(), repos = NULL)   # choose the downloaded file
```

## Quick start

The example of the paper: ten gene trees, four diploid species (`O` is the
outgroup) and a tetraploid `T`.

```r
library(PolyploidNet)
ex <- read_matlab_input(
  system.file("extdata", "example.txt", package = "PolyploidNet"),
  polyploids = c(T = 4L)
)
who <- infer_parents(ex$trees, ex$alleles, outgroup = "O")
who                       # auto or allo? which parents? with support
plot(who)

p <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O")
p                         # how probable is every possible parent?
plot(p)

res <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "O")
res                       # alleles of each subgenome, origin, MUL tree
plot(res)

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
# `outgroup` is the name in the column `species`
trees <- root_gene_trees(trees, tab, outgroup = "Species1")
trees <- collapse_branches(trees, length = 1e-5)   # for maximum likelihood trees
check_alleles(trees, tab, outgroup = "Species1")   # fix any errors reported
res <- assign_homoeologs(trees, tab, outgroup = "Species1")
```

- **Tree files**: Newick or NEXUS (MrBayes, BEAST, PAUP\*, IQ-TREE, ...) and
  TNT (saved with taxon names, `taxname=;`).
- **Tip labels**: the allele table has to use them exactly as they are in R
  (`trees[[1]]$tip.label`): without quotes around a label.
  `allele_table_template()` copies them for you. The same label may be used in
  several gene trees.
- **Encoding**: a plain "CSV" from Excel may not be UTF-8. If it has letters
  such as "ł" or "é", say which encoding it is, for example
  `read_allele_table("alleles.csv", encoding = "cp1250")` (Central European
  Windows) or `"windows-1252"` (Western European).
- **Roots**: trees of MrBayes and many other programs are unrooted. Root them
  with `root_gene_trees()`, or use
  `assign_homoeologs(..., gene_trees = "unrooted")`, which ignores the roots.
- **Polytomies** are kept and never resolved at random: each one counts as
  its best resolution for the species tree.
- **Branches without support**: maximum likelihood programs and bootstrap
  trees resolve every node, even if no character supports it. Such branches
  have (almost) no length, and their order is arbitrary. Remove them with
  `collapse_branches(trees, length = 1e-5)`; with short sequences this made
  the biggest difference in our
  [simulations](docs/validation.md#6-gene-trees-estimated-from-sequences).
  Consensus trees of MrBayes do not have them. Do not collapse much more:
  `support = 50` does no harm, but without all branches below 95% most of the
  information is gone.
- **Support values**: posterior probabilities (MrBayes, BEAST) are more reliable
  than quick approximate values such as those of `iqtree2 --abayes`, which were a
  bit too high in our [simulations](docs/validation.md#data-like-those-of-leucanthemum).

## Several gene trees per locus

Gene trees are estimates. Instead of one tree per locus you can use a sample
from a Bayesian analysis or all equally parsimonious trees, with the same
allele table. The best result is usually the same as with one good final tree per locus
([comparison](docs/validation.md#6-gene-trees-estimated-from-sequences)), but
the support values then include the uncertainty of the gene trees:

```r
# MrBayes or BEAST: the trees after the burn-in, 100 per locus
sets <- read_tree_sets(list(B12 = c("B12.run1.t", "B12.run2.t"),
                            B20 = c("B20.run1.t", "B20.run2.t"),
                            C12 = c("C12.run1.t", "C12.run2.t")),
                       burnin = 0.25, n = 100)
# or parsimony (PAUP*, TNT, MPBoot): all trees
sets <- read_tree_sets(c(B12 = "B12_mp.tre", B20 = "B20_mp.tre",
                         C12 = "C12_mp.tre"), burnin = 0)

sets <- root_gene_trees(sets, tab, outgroup = "Species1")
res <- assign_homoeologs(sets, tab, outgroup = "Species1")  # all trees together
homoeolog_support(sets, tab, outgroup = "Species1")         # one random tree per
                                                            # locus and replicate
```

With `sets = "best"`, every locus uses whichever of its trees fits best, which
makes sense for equally parsimonious trees. It is optimistic, so also look at
the support values.

## High ploidies

The published method tries every combination, which is possible up to
hexaploids, or octoploids with few loci. Above that, `assign_homoeologs()`
switches to a search that finds the assignment and the tree together
(`method = "search"`). A 22x polyploid with ten loci takes about 16 seconds on
one processor core, or 8 on two (`cores = 2`). With less effort (`starts = 4,
iterations = 5`) it takes 2 seconds, which is enough for a first look and for
the replicates of `homoeolog_support()`. For high polyploids:

- `infer_parents()` finds how many *different* parents the genomes come from, and
  how many chromosome sets came from each. Genomes from the same parent cannot be
  told apart. A 12x with one sequence per genome takes about 20 seconds, a 22x about
  13 minutes.
- `assign_homoeologs(..., subgenomes = who)` takes its result and gives a MUL tree
  with one subgenome per parent.
- Missing alleles are fine. The closeness of the parents to each other and to
  their relatives matters much more than the ploidy: see
  [`docs/validation.md`](docs/validation.md).

## How probable is every possible parent?

`parent_probabilities()` builds one species tree with all diploids and all
polyploids and visits thousands of versions of it, each as often as it is
probable. It answers:

- **Auto- or allopolyploid?** With a probability instead of "not decided".
- **Which parents?** Every diploid is a candidate, and every polyploid whose ploidy
  allows it. If the data cannot tell related species apart, look at the probability of
  the group.
- **Which combination?** For example, was an octoploid 4x + 4x, 6x + 2x, or a doubled
  4x? The crosses follow from the ploidies by themselves, and no order of events
  has to be assumed. Uneven ploidies (3x, 5x) work too. `possible_crosses()` lists what is
  compared, and the few crosses that cannot be recognised, such as a triploid bridge.
- **Is a parent missing?** A parent that was not sampled or is extinct is recognised if
  its lineage branched off before several of the sampled species separated.
- **Are there hybrids among the diploids?** With `hybrids = TRUE`, which is a good choice whenever hybrids are
  possible: if the analysis does not know of them, polyploids can get wrong parents. The charts show their
  parents, too.
- **How sure is this?** The calculation runs until the probabilities are precise enough
  (standard error 0.02), so that independent runs agree. With `leave_out = TRUE` there is also
  the range of the probability when one locus at a time is left out.
- **Do the accessions of a species have the same origin?** Every accession of a polyploid
  is analysed separately, but in the same tree. The result gives the probability of
  a common origin and of the same parents. If they agree, pool them
  (`pool_accessions = TRUE`) for a clearer answer. If not, the species arose more
  than once, or the name covers more than one species.
- **Would more loci help?** `loci_needed()` simulates data like yours with more loci.

`plot(p)` draws all this as a flow chart: the diploids with their tree at the top, and
one floor for each ploidy below. The width of a line is the probability that
this is a parent. `plot(p, by = "accession")` shows every accession, and
`plot(p, "network")` the species tree with one column for each ploidy, and lines from the
parents to every polyploid.

![Flow chart of the origins of four polyploids of Leucanthemopsis](man/figures/leucanthemopsis-floors.png)

This is the chart for the *Leucanthemopsis* data of the paper (five loci). Every line has the
probability that this is a parent, and in brackets its range without any one of the loci:

| Polyploid | Type (range) | What the data say about the parents |
|---|---|---|
| *longipectinata* (6x) | allopolyploid 0.93 (0.90-1.00) | *alpina* or *tomentosa*, or a relative of them (0.95), and a lineage that branched off before all sampled *Leucanthemopsis* (0.88) |
| *cuneata* (6x) | allopolyploid 0.72 (0.50-0.81) | the tetraploid *spathulifolia* (0.59); the genomes are from the *pectinata* - *pulverulenta* group (above 0.99) |
| *spathulifolia* (4x) | allopolyploid 0.63 (0.41-0.77) | *pectinata* or *virescens*, or a relative of them (0.91); *pulverulenta* is a possible second one (0.25) |
| *alpina* (4x) | autopolyploid 0.73 (0.44-0.77) | *alpina* or *tomentosa*, or a relative of them (0.93) |

So every polyploid gets its most probable type and parents, and one can see how far to trust
them: only the first line is well supported, and for the others five loci are too few. A second,
independent calculation differed by 0.04 at most in these numbers.

The same result as a network, `plot(p, "network")`:

![Network of four polyploids of Leucanthemopsis, with one column for each ploidy](man/figures/leucanthemopsis-network.png)

In our tests the probabilities could be taken literally: when the parents had a
probability above 0.98, they were right in 249 of 249 simulated data sets, and between 0.5 and 0.7
in 7 of 12 ([`docs/validation.md`](docs/validation.md), section 7). Wrong gene trees
make them too high, so with real data look at the range as well.

## Polyploids as parents of polyploids

A tetraploid can double to an octoploid, or cross with an octoploid to give a
12x. The new polyploid then has the whole set of subgenomes of its polyploid
parent. `parent_probabilities()` says how probable this is. For high ploidies, or to
get the subgenomes themselves, analyse all polyploids together with
`method = "search"`:

```r
res <- assign_homoeologs(trees, tab, outgroup = "Species1", method = "search")
polyploid_parents(res)      # e.g. "E; T" for a 12x that came from E (8x) and T (4x)
homoeolog_support(trees, tab, outgroup = "Species1",
                  reference = res)$polyploid_parents
```

In simulations this worked well, also for a 12x from an 8x that itself came
from two tetraploids. The gene trees cannot tell the parent from a close
relative with the same genomes, for example its extinct ancestor. Two
polyploids that arose independently from the same diploids are told apart only
if these diploids, or close relatives, are in the data. See
[`docs/validation.md`](docs/validation.md), section 5.

## Known subgenomes

If you already know which subgenome some alleles belong to, from a phased
genome, subgenome-specific repeats or k-mers, in-situ hybridisation or
linkage, add a column `subgenome` to the allele table with any names (`"A"`,
`"B"`, ...) and leave the others empty. These alleles are then kept together
across the loci, and the search only assigns the rest.

## What to keep in mind

- **Allopolyploid or autopolyploid?** The best assignment puts alleles that
  differ by chance into different subgenomes. The MUL tree therefore often
  shows two parents, also for an autopolyploid, when the possible parents are
  closely related. Use `infer_parents()` or `parent_probabilities()` to decide. "Not
  decided" is a result as well: with few loci, one parent and two close ones often
  explain the gene trees equally well. (`compare_subgenomes()` is a quicker, simpler check.)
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

## Comparison with other programs

Six programs on the same simulated gene trees with known parents: 50 data sets for
each case, 10 loci, one sequence per genome, maximum likelihood trees from
sequences of 500 bp. The numbers say in how many of the 50 data sets exactly the
right parents of the polyploid were found.

| | 4x allo | 4x allo, close parents | 4x allo, very close parents | 4x auto | 4x auto, very close relative | 6x allo | 8x allo | **all** | Seconds (4x) |
|---|---|---|---|---|---|---|---|---|---|
| **PolyploidNet**, `parent_probabilities()` | 48 | 50 | 34 | 50 | 43 | 50 | 50 | **93%** | 42 |
| **PolyploidNet**, `infer_parents()` | 48 | 50 | 31 | 49 | 44 | 50 | 50 | **92%** | 0.2 |
| PolyploidNet, `compare_subgenomes()` | 47 | 46 | 27 | 49 | 42 | 50 | 48 | 88% | 0.2 |
| [Polyphest](https://github.com/NakhlehLab/Polyphest) | 48 | 45 | 27 | 48 | 36 | 50 | 44 | 85% | 0.5 |
| [MPAllopp](https://github.com/NakhlehLab/PhyloNet) (PhyloNet) | 47 | 50 | 37 | 28 | 8 | 50 | 2 of 20 | 69% | 3 |
| [GRAMPA](https://github.com/gwct/grampa) | 46 | 47 | 36 | 27 | 11 | - | - | 67% | 1.0 |
| PolyploidNet, best MUL tree only (2017 method) | 48 | 50 | 39 | 28 | 8 | 50 | 8 | 66% | 0.05 |
| PADRE | 47 | 47 | 29 | 37 | 18 | 49 | 5 | 66% | 0.2 |
| [AllCoPol](https://github.com/AGOberprieler/allcopol) (10 data sets each) | 10 of 10 | 10 of 10 | 7 of 10 | 7 of 10 | 1 of 10 | 10 of 10 | - | 75% | 110 |

- `parent_probabilities()` and `infer_parents()` were right more often than every other
  program, and the difference to the next one, Polyphest, is more than chance (p = 0.000007
  and 0.00004). The two find the same parents nearly always; the first one also gives the
  probability of every alternative.
- They are not the best in every case. The programs that look for the fewest extra
  lineages, and GRAMPA, recognised more allotetraploids with very close parents,
  because they take nearly every polyploid for an allopolyploid, autopolyploids
  included.
- They also say how sure they are: when the parents had a probability above 0.95, they were
  right in all of 308 data sets, and with 0.5 to 0.6 in 37 of 50.
- We know our own program best, and the simulation suits methods that model
  incomplete lineage sorting. Please read the details, the results on real data and
  the limits in [`docs/tool-comparison.md`](docs/tool-comparison.md).

**Which tool when?**

| You want to ... | Use |
|---|---|
| know how probable every possible parent is, also other polyploids, unsampled parents and hybrids, or compare accessions | **PolyploidNet** with `parent_probabilities()` |
| decide quickly between auto- and allopolyploidy, or find out how many parents a polyploid has | **PolyploidNet** with `infer_parents()`; **Polyphest** as a check with another idea |
| know which allele belongs to which parental genome, with support values | **PolyploidNet** (or AllCoPol, slower) |
| analyse a high polyploid, up to 22x, or a polyploid that is itself a parent | **PolyploidNet** |
| use several sequences per genome or species, incomplete data, or several gene trees per locus | **PolyploidNet**, AllCoPol, MPAllopp |
| analyse hundreds of loci with one sequence per genome and several polyploids | **Polyphest** |
| estimate a network with hybridisation among the diploid species as well | **MPAllopp**, from R with `infer_network_phylonet()` |
| find out where a genome duplication happened, and count gene duplications and losses | **GRAMPA** |
| look at conflicts between a few gene trees in a graphical program | **PADRE** |
| use all the information in the alignments of a few loci, or date the origin | [homologizer](https://doaj.org/article/5bbb3af417c44b5aba811646e30ad10b), AlloppNET |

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
[`inst/matlab`](inst/matlab). They were published with the
[paper](https://doi.org/10.1111/2041-210X.12694) as its supporting information
"Data S1". (The paper also names a Dryad entry, 10.5061/dryad.t8dm8, but this
DOI was not registered when we tried it in December 2026.) The example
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
