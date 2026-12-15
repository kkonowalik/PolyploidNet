# PolyploidNet

PolyploidNet assigns the alleles of polyploid individuals to their parental
subgenomes and builds a multilabelled (MUL) species tree, in which each
subgenome appears as its own tip. It is an R reimplementation of the
permutation method published by Oberprieler, Wagner, Tomasello & Konowalik
(2017, *Methods in Ecology and Evolution* 8: 835-849,
[doi:10.1111/2041-210X.12694](https://doi.org/10.1111/2041-210X.12694)),
which is the source of the method and the reference to cite (see
[Citation](#citation)). The allele assignment chosen is the one that
minimises deep coalescences (MDC) across all gene trees. The MDC
species-tree inference is done by
[PhyloNet](https://phylogenomics.rice.edu/html/phylonet.html), called as an
external program. The MUL tree can then be turned into a network with tools
such as PADRE or Dendroscope.

## Installation

```r
# install.packages("remotes")
remotes::install_github("kkonowalik/polyploid_species_networks")
```

To also build the getting-started vignette (needs the `knitr` and
`rmarkdown` packages), use

```r
remotes::install_github("kkonowalik/polyploid_species_networks",
                        build_vignettes = TRUE)
vignette("getting-started", package = "PolyploidNet")
```

## Requirements

- R >= 4.1 (the only other R package needed is `ape`).
- Java >= 8 (`java -version` in a terminal should work).
- PhyloNet 3.8.2: download `PhyloNet.jar` from
  <https://phylogenomics.rice.edu/html/phylonet.html>, save it anywhere, and
  tell PolyploidNet where it is:

  ```r
  library(PolyploidNet)
  set_phylonet("~/bin/PhyloNet.jar")   # for this session
  ```

  or set it permanently with a line `PHYLONET_JAR=~/bin/PhyloNet.jar` in
  your `~/.Renviron` (on Windows, for example
  `PHYLONET_JAR=C:/Users/me/PhyloNet.jar`, with forward slashes).
  PhyloNet 3.5.0 (used in the paper) also works; other versions run with a
  warning.

PolyploidNet is built on PhyloNet but is not part of it. PhyloNet is not
included in this package; please cite it as well when you publish results.

## Quick start

The example data from the paper: ten gene trees, four diploid species
(`O` is the outgroup) and one tetraploid, `T`.

```r
library(PolyploidNet)
set_phylonet("~/bin/PhyloNet.jar")

ex <- read_matlab_input(
  system.file("extdata", "example.txt", package = "PolyploidNet"),
  polyploids = c(T = 4L)
)
check_alleles(ex$trees, ex$alleles, outgroup = "O")   # validate the input
res <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "O")   # ~10 s
res              # pairings, ties, MUL tree (33 extra lineages)
plot(res)        # MUL tree, subgenomes coloured
write_mul_tree(res, "mul_tree.tre")
```

The example gene trees are already rooted and are used as they are, as in
the paper.

## Your own data

```r
trees <- read_gene_trees(c(B12 = "B12.tre", B20 = "B20.tre", C12 = "C12.tre"))
allele_table_template(trees, accessions = c("Acc1", "Acc2", "Poly1"),
                      file = "alleles.csv")   # draft: one row per tip
# Open alleles.csv in a spreadsheet: fill in `species` and `ploidy`
# (2, 4, 6, ...), and save it as CSV.
tab <- read_allele_table("alleles.csv")
trees <- root_gene_trees(trees, tab, outgroup = "Acc1")   # see below
check_alleles(trees, tab, outgroup = "Acc1")  # fix any errors reported
plot_alleles(trees, tab, locus = "B12")       # a tree, polyploids coloured
res <- assign_homoeologs(trees, tab, outgroup = "Acc1")
```

Tip labels can contain dots or hyphens, and the same label may be used in
several trees; the package renames everything internally before calling
PhyloNet. Labels with spaces work when the trees are built in R (by setting
`tip.label`). When trees are read from files, `ape` drops unquoted spaces
and keeps the quotes of quoted labels (`'A 1'` stays `'A 1'`, quotes
included; the NEXUS reader also drops the space), so check the tip labels
you get (`trees[[1]]$tip.label`) and use them exactly in the allele table;
`allele_table_template()` copies them for you.

### The allele table as CSV

`read_allele_table()` accepts comma- or semicolon-separated files (the
separator is detected), with or without a byte-order mark. The file should
be UTF-8: in Excel choose "Save as" > "CSV UTF-8 (comma delimited)". A file
saved as plain "CSV" by Excel is in the Windows code page of your system;
if it contains non-ASCII characters (for example "ł" or "é" in a species
name or note), `read_allele_table()` stops and asks you to say which
encoding it is in, for example

```r
# Central European Windows / Excel:
tab <- read_allele_table("alleles.csv", encoding = "cp1250")
# Western European Windows / Excel:
tab <- read_allele_table("alleles.csv", encoding = "windows-1252")
```

### Prepare your gene trees

- **Root them.** Trees from MrBayes and many other programs are unrooted,
  written with a basal trichotomy. PhyloNet treats every gene tree as
  rooted (an unrooted tree becomes a tree with a polytomy at the root),
  which changes the scores. `check_alleles()` notes every unrooted gene
  tree. `root_gene_trees(trees, tab, outgroup)` roots each tree on the
  alleles of the outgroup species. If the outgroup alleles are not
  monophyletic in a tree, that tree is rooted on the first outgroup allele
  (in table order); if a tree has no outgroup allele, it is left unchanged.
  A message lists such loci, and `attr(rooted, "rooting")` gives the method
  and the alleles used for every locus. Branch lengths are kept.
- **Polytomies are kept.** PolyploidNet never resolves polytomies: they are
  passed to PhyloNet as they are. `check_alleles()` notes how many each gene
  tree has (for an unrooted tree the basal trichotomy is not counted).
  `root_gene_trees()` only makes the new root bifurcating.
- **Branch lengths and support values** are removed before the trees go to
  PhyloNet, unless `branch_lengths = TRUE` (`Infer_ST_MDC_Time`), which
  needs branch lengths on every gene tree.

See the vignette for a full walk-through.

## Output

`assign_homoeologs()` returns a `polyploid_mdc` object:

- `pairings`: the alleles assigned to each subgenome, per accession and
  locus;
- `step1`, `step2`: every candidate tried in each permutation step, with
  its number of extra lineages, so you can inspect the alternatives;
- `ties`: where several candidates had the same best score. Step-2
  candidates that differ only by where the empty places go (a polyploid
  with fewer alleles than its ploidy at a locus, e.g. a hexaploid with one
  plastid allele) are the same mapping and are run once, so step-2 run
  counts and tie counts refer to distinct mappings. One exception remains:
  if the fixed (first) step-2 locus itself has two or more empty pairs,
  candidates that differ only by swapping the labels of those empty
  subgenomes are both kept and appear as ties;
- `mul_tree`: the MUL tree (`ape` `phylo`), rooted on the outgroup; its
  branch lengths are per-branch extra-lineage counts. If the outgroup is not
  monophyletic in the MUL tree, it is rooted on the first outgroup species
  instead (with a warning), and the result is still returned;
- `extra_lineages`: the MDC score (extra lineages) of the returned
  `mul_tree`, i.e. of the tree that is printed, plotted and exported. The
  tree PhyloNet infers is rooted by PhyloNet; after rooting it on the
  outgroup it is scored again with PhyloNet's `DeepCoalCount_tree`;
- `phylonet_extra_lineages`: PhyloNet's score for its own rooting of the
  same tree (printed too when it differs). With `branch_lengths = TRUE` the
  rooted tree cannot be rescored by the same criterion, so both are
  PhyloNet's score and a note says so;
- `notes`: anything you should know about the run (e.g. loci left out of a
  polyploid's steps); printed under "Notes:";
- `settings`: PhyloNet command and version, branch-length option, call.

`print()`, `summary()` and `plot()` methods are provided, and
`write_mul_tree()` saves the MUL tree as Newick. It uses
`ape::write.tree()`, which rewrites labels for Newick: spaces become `_`
and the characters `, : ; ( )` become `-` (so `L. alpina` is written as
`L._alpina`).

## Limitations

- Only even ploidy levels (4x, 6x, 8x, ...); odd ploidy stops with an error.
- In step 2 the first locus with at least two alleles of the polyploid is
  fixed and the pairs of every other locus are permuted against it.
- When several candidates tie, the first one is kept. Ties are broken in
  the same order as the original MATLAB code (checked command by command
  against its output for the example), so the same candidate is chosen. All
  ties are reported, but the alternatives are not followed further.
- Polytomies in the gene trees are passed to PhyloNet unchanged. This is a
  deliberate difference from the MATLAB code, whose steps 1 and 2 rewrote
  every gene tree through MATLAB's `phytreeread`/`getnewickstr`, turning
  polytomies into arbitrarily resolved binary trees with zero-length
  branches (its final run used the original trees). On trees with
  polytomies the step-1 and step-2 scores, and so the chosen pairings, can
  therefore differ from MATLAB's.
- PhyloNet's default `Infer_ST_MDC` search is not exhaustive: on the
  *Leucanthemopsis* data a better-scoring tree exists (see
  [`docs/leucanthemopsis-comparison.md`](docs/leucanthemopsis-comparison.md)).
- Each polyploid accession is analysed separately; subgenomes are not
  matched across several accessions of one species.
- The number of PhyloNet runs in step 2 grows as (p!)^(k-1), for p
  subgenomes (half the ploidy) and k loci (fewer when some loci have empty
  places). The run stops before calling Java if more than `max_runs`
  (default 100,000) runs would be needed.

## Original MATLAB code

The original MATLAB scripts by Florian Wagner, which this package
reimplements, are kept for reference in [`inst/matlab`](inst/matlab). They
were published with the paper on Dryad:
[doi:10.5061/dryad.t8dm8](https://doi.org/10.5061/dryad.t8dm8). The example
input (`example.txt`) and the *Leucanthemopsis* data set
(`Input_Mainz.txt`) from that archive are in `inst/extdata`;
`inst/scripts/leucanthemopsis.R` reruns the *Leucanthemopsis* analysis.

## Citation

The method implemented here was published in the paper below; if you use
PolyploidNet, please cite it (`citation("PolyploidNet")` gives the
reference):

> Oberprieler C, Wagner F, Tomasello S, Konowalik K (2017). A permutation
> approach for inferring species networks from gene trees in polyploid
> complexes by minimising deep coalescences. *Methods in Ecology and
> Evolution* 8: 835-849. <https://doi.org/10.1111/2041-210X.12694>

and PhyloNet (see its website for the current reference).

## Licence

GPL (>= 3).
