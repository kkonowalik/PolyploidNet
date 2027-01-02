# PolyploidNet 0.6.0

## How probable is every possible parent?

* **`parent_probabilities()`** puts all diploids and all polyploids into one species
  tree and visits thousands of possible trees, each as often as it is probable. It
  gives the probability that a polyploid is an allopolyploid, of every possible
  parent and combination of parents, and of groups of related species, if the data
  cannot tell which of them it was.
* **Polyploids as parents** are part of the same analysis: 4x + 2x, 4x + 4x or
  6x + 2x for an octoploid, uneven ploidies, and so on. No order has to be assumed.
  A parent can also be a relative of several polyploids of the data set. If only a part of the
  genomes of a parent is found again, the column `part` says how much.
  If the data cannot tell which of several related polyploids was the parent, the printout and
  `polyploid_groups` give the probability for all of them together.
  "Relative of P" means a parent with a genome that, among these, only P has.
* **High ploidies:** one cross that explains all genomes of an 8x to 22x, for example 12x with 10x, counts as a
  simpler explanation than many different parents (`cross_prior`).
* **Several accessions of a species** are analysed separately, but in the same tree.
  The result says how probable it is that they have a common origin, and that they have
  the same parents, for all of them and for every pair. There is also a summary for the
  species.
* **Parents that were not sampled or are extinct** are recognised if their lineage
  branched off before several of the sampled species separated.
* **Diploids that are hybrids** can be included with `hybrids = TRUE`. The charts show
  them with their parents. If the trees do not agree whether a polyploid is closer to the hybrid or to one of its
  parents, the result also has the probability of both together.
* **Sets of gene trees** (a posterior sample, or all most parsimonious trees) can be used as well as one final
  tree per locus.
* **The possible crosses follow from the ploidies by themselves**, for any ploidy: the table
  `crosses` gives the probability of each kind (for example 4x + 2x, or 6x + 6x), and
  `possible_crosses()` lists them before the analysis, also those that cannot be recognised
  (for example a tetraploid from a triploid and a diploid).
* **The calculation runs until the result is precise enough** (`precision`), so that
  independent runs agree. `error` shows how much a probability would change in another run.
  With `leave_out = TRUE` there are also the lowest and highest probability without one of
  the loci.
* **Large data sets**, for example 20 diploids and 12 polyploids from 4x to 22x. No possible parent is
  excluded to save time. With a `file`, a long calculation can be interrupted and continued.
* **Chains that find the good trees late** do not blur the result: the program finds out from where on every chain
  counts (after 25% to 70% of its cycles). If the chains do not agree on the direct parents of a polyploid, a note names it.
* **Related polyploids and hybrids change together:** several related polyploids can get or lose a parent in one step, and a
  hybrid and its closest relative can exchange their roles. One species alone could hardly make such changes, and chains stayed
  in worse trees. Notes name the hybrids that remain doubtful.
* **`loci_needed()`** estimates how many loci would give a clear answer.

## New charts

* **`plot(x)`** draws a flow chart of the origins: the diploids with their tree at the top,
  and one floor for every ploidy below. Lines lead from the probable parents to
  the polyploids; their width is the probability, and the numbers are the
  probability and its range (without one of the loci, or between accessions). It
  can show one box per species or per accession.
* `plot(x, "network")`: the most probable species tree, with one column for each ploidy: the
  tetraploids next to the diploids, then the hexaploids, and so on. Lines lead to every
  polyploid from its parents, also from another polyploid.
* `plot(x, "parents")`: all possible parents of each polyploid as bars.

## Other changes

* `infer_parents()` gives the same results as before and is up to twice as fast.
* `polyploids = ` also accepts the name of a species, for all its accessions, in
  `parent_probabilities()`, `infer_parents()` and `compare_subgenomes()`.
* `polyploid_parents()` uses the same rule for the ploidies as `parent_probabilities()`: a
  triploid can come from a tetraploid, but a hexaploid not directly from a pentaploid.

# PolyploidNet 0.5.0

## Auto- or allopolyploid, and how many parents?

* **`infer_parents()`** finds from how many different parents the genomes of a
  polyploid come, which diploids are closest to them, how many chromosome sets
  each of them contributed, and from which parent every allele comes. All of these
  have a support value or a probability. It uses the probability of the gene trees
  under the multispecies coalescent, summed exactly over all ways to distribute the
  alleles, instead of the number of extra lineages.
* On 350 new simulated data sets it was right more often than
  `compare_subgenomes()` and than every other program that we tried:
  `docs/tool-comparison.md`.
* It works up to 22x. Polytomies count as all their resolutions, several gene trees
  per locus and several accessions can be used, and `bootstrap` tests the number of
  parents with simulated data.
* `assign_homoeologs()` and `homoeolog_support()` accept its result as
  `subgenomes`, to get a MUL tree with one subgenome per parent.
* The published permutation method and `compare_subgenomes()` are unchanged.

## Tests of the method

* The comparison with other programs was repeated with new data: 50 data sets for
  each of seven cases, among them an allo-octoploid and an autotetraploid with a
  very close relative.
* New simulations of high ploidies, auto- and allopolyploids, and gene trees
  estimated from sequences for `infer_parents()`: `docs/validation.md`.

# PolyploidNet 0.4.0

## Weakly supported branches

* `collapse_branches()` removes branches of gene trees that have low support
  (bootstrap values, posterior probabilities) or practically no length. The
  resulting polytomies count as their best resolution, as always.
* `consensus_gene_trees()` makes one tree per locus from a tree set: majority
  rule or strict consensus.
* `assign_homoeologs()`, `compare_subgenomes()`, `homoeolog_support()` and
  `check_alleles()` say so if gene trees have internal branches of (almost)
  zero length, as maximum likelihood programs and bootstrap trees do. In
  simulations with short sequences, removing them was the most useful
  preparation of the gene trees.
* Support values in comments (consensus trees of MrBayes and TreeAnnotator,
  FigTree, branch labels of RAxML) are now read as node labels.
* `root_gene_trees()` keeps every support value on its branch, also if the tree
  already had another root. (Support values were not used before this version,
  so earlier results are not affected.)

## Autopolyploid or allopolyploid

* `compare_subgenomes()` has two new columns: `by_chance`, how many extra
  lineages another subgenome can save without another parent, and
  `another_parent`, whether there is evidence for one. **The limit of 2 that was
  recommended before is right only for the last subgenome of polyploids with
  about two sequences per genome.** Otherwise it is about one per locus or more,
  and the old limit took many autopolyploids for allopolyploids. Please check
  such results of version 0.3.0 again.

## Tests of the method

* Simulations with gene trees estimated from sequences (maximum likelihood,
  MrBayes, parsimony), and a comparison with AllCoPol, MPAllopp, Polyphest,
  GRAMPA and PADRE on the same data: `docs/validation.md` and
  `docs/tool-comparison.md` in the repository, scripts in `inst/scripts`.

## Other changes

* Ready-made packages for Windows and macOS are attached to the releases on
  GitHub, so that no compiler is needed.
* `infer_network_phylonet()` shows PhyloNet's own message if it returns no
  network, and runs it once more if it ended without any message.
* Names with an apostrophe that are not in quotes (`B's`) can be read.

# PolyploidNet 0.3.0

## Built-in engine

* The MDC search is now part of the package (C++), so neither Java nor
  PhyloNet is needed. It counts extra lineages exactly as PhyloNet does, is
  much faster (the published example takes 0.04 seconds instead of 9), and
  finds better trees where PhyloNet's default
  search misses them (*Leucanthemopsis*: 133 extra lineages with the published
  method instead of 190). **Results can therefore differ from those of version
  0.2.0**; use `engine = "phylonet"` to get the old ones. The published example
  gives the same result with both.
* `gene_trees = "unrooted"` ignores the roots of the gene trees and uses the
  best root of each.

## Assignment

* `method = "search"` looks for the best assignment and the best tree
  together. It works for high ploidies (22x with ten loci: 16 seconds) and is used
  automatically when the permutation method would need more than `max_runs`
  candidates. Previously such analyses stopped with an error.
* Odd ploidies are allowed (a triploid has two subgenomes, one with a single
  allele per locus).
* `subgenomes`: fewer subgenomes than ploidy / 2, for polyploids that got
  several genomes from one parent, or more (up to the ploidy), for example
  three for a triploid with genomes of three species. `compare_subgenomes()`
  helps to choose the number and to tell auto- from allopolyploids.
* A column `subgenome` in the allele table fixes the subgenome of alleles for
  which it is known from other data (phased genomes, repeats, k-mers, in-situ
  hybridisation).
* `pool_accessions = TRUE`: accessions of one polyploid species share their
  subgenomes.
* `ties = "all"` follows every equally good assignment; all equally good MUL
  trees and their consensus are returned.
* `cores` and `seed`; results do not depend on the number of cores.

## Several gene trees per locus, and support

* `tree_sets()` and `read_tree_sets()` take samples of trees per locus:
  posterior samples (MrBayes, BEAST) or equally parsimonious trees (PAUP*,
  TNT, MPBoot). `sets = "average"` or `"best"` says how they are used.
* `homoeolog_support()`: support for every allele, clade and origin from the
  tree sets, by bootstrapping the loci, or by leaving out one locus at a time.

  Equally good assignments are drawn at random in every replicate, and equally
  good trees share its weight, so ties do not inflate the support.

## Interpretation and networks

* `polyploid_parents()` finds polyploids that are parents of other polyploids
  (4x to 8x, 8x + 4x to 12x). `homoeolog_support()` gives the support.
* `polyploid_origins()`, `mul_to_network()` (extended Newick for Dendroscope),
  `write_network()`.
* `infer_network_phylonet()` runs PhyloNet's network method for
  allopolyploids (`InferNetwork_MP_Allopp`, needs PhyloNet 3.8.5).
* `install_phylonet()` downloads PhyloNet 3.8.5 or 3.8.2. `engine =
  "phylonet"` needs 3.8.2, because `Infer_ST_MDC` of 3.8.5 stops with an error
  on some data sets.
* `simulate_gene_trees()` simulates gene trees under the coalescent.

## Changes to existing functions

* Tree files are read by a reader of the package instead of `ape`: NEXUS with
  translation tables, trees over several lines, `[&U]` / `[&R]`, and TNT files.
  Quotes around tip labels are removed. Files without a usable tree give an
  error.
* `root_gene_trees()` accepts several outgroup species, and there is a warning
  if gene trees that are treated as rooted look unrooted.
* Loci that are in the allele table but have no gene tree are ignored with a
  note.
* `assign_homoeologs()`: new arguments come before `max_runs`, `jar`,
  `workdir` and `keep_files`, so name these arguments. `pairings` has a new
  column `polyploid`, `summary()` uses it instead of `accession`.
* Installing from source needs a C++ compiler (Rtools on Windows, the Xcode
  command line tools on macOS).

# PolyploidNet 0.2.0

* Input files are read with an explicit encoding, so results no longer depend
  on the locale.
* New `root_gene_trees()` roots gene trees on the alleles of an outgroup
  species (outgroup clade, else the first outgroup allele; trees without an
  outgroup allele are left alone) and records what was done in a `"rooting"`
  attribute. Node labels (e.g. MrBayes posteriors) are kept on the right
  nodes.
* `check_alleles()` notes polytomies and unrooted gene trees; polytomies are
  never resolved.
* The package has a sole author, and a `CITATION` pointing to Oberprieler et
  al. (2017).
* Step 2 runs each distinct assignment only once (duplicates are removed).
* `extra_lineages` is now the score of the returned rooted tree;
  PhyloNet's own score is in `phylonet_extra_lineages`.
* Results gain a `notes` field.
* Step files are named by index rather than by species name.
* Continuous integration on Linux, macOS and Windows (R release and R 4.1).

# PolyploidNet 0.1.0

* First version.
