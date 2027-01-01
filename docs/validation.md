# How well does it work? Checks and simulations for PolyploidNet 0.6.0

Sections 2 to 5 can be repeated with `inst/scripts/simulations.R`, section 6
with `inst/scripts/estimated-trees.R`, the simulations of section 7 with
`inst/scripts/parent-probabilities.R`, and most checks of section 1 are package
tests (`tests/testthat`). The comparison of 3,284 PhyloNet trees and the times
were done once and have no script. The gene trees of sections 2 to 5 and 7 are true
trees without estimation error, so real data will do worse; section 6 shows how
much. Other programs are compared in [tool-comparison.md](tool-comparison.md).

## 1. The built-in engine against PhyloNet

- **Same scores.** On 3,284 trees returned by PhyloNet 3.8.2 (all runs of the
  published example and of *Leucanthemopsis*), the built-in engine gives every
  tree the same number of extra lineages as PhyloNet.
- **Never worse, often better.** Its best tree never needs more extra lineages
  than PhyloNet's for the same input. On *Leucanthemopsis* it often needs
  fewer.
- **Checks that do not depend on PhyloNet** (in the tests): scores follow the
  definition; a polytomy gets the score of its best resolution (all 15 tried);
  an unrooted tree gets that of its best root (all tried); the best of all 105
  species trees is found, with all ties.
- **Above 12 taxa and subgenomes (16 for the final tree) a heuristic is used.**
  It was tested with 14 taxa, where the exact solution can still be computed.
  The thorough version for the final tree missed the best tree in about 1% of
  data sets with completely conflicting (random) gene trees. The quick version
  for the candidates of steps 1 and 2 missed it in 1-5% of simulated data sets,
  and in 42% of the random ones. The best candidates are therefore now
  examined a second time, more thoroughly.
- **Speed** (one core): the published example takes 0.04 seconds instead of 9
  with PhyloNet 3.8.2, *Leucanthemopsis* 2.4 seconds instead of 26.

In the pipeline the outgroup is kept at the root, PhyloNet's best tree may be
rooted elsewhere. Single scores in step 1 and 2 can therefore be higher than
PhyloNet's.

### The likelihood of `infer_parents()` (version 0.5.0)

- **The probabilities are exact.** They agree with known formulas, the
  probabilities of all possible gene trees add up to 1, and simulated gene trees
  are as frequent as calculated (all in the tests). An independent reviewer
  wrote a separate, slow calculation; for more than 800 random cases, among them
  pooled accessions, both gave the same results.
- **The search was compared with all possible trees** for three diploid species.
  For 60 random tetraploid data sets it always found the best tree for one and for
  two parents. For 56 hexaploid data sets with very short branches (all 330 trees
  tried) it always found the right best number of parents; in 4 of them, the score
  of another number of parents was too low, by 0.18 at most. The support of the
  parents differed from the exact one by less than 0.01 in most cases, and by 0.09
  at most.

## 2. The simulations of the 2017 paper

The design of Table 2 of the paper: three scenarios for the origin of a
tetraploid, 2, 6 or 10 loci, three population sizes, four formation times; 108
settings with 25 data sets each. Values: proportion of data sets with the
correct MUL tree.

| Loci | Ne | paper | permutation | search |
|---|---|---|---|---|
| 2 | 10,000 | 0.92 | 0.84 | 0.84 |
| 6 | 10,000 | 1.00 | 1.00 | 1.00 |
| 10 | 10,000 | 1.00 | 0.99 | 0.99 |
| 2 | 100,000 | 0.45 | 0.32 | 0.32 |
| 6 | 100,000 | 0.76 | 0.70 | 0.71 |
| 10 | 100,000 | 0.83 | 0.80 | 0.81 |
| 2 | 1,000,000 | 0.12 | 0.08 | 0.09 |
| 6 | 1,000,000 | 0.20 | 0.10 | 0.10 |
| 10 | 1,000,000 | 0.22 | 0.13 | 0.14 |
| **all** | | **0.61** | **0.55** | **0.56** |

The pattern is the same (correlation of the 108 settings: 0.95), but our
values are somewhat lower. We count a data set as correct only if the whole
MUL tree is correct and take the first of several equally good trees; the
paper may have counted differently, so the last column should not be read as a
loss of accuracy. The search method found a lower score than the permutation
method in 17% of the data sets and never a higher one, but this hardly
improved the accuracy: a lower score is not always closer to the truth.

## 3. High ploidies

Ten diploid species in five pairs and an outgroup, 8 loci. The genomes of the
polyploid come from two to six of the diploids. The gap is the time between
the split of a parent from its sister species and the formation of the
polyploid, in coalescent units (2 Ne generations). Values: proportion of
alleles that were assigned to a subgenome with the right parent (8 data sets
each); time on one core with less effort than the default (`starts = 4,
iterations = 5`).

| Ploidy | gap 1 | gap 1, 40% of alleles missing | gap 0.25 | gap 0.25, 40% missing | seconds |
|---|---|---|---|---|---|
| 4x | 1.00 | 0.99 | 0.75 | 0.70 | 0.1 |
| 6x | 1.00 | 0.95 | 0.87 | 0.71 | 0.2 |
| 8x | 1.00 | 0.96 | 0.81 | 0.73 | 0.3 |
| 12x | 0.98 | 0.97 | 0.78 | 0.70 | 0.6 |
| 16x | 1.00 | 0.91 | 0.72 | 0.61 | 1.0 |
| 22x | 0.99 | 0.96 | 0.68 | 0.65 | 2.6 |

With the default settings (10 starts, 20 iterations) a 22x polyploid with ten
loci takes 16 seconds on one core and 8 on two; 9 of the 10 starts
reached the same best score.

So 22x is no problem for the computation. What limits it is biology and
sequencing: closely related parents, and alleles that were not found.
Subgenomes from the same parent cannot be told apart (they are
interchangeable), which is why the right *parent* is counted here.

### Parents of high polyploids with `infer_parents()` (version 0.5.0)

`infer_parents()` also finds *how many* different parents there are, who they are,
and how many genomes came from each. New simulations as above (8 loci, one sequence
per genome, two per diploid species, 5 data sets for each line), compared with
`assign_homoeologs(method = "search")`:

| Ploidy | Parents | Gap | Alleles from the right parent: `assign_homoeologs()` | `infer_parents()` | All parents and numbers of genomes right: `assign_homoeologs()` | `infer_parents()` | Seconds, `infer_parents()` |
|---|---|---|---|---|---|---|---|
| 4x | 2 | 1 | 1.00 | 1.00 | 5 of 5 | **5 of 5** | 2 |
| 6x | 2 | 1 | 0.95 | 1.00 | 3 | **5** | 4 |
| 8x | 3 | 1 | 0.92 | 1.00 | 2 | **5** | 9 |
| 12x | 4 | 1 | 0.96 | 1.00 | 3 | **5** | 21 |
| 16x | 4 | 1 | 0.95 | 0.99 | 1 | **5** | 59 |
| 22x | 6 | 1 | 0.93 | 1.00 | 0 | **5** | 790 |
| 4x | 2 | 0.25 | 0.68 | 0.80 | 2 | 3 | 2 |
| 6x | 2 | 0.25 | 0.63 | 0.80 | 0 | 2 | 4 |
| 8x | 3 | 0.25 | 0.70 | 0.89 | 0 | 3 | 9 |
| 12x | 4 | 0.25 | 0.70 | 0.92 | 0 | 4 | 26 |
| 16x | 4 | 0.25 | 0.64 | 0.78 | 0 | 1 | 77 |
| 22x | 6 | 0.25 | 0.67 | 0.84 | 0 | 1 | 1110 |

- **With clearly different parents** (gap of 1) every parent and every number of
  genomes was right up to 22x.
- **With a gap of 0.25** the sister species of a parent is hardly less related to the
  polyploid than the parent itself, and 8 loci cannot always tell them apart. High
  ploidies suffer more, because all parents have to be right at once. Look at the
  support of each parent, and use more loci.
- These are only 5 data sets for each line, so the numbers are rough. With two
  sequences per genome, polyploids above 12x are analysed in parts and take
  longer. Alleles that are missing were not tested here.

## 4. Autopolyploid or allopolyploid?

A tetraploid formed from one species (auto) or from two sister species (allo)
that had split a given time before. Values: proportion of 100 data sets called
allopolyploid, by the MUL tree alone, or if a second subgenome saves more than
2 extra lineages (`compare_subgenomes()`).

| Loci | Split (coalescent units) | auto: tree | auto: > 2 saved | allo: tree | allo: > 2 saved |
|---|---|---|---|---|---|
| 5 | 0.25 | 0.72 | 0.20 | 0.95 | 0.63 |
| 5 | 0.5 | 0.44 | 0.12 | 0.97 | 0.83 |
| 5 | 1 | 0.04 | 0.02 | 0.99 | 0.95 |
| 10 | 0.25 | 0.79 | 0.22 | 1.00 | 0.82 |
| 10 | 0.5 | 0.28 | 0.08 | 1.00 | 0.95 |
| 10 | 1 | 0.02 | 0.01 | 1.00 | 1.00 |

**The MUL tree alone is biased towards allopolyploidy when the possible
parents are closely related.** The method looks for the assignment that fits
best, so alleles that differ by chance (incomplete lineage sorting) end up in
different subgenomes, which then attach to different relatives. This holds for
the published method as well. Use `compare_subgenomes()` before you call a
polyploid an allopolyploid.

**A better rule since version 0.4.0.** The limit of 2 above is right only for
two sequences per genome. With one, the two copies of an autotetraploid can be
swapped freely at every locus, and that alone saves up to about one extra
lineage per locus: 42-97% of the autotetraploids below (one accession, split of
0.5 or 1) saved more than 2. `compare_subgenomes()` therefore calculates how much
can be saved by chance (`by_chance`), and says that there is evidence for
`another_parent` only if more was saved *and* a different parent is named. The
help page has the formula.

Proportion of data sets with evidence for a second parent (100 data sets for each
number). It should be near 0 for autopolyploids and 1 for allopolyploids. About
half of the genomes of the allopolyploids come from each of two sister species,
which had split the given time (coalescent units) before. The diploid species
have two sequences each if nothing else is said. The formula was found with other
simulated data sets of the same kind; those for triploids and for pooled
accessions above 4x were then adjusted once more.

| Ploidy | Sequences per genome | Split | auto, 5 loci | 10 | 20 | allo, 5 loci | 10 | 20 |
|---|---|---|---|---|---|---|---|---|
| 3x | 2 and 1 | 0.5 | 0.11 | 0.05 | 0.01 | 0.55 | 0.69 | 0.90 |
| 3x | 2 and 1 | 1 | 0.05 | 0.01 | 0.00 | 0.84 | 0.92 | 1.00 |
| 4x | 1 | 0.25 | 0.15 | 0.05 | 0.00 | 0.23 | 0.08 | 0.03 |
| 4x | 1 | 0.5 | 0.08 | 0.03 | 0.00 | 0.29 | 0.20 | 0.28 |
| 4x | 1 | 1 | 0.03 | 0.00 | 0.00 | 0.63 | 0.85 | 0.93 |
| 4x | 1, and 1 per diploid species | 0.5 | 0.28 | 0.15 | 0.15 | 0.62 | 0.69 | 0.62 |
| 4x | 1, and 1 per diploid species | 1 | 0.09 | 0.02 | 0.02 | 0.74 | 0.87 | 0.98 |
| 4x | 1, 2 accessions pooled | 0.5 | 0.07 | 0.03 | 0.01 | 0.50 | 0.69 | 0.91 |
| 4x | 1, 2 accessions pooled | 1 | 0.01 | 0.00 | 0.00 | 0.73 | 0.91 | 0.99 |
| 4x | 1, 4 accessions pooled | 0.5 | 0.09 | 0.06 | 0.04 | 0.63 | 0.73 | 0.85 |
| 4x | 1, 4 accessions pooled | 1 | 0.03 | 0.00 | 0.00 | 0.79 | 0.95 | 0.97 |
| 4x | 2 | 0.25 | 0.23 | 0.24 | 0.26 | 0.73 | 0.85 | 0.95 |
| 4x | 2 | 0.5 | 0.06 | 0.05 | 0.02 | 0.81 | 0.97 | 1.00 |
| 4x | 2 | 1 | 0.00 | 0.01 | 0.00 | 0.96 | 1.00 | 1.00 |
| 4x | 2, a quarter missing | 0.5 | 0.06 | 0.07 | 0.03 | 0.64 | 0.87 | 0.98 |
| 4x | 2, a quarter missing | 1 | 0.03 | 0.00 | 0.00 | 0.83 | 0.95 | 1.00 |
| 6x | 1 | 0.5 | 0.03 | 0.02 | 0.00 | 0.21 | 0.40 | 0.70 |
| 6x | 1 | 1 | 0.01 | 0.00 | 0.00 | 0.46 | 0.78 | 0.97 |
| 6x | 1, 2 accessions pooled | 0.5 | 0.02 | 0.00 | 0.00 | 0.38 | 0.62 | 0.69 |
| 6x | 1, 2 accessions pooled | 1 | 0.00 | 0.00 | 0.00 | 0.50 | 0.79 | 0.95 |
| 6x | 1, 4 accessions pooled | 0.5 | 0.08 | 0.03 | 0.00 | 0.35 | 0.38 | 0.59 |
| 6x | 1, 4 accessions pooled | 1 | 0.00 | 0.00 | 0.00 | 0.62 | 0.84 | 0.91 |
| 6x | 2 | 0.5 | 0.07 | 0.01 | 0.00 | 0.49 | 0.71 | 0.88 |
| 6x | 2 | 1 | 0.01 | 0.00 | 0.00 | 0.70 | 0.96 | 1.00 |
| 6x | 2, a quarter missing | 0.5 | 0.03 | 0.02 | 0.00 | 0.56 | 0.63 | 0.82 |
| 6x | 2, a quarter missing | 1 | 0.00 | 0.00 | 0.00 | 0.64 | 0.86 | 0.98 |
| 8x | 1 | 0.5 | 0.04 | 0.06 | 0.02 | 0.63 | 0.76 | 0.94 |
| 8x | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.78 | 0.97 | 1.00 |
| 8x | 2 | 0.5 | 0.09 | 0.01 | 0.01 | 0.59 | 0.69 | 0.85 |
| 8x | 2 | 1 | 0.00 | 0.01 | 0.00 | 0.78 | 0.94 | 0.98 |
| 12x | 1 | 0.5 | 0.18 | 0.13 | 0.09 | 0.83 | 0.90 | 0.97 |
| 12x | 1 | 1 | 0.03 | 0.01 | 0.00 | 0.92 | 1.00 | 1.00 |
| 12x | 2 | 0.5 | 0.17 | 0.11 | 0.00 | 0.54 | 0.59 | 0.74 |
| 12x | 2 | 1 | 0.02 | 0.00 | 0.00 | 0.89 | 0.89 | 0.95 |

- **Autopolyploids:** with two sequences per diploid species and a split of at
  least 0.5 units, 0-9% are wrong from 4x to 8x, up to 11% at 3x, and up to 18%
  at 12x.
- **Allopolyploids:** the rule is careful, so a second parent is often missed if
  the parents are close relatives and there is one sequence per genome or few
  loci. "Not shown" therefore does not mean autopolyploid.
- **One sequence of each diploid species** is not enough if they are close
  relatives: 15-28% of the autotetraploids were then wrong.
- **Extremely close relatives:** after a split of only 0.25 units, about a quarter
  of the autotetraploids with two sequences per genome were wrong, and more loci
  did not help. Be careful with "yes" if the diploid species themselves are hardly
  separated in the gene trees.
- **Two sequences per genome** (four of a tetraploid) help tetraploids more than
  twice as many loci.
- **A third parent that does not exist** was suggested for at most 2% of the
  autopolyploids and for 0-17% of the allopolyploids (more than 3% only with
  5 to 10 loci at 8x and 12x).

### The better way since version 0.5.0: `infer_parents()`

`infer_parents()` compares the probabilities of the gene trees with one, two or
more parents. Here is the proportion of data sets with a second parent, for
`infer_parents()` / for `another_parent` of `compare_subgenomes()`, on the same data
(25 new data sets for each number, so differences of 0.2 or less can be chance).
Again it should be 0 for autopolyploids and 1 for allopolyploids:

| Ploidy | Sequences per genome | Split | auto, 5 loci | auto, 10 loci | allo, 5 loci | allo, 10 loci |
|---|---|---|---|---|---|---|
| 3x | 2 and 1 | 0.5 | 0.16 / 0.08 | 0.20 / 0.04 | 0.80 / 0.52 | 1.00 / 0.76 |
| 3x | 2 and 1 | 1 | 0.08 / 0.08 | 0.00 / 0.00 | 1.00 / 0.84 | 0.96 / 0.84 |
| 4x | 1 | 0.25 | 0.28 / 0.04 | 0.08 / 0.00 | 0.64 / 0.16 | 0.56 / 0.12 |
| 4x | 1 | 0.5 | 0.20 / 0.08 | 0.00 / 0.00 | 0.84 / 0.36 | 0.92 / 0.12 |
| 4x | 1 | 1 | 0.00 / 0.04 | 0.00 / 0.00 | 0.84 / 0.60 | 1.00 / 0.92 |
| 4x | 1, and 1 per diploid species | 0.5 | 0.20 / 0.16 | 0.00 / 0.16 | 0.60 / 0.52 | 0.88 / 0.72 |
| 4x | 1, and 1 per diploid species | 1 | 0.04 / 0.04 | 0.00 / 0.00 | 0.72 / 0.68 | 1.00 / 0.88 |
| 4x | 2 | 0.25 | 0.36 / 0.24 | 0.28 / 0.20 | 0.80 / 0.64 | 0.92 / 0.96 |
| 4x | 2 | 0.5 | 0.12 / 0.08 | 0.12 / 0.08 | 0.84 / 0.84 | 1.00 / 1.00 |
| 4x | 2 | 1 | 0.00 / 0.00 | 0.00 / 0.00 | 1.00 / 0.96 | 1.00 / 1.00 |
| 4x | 2, a quarter missing | 0.5 | 0.24 / 0.04 | 0.20 / 0.08 | 0.96 / 0.56 | 0.92 / 0.84 |
| 4x | 2, a quarter missing | 1 | 0.04 / 0.04 | 0.00 / 0.00 | 0.96 / 0.88 | 1.00 / 0.92 |
| 6x | 1 | 0.5 | 0.28 / 0.00 | 0.04 / 0.00 | 0.88 / 0.32 | 0.96 / 0.32 |
| 6x | 1 | 1 | 0.04 / 0.00 | 0.00 / 0.00 | 0.96 / 0.64 | 1.00 / 0.88 |
| 6x | 2 | 0.5 | 0.04 / 0.08 | 0.00 / 0.00 | 0.96 / 0.32 | 0.96 / 0.72 |
| 6x | 2 | 1 | 0.04 / 0.00 | 0.00 / 0.00 | 0.96 / 0.80 | 1.00 / 0.88 |
| 6x | 2, a quarter missing | 0.5 | 0.32 / 0.04 | 0.28 / 0.04 | 0.96 / 0.60 | 0.96 / 0.60 |
| 6x | 2, a quarter missing | 1 | 0.16 / 0.00 | 0.00 / 0.00 | 1.00 / 0.80 | 1.00 / 0.80 |

- **Overall** `infer_parents()` was right in 90% of these 1800 data sets, and
  `compare_subgenomes()` in 82%. It found 91% of the allopolyploids instead of 68%.
- **The price:** it took more autopolyploids for allopolyploids, 11% instead of 5%.
  `compare_subgenomes()` says "another parent" only if there is good evidence;
  `infer_parents()` names the more probable of the two.
- **The support tells the uncertain cases apart.** Right results if the number of
  parents had this support:

  | Support | right |
  |---|---|
  | up to 0.6 | 71% of 409 |
  | 0.6 to 0.8 | 90% of 438 |
  | 0.8 to 0.95 | 97% of 388 |
  | above 0.95 | 99.6% of 565 |

- **Weak spot:** autohexaploids with missing alleles and a very close relative of the
  parent (about 30% of them wrong). Most of these wrong results had a support
  below 0.8. A penalty for the number of parents would help here, but it would
  lose more allopolyploids than it saves autopolyploids, so there is none.

## 5. Polyploids as parents of polyploids

T is a tetraploid from the diploids A and B. Three other polyploids come from
it: an octoploid (T doubled), a hexaploid (T x C), and a 12x (E x T, where E is
an octoploid from T and a second tetraploid U). In the last case the octoploid
arose from A and B as well, at the same time as T, but on its own. The shortest
time between two events is 0.5 or 1 coalescent units. Values: proportion of 50
data sets.

- **all right**: `polyploid_parents()` gives exactly the right parents (and
  copies) of the highest polyploid.
- **T a parent**: T is named as one of its parents.
- **support >= 70%**: T is a parent in at least 70% of 20 bootstrap replicates
  (not computed for the 12x).

| Case | Shortest time | Loci | all right | T a parent | support >= 70% |
|---|---|---|---|---|---|
| 8x = 4x doubled | 0.5 | 5 | 0.44 | 0.92 | 0.90 |
| | 0.5 | 10 | 0.78 | 1.00 | 0.98 |
| | 1 | 5 | 0.88 | 1.00 | 0.98 |
| | 1 | 10 | 0.98 | 1.00 | 1.00 |
| 6x = 4x + 2x | 0.5 | 5 | 0.62 | 0.62 | 0.54 |
| | 0.5 | 10 | 0.96 | 0.96 | 0.82 |
| | 1 | 5 | 0.94 | 0.94 | 0.84 |
| | 1 | 10 | 1.00 | 1.00 | 1.00 |
| 12x = 8x + 4x | 0.5 | 5 | 0.74 | 0.92 | |
| | 0.5 | 10 | 0.98 | 0.98 | |
| | 1 | 5 | 0.92 | 0.96 | |
| | 1 | 10 | 1.00 | 1.00 | |
| **8x and 4x independent** | 0.5 | 5 | | 0.06 | 0.04 |
| (T is *not* a parent) | 0.5 | 10 | | 0.06 | 0.00 |
| | 1 | 5 | | 0.08 | 0.00 |
| | 1 | 10 | | 0.02 | 0.00 |

So a polyploid parent can be found, even in two steps (4x to 8x to 12x), and
two independent origins were taken for a parent and its descendant with good
support in only 2 of 200 data sets. This needs the parental diploids in the
data. If A and B (or close relatives) are extinct or were not sampled, two
polyploids that arose independently from them have the same gene trees as a
parent and its descendant, and no analysis of gene trees can separate them.
The same holds for the true parent and a close relative with the same genomes.

## 6. Gene trees estimated from sequences

Real gene trees are estimates. Here sequences were simulated along the gene
trees, trees were estimated from them, and the analysis was repeated with every
kind of tree.

- **Data:** 260 data sets of 10 loci. Allotetraploid, autotetraploid and
  allohexaploid with 200, 500 or 1500 bp per locus, and an allo- and an
  autotetraploid with closer relatives (200 and 500 bp); 20 data sets each. Four
  or five diploid species and an outgroup, two sequences per genome.
- **Sequences:** HKY model, 0.005 substitutions per site in one coalescent
  unit, which gives on average 33, 81 and 264 variable sites per locus.
- **Trees:** maximum likelihood with 1000 ultrafast bootstrap trees (IQ-TREE
  2), MrBayes (2 runs, 200,000 generations; the runs agreed in all cases), and
  all equally parsimonious trees found by a parsimony ratchet (phangorn).

**Wrong branches.** Number of internal branches per gene tree that are not in
the true tree, and of true branches that are missing:

| Gene trees | wrong, 200 bp | 500 bp | 1500 bp | missing, 200 bp | 500 bp | 1500 bp |
|---|---|---|---|---|---|---|
| Maximum likelihood (ML) | 3.73 | 1.73 | 0.48 | 3.73 | 1.73 | 0.48 |
| ML, zero-length branches removed | 0.29 | 0.21 | 0.14 | 4.79 | 2.34 | 0.63 |
| ML, also support < 70% removed | 0.11 | 0.09 | 0.05 | 5.38 | 2.97 | 0.97 |
| ML, also support < 95% removed | 0.00 | 0.00 | 0.00 | 9.49 | 6.64 | 2.35 |
| MrBayes consensus | 0.23 | 0.19 | 0.12 | 4.81 | 2.35 | 0.65 |
| One parsimony tree | 3.43 | 1.62 | 0.44 | 3.43 | 1.62 | 0.44 |

Most wrong branches of ML trees have no length: no character supports them,
and the program resolved the node in any order.

**Allopolyploids.** Proportion of data sets with the whole MUL tree right (60
per column; differences below about 0.1 can be chance):

| Gene trees | 200 bp, 5 loci | 200 bp, 10 loci | 500 bp, 5 loci | 500 bp, 10 loci |
|---|---|---|---|---|
| True gene trees | 0.87 | 0.97 | 0.87 | 0.97 |
| ML | 0.60 | 0.83 | 0.80 | 0.97 |
| **ML, zero-length branches removed** | **0.77** | **0.95** | **0.90** | **1.00** |
| ... and ultrafast bootstrap support < 50% | 0.75 | 0.95 | 0.92 | 1.00 |
| ... and support < 70% | 0.67 | 0.95 | 0.90 | 1.00 |
| ... and support < 95% | 0.13 | 0.32 | 0.53 | 0.78 |
| 100 bootstrap trees per locus | 0.68 | 0.93 | 0.90 | 1.00 |
| ... zero-length branches removed | 0.75 | 0.95 | 0.90 | 1.00 |
| **MrBayes consensus** | **0.78** | **0.98** | **0.92** | **1.00** |
| ... only branches with 0.95 or more | 0.58 | 0.93 | 0.90 | 0.98 |
| 100 trees of the MrBayes sample | 0.72 | 0.95 | 0.85 | 0.97 |
| One parsimony tree | 0.62 | 0.87 | 0.80 | 0.95 |
| All parsimony trees | 0.68 | 0.87 | 0.82 | 0.98 |
| ... zero-length branches removed | 0.78 | 0.95 | 0.92 | 0.98 |
| Strict consensus of these | 0.73 | 0.92 | 0.85 | 1.00 |

With 1500 bp all kinds of trees gave practically the same result as the true
trees.

**Autopolyploids.** Proportion of data sets called allopolyploid (40 per
column) by the MUL tree / by the MUL tree *and* a saving of more than 2 extra
lineages (both are needed for `another_parent` in `compare_subgenomes()`; 2 is the
limit for two sequences per genome). The saving alone is not enough: with the true
trees it was more than 2 in 0.10 of these data sets, because the two genomes had
separated long ago, but both went to the same parent.

| Gene trees | 200 bp, 5 loci | 200 bp, 10 loci | 500 bp, 5 loci | 500 bp, 10 loci |
|---|---|---|---|---|
| True gene trees | 0.12 / 0.00 | 0.05 / 0.00 | 0.12 / 0.00 | 0.05 / 0.00 |
| ML | 0.57 / 0.12 | 0.55 / 0.17 | 0.28 / 0.05 | 0.10 / 0.00 |
| ML, zero-length branches removed | 0.17 / 0.03 | 0.15 / 0.05 | 0.23 / 0.03 | 0.12 / 0.00 |
| MrBayes consensus | 0.17 / 0.03 | 0.12 / 0.05 | 0.25 / 0.05 | 0.12 / 0.00 |
| 100 trees of the MrBayes sample | 0.33 / 0.00 | 0.33 / 0.00 | 0.20 / 0.00 | 0.10 / 0.00 |
| All parsimony trees, zero-length branches removed | 0.25 / 0.03 | 0.17 / 0.05 | 0.23 / 0.00 | 0.07 / 0.03 |

All allotetraploids were still recognised with both criteria, except when
branches below 95% support were removed.

**Support values of the parents.** `homoeolog_support()` with 50 replicates, for all data sets
with 200 and 500 bp. How often was the closest diploid of a subgenome really one of
the parents, if it had this support?

| Support | bootstrap of the loci | loci and MrBayes sample (`type = "both"`) |
|---|---|---|
| below 0.5 | 0.61 (28 subgenomes) | 0.60 (70) |
| 0.5 to 0.7 | 0.78 (100) | 0.86 (161) |
| 0.7 to 0.9 | 0.95 (193) | 0.99 (253) |
| 0.9 or more | 1.00 (559) | 1.00 (396) |

**`infer_parents()` with the same trees** (version 0.5.0). Proportion of data sets in
which exactly the right parents were found, without knowing how many there are (60
allo- and 40 autopolyploids per column):

| Gene trees | allo: 200 bp, 5 loci | 200 bp, 10 loci | 500 bp, 5 loci | 500 bp, 10 loci | auto: 200 bp, 5 loci | 200 bp, 10 loci | 500 bp, 5 loci | 500 bp, 10 loci |
|---|---|---|---|---|---|---|---|---|
| True gene trees | 0.95 | 1.00 | 0.95 | 1.00 | 0.95 | 0.98 | 0.95 | 0.98 |
| ML, with the branches of zero length | 0.58 | 0.82 | 0.90 | 0.95 | 0.60 | 0.70 | 0.90 | 0.98 |
| **ML** (without them, the default) | **0.92** | **0.97** | **0.93** | **1.00** | **0.85** | **0.95** | **0.98** | **1.00** |
| ... and support < 70% removed | 0.83 | 0.97 | 0.97 | 1.00 | 0.78 | 0.92 | 0.92 | 0.95 |
| ... and support < 95% removed | 0.18 | 0.38 | 0.75 | 0.88 | 0.52 | 0.65 | 0.78 | 0.88 |
| **MrBayes consensus** | **0.92** | **0.97** | **0.93** | **1.00** | **0.82** | **0.98** | **0.98** | **1.00** |
| MrBayes sample (100 trees), consensus | 0.92 | 0.97 | 0.93 | 1.00 | 0.82 | 0.98 | 0.98 | 1.00 |
| All parsimony trees, consensus | 0.88 | 0.97 | 0.93 | 1.00 | 0.80 | 0.90 | 1.00 | 1.00 |
| 10 trees of the MrBayes sample, `sets = "average"` (only 4x) | 0.75 | 0.82 | 0.95 | 1.00 | 0.72 | 0.88 | 0.90 | 1.00 |
| Up to 10 parsimony trees, `sets = "average"` (only 4x) | 0.88 | 0.98 | 1.00 | 1.00 | 0.80 | 0.92 | 1.00 | 1.00 |

Estimated trees are almost as good as the true ones if branches without length are
collapsed, which `infer_parents()` does by itself. Averaging over a few trees of a
sample is worse than their consensus if the sequences are short.

How often were the parents right, if the *lowest* support (for the number of parents and
for each parent) had this value (ML and MrBayes consensus trees)?

| Lowest support | ML | MrBayes consensus |
|---|---|---|
| up to 0.6 | 43 of 57 | 42 of 56 |
| 0.6 to 0.8 | 112 of 118 | 111 of 117 |
| 0.8 to 0.95 | 114 of 114 | 110 of 110 |
| above 0.95 | 111 of 111 | 117 of 117 |

**`parent_probabilities()`: one final tree per locus, or a sample of trees?** (version 0.6.0) The same data, five loci,
six data sets for each kind of polyploid, two chains of 200 cycles. "Probability" is that of the true origin, "log score" the
mean of its logarithm (0 would be perfect):

| Gene trees | 200 bp: right | probability | log score | 500 bp: right | probability | log score |
|---|---|---|---|---|---|---|
| True gene trees | 30 of 30 | 0.83 | -0.22 | 30 of 30 | 0.83 | -0.22 |
| ML (branches without length removed, the default) | 27 | 0.72 | -0.42 | 29 | 0.82 | -0.24 |
| ... and support < 50% removed | 27 | 0.71 | -0.42 | 29 | 0.82 | -0.24 |
| Consensus of 100 posterior trees (MrBayes) | 28 | 0.72 | -0.40 | 29 | 0.80 | -0.27 |
| All 100 posterior trees, `sets = "average"` | 26 | 0.71 | -0.52 | 29 | 0.82 | -0.24 |

All kinds of estimated trees are equally good within the error of this test (differences of the log score between
0.00 and 0.05, standard errors 0.00 to 0.05). When the best origin had a probability above 0.9, it was right in all 127 cases
(93 of them with estimated trees). Using all posterior trees one by one was not better than their consensus, and
slightly worse with the shortest sequences: the consensus keeps only what most trees agree on.

**What to do.**

- **MrBayes consensus trees**, as in the 2017 study, can be used as they are.
- **Maximum likelihood, bootstrap and parsimony trees:** first remove the
  branches without length, `collapse_branches(trees, length = 1e-5)`.
- **Do not remove everything that is not well supported.** The method adds up
  weak signal from many loci. Up to about 50% it does no harm, at 95% most of
  the information is lost.
- **More loci help more than anything else**: ten loci of 200 bp were better
  than five of 500 bp.
- **Tree samples** (100 to 1000 trees after the burn-in) did not give better results than one good tree per locus.
  Their consensus is a good default, `sets = "consensus"`. Their benefit in `homoeolog_support()` is that the support
  values include the uncertainty of the gene trees.

Limits: 20 data sets per setting, the same substitution model for simulation
and inference, no rate variation, no recombination, no missing alleles. Real
data are harder.

## 7. Probabilities of the parents: `parent_probabilities()` (version 0.6.0)

### Are the probabilities right?

A probability of 0.8 is right if such statements are true in 80% of the cases. To
test this, species trees were drawn at random from the prior of the method, gene
trees were simulated on them, and the method was asked for its probabilities. The
species were three diploids and an outgroup, a tetraploid with two accessions, a triploid
and a hexaploid, with four loci: 520 data sets, chains of 300 cycles. In half of them one of
the diploids could be a hybrid (`hybrids`). Each cell shows the mean probability / how often
it was true (number of statements):

| Probability | all statements | number of parents | closest to species X | another polyploid is a parent | the accessions have a common origin | the diploid is a hybrid |
|---|---|---|---|---|---|---|
| 0 to 0.05 | 0.00 / 0.00 (8647) | 0.00 / 0.00 (2584) | 0.01 / 0.01 (4711) | 0.00 / 0.00 (1138) | 0.00 / 0.00 (214) | 0.02 / 0.03 (179) |
| 0.05 to 0.2 | 0.11 / 0.10 (1215) | 0.11 / 0.08 (339) | 0.11 / 0.10 (729) | 0.11 / 0.10 (135) | 0.11 / 0.25 (12) | 0.10 / 0.09 (46) |
| 0.2 to 0.4 | 0.29 / 0.27 (663) | 0.28 / 0.28 (148) | 0.29 / 0.29 (427) | 0.31 / 0.21 (76) | 0.32 / 0.25 (12) | 0.29 / 0.42 (12) |
| 0.4 to 0.6 | 0.50 / 0.49 (451) | 0.50 / 0.53 (110) | 0.50 / 0.49 (252) | 0.49 / 0.43 (79) | 0.48 / 0.50 (10) | 0.48 / 0.33 (3) |
| 0.6 to 0.8 | 0.71 / 0.74 (538) | 0.72 / 0.72 (148) | 0.70 / 0.78 (285) | 0.71 / 0.62 (91) | 0.70 / 0.71 (14) | 0.78 / 0.00 (1) |
| 0.8 to 0.95 | 0.89 / 0.89 (893) | 0.89 / 0.92 (308) | 0.89 / 0.86 (414) | 0.89 / 0.89 (126) | 0.90 / 0.91 (45) | 0.88 / 0.86 (7) |
| 0.95 to 1 | 0.99 / 0.99 (3713) | 0.99 / 1.00 (1563) | 0.99 / 0.99 (1502) | 0.99 / 1.00 (435) | 0.99 / 1.00 (213) | 0.99 / 1.00 (12) |

The largest deviations are in the class 0.6 to 0.8: 0.70 / 0.78 for the diploids and 0.71 / 0.62
for polyploids as parents. For each of the 31 single statements that can be made in all data
sets, the mean probability differed from the truth by at most 2.4 standard errors (2.8 for the 33
statements in the half with possible hybrids). An earlier test with 390 other data sets, made
before the last change of the sampler, had deviations of the same size (up to 2.7), but in
other statements. So we take them for chance.

**High ploidies.** The rule for polyploids with more than three genomes, that one cross which explains all of them counts as a
simpler explanation (`cross_prior`), was tested in the same way: three diploids and an outgroup, two tetraploids
and an octoploid, five loci, 260 data sets, one chain of 300 cycles for each:

| Probability | all statements | polyploid parents of the octoploid | one cross explains all its genomes |
|---|---|---|---|
| 0 to 0.05 | 0.01 / 0.01 (1331) | 0.01 / 0.01 (394) | 0.01 / 0.00 (115) |
| 0.05 to 0.2 | 0.11 / 0.13 (619) | 0.12 / 0.13 (196) | 0.11 / 0.16 (31) |
| 0.2 to 0.4 | 0.30 / 0.30 (482) | 0.28 / 0.31 (117) | 0.31 / 0.30 (10) |
| 0.4 to 0.6 | 0.50 / 0.49 (391) | 0.50 / 0.49 (70) | 0.49 / 0.64 (14) |
| 0.6 to 0.8 | 0.70 / 0.68 (359) | 0.71 / 0.69 (65) | 0.71 / 0.47 (19) |
| 0.8 to 0.95 | 0.88 / 0.88 (380) | 0.89 / 0.92 (98) | 0.88 / 0.97 (35) |
| 0.95 to 1 | 0.98 / 0.99 (338) | 0.98 / 0.99 (100) | 0.98 / 0.97 (36) |

The mean probability of each of the 15 single statements differed from the truth by at most 1.9 standard errors.

The probabilities can be taken literally, as long as the model is right. More checks:

- **Hybrids among the diploids** (`hybrids = TRUE`, three diploids that may all be hybrids, a
  tetraploid, five loci, 600 data sets): the mean probability of being a hybrid was 0.176, standard error
  0.005; it must be equal to the prior, 0.178.
- **The sampler does not change the distribution that it samples from.** In an
  independent review, trees and data were drawn from the prior, the sampler ran for some cycles,
  and the trees before and after were compared (Geweke's test, 9,000 to 14,000 repeats for each of
  four settings, 51 to 69 statistics each): no significant difference. After the review we added
  a step in which related polyploids exchange their lineages together, and repeated the test
  in 16 settings with up to 120,000 repeats each. A version with a deliberate error was
  detected clearly (z = 48). Some runs with a possible hybrid *and* a polyploid showed
  deviations: up to z = 3.9 in single runs, and in 110,000 repeats of one setting the trees were 0.5%
  too long (z = 3.1), while the probabilities differed by 0.003 at most. We therefore checked
  the parts of the calculation one by one: the summed likelihood is equal to the sum over
  all assignments of the alleles (15,000 random trees, differences below 10^-12), and the
  random assignments have their exact probabilities (2,100 random trees). For four single data
  sets, the probabilities from the sampler were the same as those from a million weighted
  trees, within the random error of this comparison (0.001 to 0.008).
- **A second independent review** of the final sampler listed all assignments of a locus and found that
  the new step keeps their probabilities, and compared the sampler with a simple one written
  for this purpose (ten data sets with a possible hybrid, a tetraploid and a hexaploid; mean
  difference -0.0009, standard error 0.0011). It found no error, and takes the deviations
  above for chance.
- **A third independent review** tested the steps in which a possible hybrid gets, loses or moves its second
  lineage with all its alleles at once. Histories were drawn from the prior, gene trees were simulated on
  them, and the sampler continued from the true history. The two possible hybrids must then still be hybrids
  in 0.300 of the cases (standard errors 0.003 to 0.006):

  | Steps | Data sets | First species | Second species |
  |---|---|---|---|
  | all alleles divided again, and the shares with them | 22,930 | 0.300 | 0.295 |
  | the second lineage, summed over all alleles | 14,370 | 0.302 | 0.308 |
  | all steps together | 5,310 | 0.286 | 0.301 |

  With a deliberate error in the calculation it was 0.17 and 0.11. A shorter form of this check is part of
  the package tests.
- **A fourth independent review** tested the steps in which a polyploid changes its polyploid parent with all
  its lineages at once. The reviewer drew trees from the prior, applied only these steps, and compared the frequencies of
  all possible trees of three small cases and all changes with those in the opposite direction (up to 12 million pairs
  of trees), then many statistics in three larger cases with uneven ploidies, two accessions of a
  species and a possible hybrid, and in two cases with gene trees (60,000 and 240,000 pairs). There was no
  deviation beyond chance.
  Each of ten deliberate errors in these steps was found. A shorter form of this check is part of the package tests.
- **Another way to the same result:** trees drawn from the prior, weighted by a likelihood
  that was calculated with the separately tested engine of `infer_parents()`, give the same
  probabilities (package tests).
- **The answers about polyploids as parents and accessions** were calculated a second time from
  the sampled trees with other programs, by the package tests and in the review (9,200 answers): no
  difference.
- **The shortcut that saves time** (improbable ways to divide the alleles are left out)
  changed the probabilities of 60 data sets by 0.02 to 0.06 (standard deviation, which includes the
  chance in the calculation itself), without a tendency.

### Does it find the parents?

Ten data sets for each kind of origin and 10 or 20 loci, with one sequence for
each genome of a polyploid and two for each diploid species (true gene trees, two chains of 200
cycles). There were four diploid species, whose lineages had separated from those of the
polyploids 0.4 to 0.8 coalescent units before today (2 to 2.5 if the parent was an extinct
sister). In how many data sets was the most
probable combination of parents right, and (in brackets) which probability had the right
one on average?

| Origin of the polyploid | 10 loci | 20 loci |
|---|---|---|
| Autotetraploid | 10 of 10 (0.86) | 10 of 10 (0.99) |
| Allotetraploid | 10 of 10 (1.00) | 10 of 10 (1.00) |
| 6x from 4x and 2x | 10 of 10 (0.99) | 10 of 10 (0.98) |
| 6x and 4x with common diploid parents (the 4x is *not* a parent) | 9 of 10 (0.87) | 10 of 10 (0.97) |
| 8x from 4x and 4x | 10 of 10 (0.99) | 10 of 10 (0.98) |
| 8x from 6x and 2x | 10 of 10 (0.95) | 10 of 10 (1.00) |
| 3x from 4x and 2x | 10 of 10 (0.95) | 10 of 10 (1.00) |
| 5x from 6x and 4x | 10 of 10 (0.91) | 10 of 10 (0.97) |
| 4x, one parent an extinct sister of species C (found: C) | 10 of 10 (1.00) | 10 of 10 (0.99) |
| 4x, one parent an extinct sister of species A (found: A) | 10 of 10 (0.98) | 10 of 10 (1.00) |
| 4x, one parent an extinct sister of A + B | 9 of 10 (0.85) | 9 of 10 (0.88) |
| 4x, and one of the diploids is a hybrid; with `hybrids = TRUE` | 10 of 10 (0.91) | 10 of 10 (0.98) |
| 4x with a hybrid diploid as a parent; with `hybrids = TRUE` | 8 of 10 (0.72) | 9 of 10 (0.83) |
| the same without `hybrids = TRUE` | 7 of 10 (0.62) | 8 of 10 (0.70) |

- **The probability shows how sure the result is.** For all 360 data sets, with those
  of the accessions below:

  | Probability of the best combination | below 0.5 | 0.5 to 0.7 | 0.7 to 0.9 | 0.9 to 0.98 | above 0.98 |
  |---|---|---|---|---|---|
  | Right | 3 of 8 | 7 of 12 | 33 of 34 | 57 of 57 | 249 of 249 |

- **The octoploids and pentaploids come from one simple cross here,** which is what the rule for simple crosses
  (`cross_prior`) expects. Without it, 8 and 9 of 10 octoploids from two tetraploids were right (0.72 and 0.83 on
  average). What the rule costs if there was no such cross is shown at the end of this section.

- **Unsampled parents:** if the lineage of the parent had branched off before two sampled species
  separated, it was recognised as not sampled in 18 of 20 data sets. The extinct sister of a
  single species cannot be told from this species. When all parents had been sampled, the
  probability of an unsampled one was 0.006 on average, and never above 0.2.
- **Hybrids among the diploids:** the hybrid had a mean probability of 1.00 if it was not
  a parent, and 0.65 to 0.74 if it was the parent of the tetraploid. In the second case each locus of the
  tetraploid comes from one or the other lineage of the hybrid, which the model does not
  know. The other diploids had a probability of at most 0.05 on average.
- **Accessions of a tetraploid** (10 data sets each for 10 and 20 loci; the parents were
  right in all 60):

  | | Probability of a common origin | Probability of the same parents |
  |---|---|---|
  | One origin | 1.00 and 1.00 | 1.00 and 1.00 |
  | The same cross happened twice | 0.28 and 0.02 | 1.00 and 1.00 |
  | One common parent, the other one different | 0.00 and 0.00 | 0.00 and 0.00 |

- **Related polyploids:** at first, chains for an octoploid and its tetraploid parents stayed
  at different values, because at some loci both had their copies the other way round, and one
  species alone could hardly change this. Since they can exchange their lineages together,
  the chains of the data set in which we had seen this reach the same values. The parents
  had been the same before.
- **Many alleles and many loci:** a simulation of 20 loci like those of *Leucanthemopsis* (13 species,
  two hexaploids with up to six alleles) showed two more problems. Trees that needed too
  large a calculation for one of the loci were refused. This was the case for a third of the
  changes in one of the hexaploids, and it could keep an allohexaploid from getting its second
  parent. Now the limit is 20 times higher, and nothing was refused in these data any more. If it
  happens in larger ones, a note names the species. In addition, some chains stayed in the
  first good tree that they found. Now the gene trees have a lower weight in the first 15% of the
  cycles, which are never part of the result. In two data sets of this kind, the four chains without these
  changes were still 14 to 84 log units below the best trees after 100 to 120 cycles. With both
  changes, all four had reached them.
  The simulations and the calibration above were made before these two changes. They have only one or
  two alleles per species: the old limit had refused nothing in the 108 of these data sets
  that we checked. Another independent review confirmed that the first part of the chains does not
  change the result, and led to notes for single species and a limit for the memory.

### Data like those of *Leucanthemum*

How does it work with many polyploids, high ploidies and few loci? We simulated data with the structure of
the *Leucanthemum* data of Konowalik (2015, <https://doi.org/10.5283/epub.30913>, chapters 1 and 2): nine nuclear loci (the real data
have a tenth marker, the combined chloroplast regions, which we did not simulate here) with
the published lengths and variability, 19 diploid species with 39 accessions, several accessions for most
polyploids, and similar numbers of alleles. **The histories are random, not those of the real species.** Three
of the diploids are hybrids. The gene trees were estimated from the
simulated sequences, and two thirds of their branches were unresolved. The script is
`inst/scripts/leucanthemum-like-data.R`. The accessions of every polyploid were analysed together, which is the default
for data of this size.

**Four smaller data sets** first, to see what the method can do when the gene trees are right: ten diploid species, one of them a hybrid,
and four polyploids (4x, 4x, 6x, 8x) with two accessions each, which were analysed separately. Ten loci, true gene trees, `hybrids = TRUE`, four
chains of 200 cycles. An origin counts as right if every parent (the closest diploids in the true tree, and the polyploid parents) has a probability
above 0.5, and no wrong one has.

| Data set | Accessions with the right origin | Auto- or allopolyploid right | Lowest probability of a true parent, mean | True hybrid | Other diploids called hybrids |
|---|---|---|---|---|---|
| 1 | 8 of 8 | 8 of 8 | 0.84 | 1.00 | none |
| 2 | 8 of 8 | 8 of 8 | 0.98 | 1.00 | none |
| 3 | 8 of 8 | 8 of 8 | 0.84 | 1.00 | none |
| 4 | 8 of 8 | 8 of 8 | 0.72 | 1.00 | none |

The chains agreed well (standard errors of at most 0.04). Some of the lineages separated before two diploids did. Then the right answer is the ancestor
of these two, and the program cannot tell an unsampled species from it.

**With gene trees from sequences** it is harder. The following data have many more species.

**Nine polyploids from 4x to 10x**, about 120 alleles per locus, `hybrids = TRUE` (every diploid can be a hybrid), four chains of
600 cycles (about 9 hours on two cores, while other calculations were running). We analysed the same data twice: with the final tree of
every locus and its support values, and with a sample of its posterior trees. The probability of the true origin (species with the
same origin count as one):

| Polyploid | True origin | Final trees | Posterior samples |
|---|---|---|---|
| P4a, P4d (4x) | autotetraploid from D10, then two species | 0.92, 0.92 | 0.92, 0.92 |
| P4b, P4c (4x) | autotetraploid from D01, then two species | 0.85, 0.88 | 1.00, 1.00 |
| P6a, P6b, P6c (6x) | P4a x D06, then three species | 0.93, 0.93, 0.93 | 0.76, 0.75, 0.76 |
| P8a (8x) | P6c x D14 | 1.00 | 1.00 |
| P10a (10x) | P8a x D11 | 0.93 | 0.94 |

- **The most probable origin is right for all nine, with both kinds of trees.**
- **The chains do not agree completely.** With the posterior samples, one of the four gave the hexaploids an additional parent, D10, from which
  their tetraploid parent comes (standard error 0.20). With the final trees, they differ in the hybrids (0.21 for D15). Notes in the result name these cases.
- **For the hybrids, the posterior samples did better in these data.** Three diploids are hybrids. Both lineages of one of them have the same closest
  species, which is not a hybrid in the sense of the model, and no gene tree can show it. The other two had a probability of
  1.00 and 1.00 with the posterior samples, and of 1.00 and 0.81 with the final trees. Two other diploids were doubtful with the final trees (D15 0.57,
  D08 0.45; the others at most 0.20), but only one with the posterior samples (D15 0.40; the others at most 0.06). D15 is the closest relative of a true hybrid, and at two of the nine loci some of its alleles are
  very old in the true gene trees too. This looks like a second parent, so more calculation cannot clear it up.
- **The support values matter.** The final trees come from a quick search with IQ-TREE and approximate Bayes support (`--abayes`), the posterior
  samples from MrBayes. How many of the branches with some support are in the true gene trees (all nine loci of these data)?

  | Support | IQ-TREE, approximate Bayes | MrBayes |
  |---|---|---|
  | 0.80 to 0.90 | 0.68 (19 branches) | 0.89 (27) |
  | 0.90 to 0.95 | 0.91 (22) | 0.98 (40) |
  | 0.95 to 0.99 | 0.89 (90) | 0.97 (115) |
  | above 0.99 | 1.00 (232) | 1.00 (164) |

  The quick values are a bit too high, and one wrong branch can be enough for a false second parent of a diploid. **So use posterior
  probabilities if you can.** A consensus tree of MrBayes is as good as the sample, because the default (`sets = "consensus"`) makes such a tree from the sample.
- **Hybrids that the analysis does not know of lead to wrong parents.** We saw this with an earlier version (two chains of 400 cycles). Without `hybrids`, the true
  history cannot explain alleles of a diploid that come from two places, and all three
  hexaploids got D10 as one more parent (0.83, 0.84 and 0.52). So use `hybrids = TRUE` whenever hybrids are possible. One cycle takes about twice the time.
- **What stays uncertain** is which of several sister species was the parent, for example for P6a (final trees) the ancestor of P4a and P4d (0.52), P4a (0.29)
  or P4d (0.12). The table `polyploid_groups` and the printout give the sum for such groups.

**Fourteen polyploids from 4x to 22x**, about 190 alleles per locus, `hybrids = TRUE`, four chains, again once with final trees (IQ-TREE with approximate
Bayes support, 200 cycles, 12 hours on four cores) and once with posterior samples (MrBayes, 200 trees per locus, 223 cycles, 7 hours). The probability of the true
origin (species with the same origin count as one), and the most probable origin if it is another one:

| Polyploid | True origin | Final trees | Posterior samples |
|---|---|---|---|
| P4a (4x) | D10 x D19 | 0.58 | 0.68 |
| P4b (4x) | D08 x D18 | 0.81 | 0.61 |
| P4c, P4e (4x) | D06 x D17, then two species | 0.27, 0.27; D06 x (D17 or D18) 0.44 | 1.00, 1.00 |
| P4d (4x) | D01 x D17 | 0.50 | 1.00 |
| P6a, P6c (6x) | P4a x D05, then two species | 0.18, 0.25; P4a x (D05 or D02) 0.70, 0.53 | 0.23, 0.28; P4a x (D05 or D02) 0.63, 0.53 |
| P6b, P6d (6x) | P4c x D03, then two species | 0.92, 0.89 | 0.91, 0.90 |
| P8a (8x) | P6a x D14 | 1.00 | 0.98 |
| P8b (8x) | P6c x D08 | 1.00 | 1.00 |
| P10a (10x) | P8a x D11 | 0.41; a relative of P8a x D11 0.58 | 0.38; a relative of P8a x D11 0.60 |
| P12a (12x) | P6d x P6b | 0.00; several steps, no combination above 0.11 | 1.00 |
| P22a (22x) | P12a x P10a | 1.00 | 1.00 |

- **Use posterior probabilities of MrBayes.** With them, 11 of the 14 most probable origins are exactly right (mean probability of the true origin 0.78),
  with the quick final trees 8 (0.58). The errors of the latter have one cause: some wrong branches with too much
  support. They made D18 look like a hybrid (0.81; it is none) and like a parent of the tetraploids of D17. With MrBayes, D18 had 0.01. A consensus tree of
  MrBayes is as good as the sample (see above).
- **What is left is a limit of the data.** In the true tree, P6a and P6c branched off from D05 only 0.007 coalescent units before D05 and the parent of the
  hybrid D02 separated. Nine loci cannot show such a short time. P10a comes from P8a or a close relative of it (0.98 together).
- **High ploidies work.** With MrBayes, both parents of the 8x, 10x, 12x and 22x are found. All 14 are recognised as allopolyploids with both kinds of trees.
- **Hybrids:** three diploids are hybrids. With MrBayes, two had a probability of 1.00 and the third, D15, only 0.18 (standard error 0.11). The chains changed
  between trees with and without this hybrid, and both explain the data about equally well: its second parent is
  next to another hybrid. No other diploid had more than 0.05. With the final trees, D15 had 0.75, but D18 (0.81) and D07 (0.12) were false.
- **The chains agree better with the posterior samples:** the standard error is at most 0.11, instead of 0.22.

**What does the rule for one simple cross do?** (`cross_prior`) An octoploid P with a tetraploid parent Q (from A x B), and
another tetraploid R in the data; eight loci, true gene trees, two chains of 200 cycles, six data sets each. In how many
was the most probable origin right, and (in brackets) which probability had the right one on average?

| True origin of P | `cross_prior = 0.75` (default) | `cross_prior = 0` |
|---|---|---|
| Q x R, one cross | 6 of 6 (0.95) | 2 of 6 (0.32) |
| Q x C x D; R also comes from C x D, at the same time | 3 of 6 (0.47) | 6 of 6 (0.83) |
| Q x C x D; R also comes from C x D, but 0.8 coalescent units earlier | 6 of 6 (0.81) | 6 of 6 (0.94) |
| Q x C x E; R is an autotetraploid from D | 4 of 6 (0.50) | 6 of 6 (0.80) |

The rule finds true simple crosses, and its price are some origins in several steps. In the second line, Q x R was
preferred three times (0.65 to 0.88), although R was not a parent: it is the simpler explanation of nearly the same gene trees. In
the last line, Q was twice replaced by its own parents, but R was never taken for a parent. If a result
is important, compare it with `cross_prior = 0`.

**Why is there no such rule for hexaploids?** They do not need it. We tried it with a hexaploid P and a tetraploid Q in the data (eight loci, true
gene trees, two chains of 200 cycles, four data sets each). Without the rule, a true cross of Q with a diploid was the most
probable origin in 8 of 8 data sets (mean probability 0.83; with the rule 8 of 8, 0.80). If P came from three diploids
instead, and Q was only a relative, the right origin was found in 8 of 12 data sets (with the rule in 7 of 12). The errors are the cases in
which the parents of Q and P are the same and the two branched off at the same time (1 of 4), or in which Q is an
autotetraploid of one of them (3 of 4): Q is then taken for a parent, with or without the rule.

**A chloroplast tree as an additional locus.** The real data have one. A polyploid has only one haplotype there, from its
mother, and because of the smaller effective population size (about half) this gene tree follows the species tree more
closely. The model treats it like a nuclear locus. Does this matter? 24 data sets with six closely related diploids and one
allotetraploid, one maternal haplotype per polyploid, branches twice as long for this locus, true gene trees, two chains of 100
cycles. The mean probability of the true parents:

| Gene trees | 4 nuclear loci | 9 nuclear loci |
|---|---|---|
| nuclear loci only | 0.39 | 0.50 |
| with the chloroplast tree, as an ordinary locus | 0.42 | 0.50 |
| the same, with its true effective population size in the model | 0.44 | 0.50 |
| with a captured chloroplast (from a species that is not a parent) | 0.35 | 0.50 |

With nine other loci, one chloroplast tree changes hardly anything, neither a right one nor a captured one. With four, the true
population size may help a little (0.025 more than as an ordinary locus, standard error 0.012), and a captured chloroplast may do some
harm (0.038 less than without it, standard error 0.022). The gain is so small that the package has no option for the population size of a locus. If the chloroplast
tree contradicts the other loci, compare the results with and without it.
