# How well does it work? Checks and simulations for PolyploidNet 0.4.0

Sections 2 to 5 can be repeated with `inst/scripts/simulations.R`, section 6
with `inst/scripts/estimated-trees.R`, and most checks of section 1 are package
tests (`tests/testthat`). The comparison of 3,284 PhyloNet trees and the times
were done once and have no script. The gene trees of sections 2 to 5 are true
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

**What to do.**

- **MrBayes consensus trees**, as in the 2017 study, can be used as they are.
- **Maximum likelihood, bootstrap and parsimony trees:** first remove the
  branches without length, `collapse_branches(trees, length = 1e-5)`.
- **Do not remove everything that is not well supported.** The method adds up
  weak signal from many loci. Up to about 50% it does no harm, at 95% most of
  the information is lost.
- **More loci help more than anything else**: ten loci of 200 bp were better
  than five of 500 bp.
- **Tree samples** did not give better trees than one consensus tree per locus.
  Their benefit is that the support values include the uncertainty of the gene
  trees.

Limits: 20 data sets per setting, the same substitution model for simulation
and inference, no rate variation, no recombination, no missing alleles. Real
data are harder.
