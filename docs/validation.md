# How well does it work? Checks and simulations for PolyploidNet 0.3.0

Everything here can be repeated with the package tests (`tests/testthat`) and
with `inst/scripts/simulations.R`. Simulated gene trees are true trees without
estimation error, so real data will do worse.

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
  species trees is found, with all ties; the heuristic for larger data sets
  finds the exact optimum.
- **Speed**: about 1 ms per candidate instead of 19 ms.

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
| 2 | 100,000 | 0.45 | 0.32 | 0.33 |
| 6 | 100,000 | 0.76 | 0.70 | 0.70 |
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
each); time on one core.

| Ploidy | gap 1 | gap 1, 40% of alleles missing | gap 0.25 | gap 0.25, 40% missing | seconds |
|---|---|---|---|---|---|
| 4x | 1.00 | 0.99 | 0.75 | 0.70 | 0.2 |
| 6x | 1.00 | 0.95 | 0.87 | 0.71 | 0.3 |
| 8x | 1.00 | 0.96 | 0.81 | 0.73 | 0.5 |
| 12x | 0.98 | 0.97 | 0.81 | 0.72 | 0.9 |
| 16x | 1.00 | 0.91 | 0.72 | 0.62 | 1.5 |
| 22x | 0.99 | 0.96 | 0.69 | 0.68 | 3.9 |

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
