# PolyploidNet and other programs for polyploid phylogenies

2026-12-29. Six programs that start from gene trees were run on the same data:
simulated gene trees with known parents, and the data of the 2017 paper. The
script is `inst/scripts/tool-comparison.R`. We wrote PolyploidNet, so please read
the [limits of this comparison](#limits-of-this-comparison) as well.

The simulated data are those of version 0.5.0; `parent_probabilities()` was added in
version 0.6.0. The
[comparison for version 0.4.0](https://github.com/kkonowalik/PolyploidNet/blob/v0.4.0/docs/tool-comparison.md)
used fewer and easier data sets, but also some with 50 loci and with two sequences
per genome.

## The programs

| | PolyploidNet 0.6 | AllCoPol 0.1.2 | MPAllopp (PhyloNet 3.8.5) | Polyphest | GRAMPA 1.4 | PADRE 2.0 |
|---|---|---|---|---|---|---|
| Reference | Oberprieler et al. 2017 (extra lineages); Wu 2012 (likelihood) | Lautenschlager et al. 2020 | Yan et al. 2022 | Yan et al. 2024 | Thomas et al. 2017 | Huber et al. 2006, Lott et al. 2009 |
| Idea | fewest extra lineages, or likelihood under the coalescent (`infer_parents()`, `parent_probabilities()`) | fewest extra lineages (with PhyloNet) | fewest extra lineages on a network | frequent clusters of the gene trees | fewest gene duplications and losses | clusters in at least *t* gene trees |
| Models incomplete lineage sorting | yes | yes | yes | allows for it | no | no |
| Result | parents, number of genomes from each, subgenome of every allele, MUL tree, network | subgenome of every allele, MUL tree | network | MUL tree, network | MUL tree, place of the doubling | MUL tree (network in the graphical version) |
| Assigns alleles to subgenomes | yes | yes | no | no | no | no |
| Several alleles per genome or accession | yes | yes | yes | no | no | no |
| Several polyploids | yes, together | one at a time, then combined | yes, slow for more than two hybridisations | yes | one doubling | yes |
| Ploidy | any | even | number of hybridisations is given | number of copies is given | two copies | any |
| Polyploid as parent of a polyploid | yes | no | yes | yes | no | yes |
| Unrooted trees, polytomies | yes, yes | no, yes | no, yes | no, yes | no, no | no, crashed often |
| Several gene trees per locus | yes | yes | yes | no | no | no |
| Support values | yes, also probabilities of all alternatives | with own scripts from repeated runs | no | no | no | no |
| Further input needed | allele table | allele table | allele table, maximum number of hybridisations | copies of each species | species tree with the polyploid in it | threshold |
| Needs | R | Python, Java, PhyloNet | Java | Python | Python | Java |
| Licence | GPL-3 | MIT | GPL-3 | MIT | GPL-3 | not stated |

Not run, because they work on alignments and take hours to days: homologizer
(Freyman et al. 2023, RevBayes), which finds the phase of the gene copies
together with the tree, and AlloppNET (Jones et al. 2013, BEAST), for
allotetraploids with dated trees. They use more of the information in the
sequences and are the better choice if the data set is small enough.

## Simulated data

Gene trees with known parents, 50 data sets for each of seven cases:

| Case | The polyploid | What makes it hard |
|---|---|---|
| 4x allo | genomes from A and C, each with a sister species | easy |
| 4x allo, close | from the sister species A and B, which had split 1 unit before the polyploid arose | looks like an autopolyploid |
| 4x allo, very close | the same with 0.5 units | even more so |
| 4x auto | both genomes from A, whose sister species B had split 1 unit before | looks like an allopolyploid |
| 4x auto, very close relative | the same with 0.5 units | even more so |
| 6x allo | genomes from A, C and E | three parents |
| 8x allo | two genomes from A, two from C | numbers of genomes |

Units are coalescent units (2N generations). There are four or five diploid
species and an outgroup, 10 loci, and one sequence per genome and per diploid
species, because not all programs can use more. **ML trees** are maximum likelihood
trees (IQ-TREE) from sequences of 500 bp. **True trees** differ from the species
tree only by incomplete lineage sorting. All programs got the same trees.

**Number of data sets (of 50) in which exactly the right parents were found, ML trees:**

| | 4x allo | 4x allo, close | 4x allo, very close | 4x auto | 4x auto, very close relative | 6x allo | 8x allo | **all** |
|---|---|---|---|---|---|---|---|---|
| **PolyploidNet, `parent_probabilities()`** | 48 | 50 | 34 | 50 | 43 | 50 | 50 | **93%** |
| **PolyploidNet, `infer_parents()`** | 48 | 50 | 31 | 49 | 44 | 50 | 50 | **92%** |
| PolyploidNet, `compare_subgenomes()` | 47 | 46 | 27 | 49 | 42 | 50 | 48 | 88% |
| Polyphest | 48 | 45 | 27 | 48 | 36 | 50 | 44 | 85% |
| MPAllopp | 47 | 50 | 37 | 28 | 8 | 50 | 2 of 20 | 69% |
| GRAMPA | 46 | 47 | 36 | 27 | 11 | - | - | 67% |
| PolyploidNet, best MUL tree only | 48 | 50 | 39 | 28 | 8 | 50 | 8 | 66% |
| PADRE | 47 | 47 | 29 | 37 | 18 | 49 | 5 | 66% |
| AllCoPol (10 data sets each) | 10 of 10 | 10 of 10 | 7 of 10 | 7 of 10 | 1 of 10 | 10 of 10 | - | 75% |

**The same with the true gene trees:**

| | 4x allo | 4x allo, close | 4x allo, very close | 4x auto | 4x auto, very close relative | 6x allo | 8x allo | **all** |
|---|---|---|---|---|---|---|---|---|
| **PolyploidNet, `parent_probabilities()`** | 49 | 48 | 39 | 50 | 40 | 50 | 49 | **93%** |
| **PolyploidNet, `infer_parents()`** | 49 | 47 | 37 | 50 | 43 | 50 | 50 | **93%** |
| PolyploidNet, `compare_subgenomes()` | 49 | 48 | 36 | 48 | 34 | 50 | 49 | 90% |
| Polyphest | 49 | 44 | 30 | 50 | 37 | 50 | 47 | 88% |
| MPAllopp | 49 | 49 | 43 | 36 | 13 | 50 | 12 of 20 | 79% |
| PolyploidNet, best MUL tree only | 49 | 50 | 43 | 39 | 16 | 50 | 27 | 78% |
| GRAMPA | 48 | 50 | 42 | 35 | 12 | - | - | 75% |
| PADRE | 48 | 48 | 36 | 41 | 22 | 49 | 8 | 72% |

`-`: not run. GRAMPA knows only one doubling, and AllCoPol takes several minutes
for each data set. "All" is the mean of the cases that a program was run with.

- **`parent_probabilities()`** (the most probable tree; two chains of 400 cycles) and
  `infer_parents()` use the same likelihood, and they agree in 688 of 700 data sets on whether
  the parents are right: 7 times only the first one was right, 5 times only the second.
- **Is the difference more than chance?** With ML trees, `parent_probabilities()` was right
  and Polyphest wrong in 32 data sets, and the other way round in 5 (sign test:
  p = 0.000007; true trees: 24 and 6, p = 0.001). `infer_parents()` was right
  and Polyphest wrong in 29 data sets, and the other way round in 5 (sign test:
  p = 0.00004; true trees: 26 and 7, p = 0.001). For `compare_subgenomes()` it was 17
  and 4 (p = 0.007), and for all other programs the difference was larger.
- **Nobody is best everywhere.** The programs that look for the fewest extra
  lineages, and GRAMPA, recognised more allotetraploids with very closely related
  parents. The reason is that they call nearly everything an allopolyploid: with ML
  trees they took 39 to 42 of the 50 autotetraploids with a very close relative for
  allopolyploids. If you know that a polyploid is an allopolyploid and only want to
  know its parents, this is no disadvantage.
- **Numbers of genomes:** in the octoploid, `infer_parents()` also found the right
  number of genomes from each parent in all 50 data sets, Polyphest in 44.
  `compare_subgenomes()` does not give these numbers.
- **More information about the result:** only PolyploidNet gives support values. The
  probability of the parents from `parent_probabilities()` can be compared with how often they
  were right (ML and true trees):

  | Probability | below 0.5 | 0.5 to 0.6 | 0.6 to 0.7 | 0.7 to 0.8 | 0.8 to 0.9 | 0.9 to 0.95 | above 0.95 |
  |---|---|---|---|---|---|---|---|
  | Data sets | 54 | 50 | 52 | 52 | 106 | 78 | 308 |
  | Right | 59% | 74% | 83% | 92% | 100% | 97% | 100% |

  They were right more often than the probabilities say, probably because the parents in these
  data are clearer than in the average tree of the prior, where branches can be very short.
  (For data that follow the prior, the probabilities are exact: `docs/validation.md`,
  section 7.) If the lowest support for the number of parents and for each parent was above
  0.95, the result of `infer_parents()` was right in all 267 data sets (ML and true trees), with
  0.8 to 0.95 in 206 of 208, and below 0.6 only in 52 of 86.
- **PADRE** crashed in 99 of the 700 runs, mostly for the octoploid. These count as
  wrong.
- **How independent is this test?** `infer_parents()` was finished before these data
  were simulated. After that, two independent reviews of the code found errors in
  its search. We corrected them and ran it again on the same data. The first
  correction changed none of the 700 answers. The second one, which lets one
  parent have more than two lineages in the tree, made two more of them right (both
  octoploids) and none wrong. The settings were not adjusted to these data.
  `parent_probabilities()` is newer than the data, so for this function the test is not
  independent, but it has no settings that were chosen with these results. We ran it twice on these
  data: an earlier version, and the final one, which takes about five times longer because it changes the trees in more
  ways in every cycle, so that independent runs agree better also for large data. Both were right in 93%, and they
  differ in 5 of the 700 data sets.

**Seconds per data set** (median of a few data sets for each case, ML trees, one
processor core):

| | 4x | 6x | 8x |
|---|---|---|---|
| PolyploidNet, best MUL tree only | 0.05 | 0.3 | 0.5 |
| PolyploidNet, `infer_parents()` | 0.2 | 0.6 | 0.8 |
| PolyploidNet, `parent_probabilities()` | 42 | 52 | 57 |
| PolyploidNet, `compare_subgenomes()` | 0.2 | 0.8 | 1.0 |
| PADRE | 0.2 | 0.2 | 0.2 |
| Polyphest | 0.5 | 0.6 | 0.6 |
| GRAMPA (all positions) | 1.0 | - | - |
| MPAllopp | 3 | 13 | 75 |
| AllCoPol | 110 | 250 | - |

## The data of the 2017 paper

The published example (10 loci) and the four polyploids of *Leucanthemopsis*
(5 loci, each polyploid alone with the 9 diploid accessions). These have several
sequences per genome, so only four analyses are possible. The parents are not
known; the table shows the **number of extra lineages** (fewer is better) and the
seconds:

| | PolyploidNet, permutation | PolyploidNet, search | AllCoPol | MPAllopp |
|---|---|---|---|---|
| Example, 4x | 33 (0.1 s) | 33 (0.1 s) | 33 (487 s) | 33 (4 s) |
| LPS119_7, 4x | 72 (< 0.1 s) | 72 (0.7 s) | 73 (227 s) | 69 (27 s) |
| LPS150_1, 4x | 79 (0.1 s) | 76 (2.7 s) | 78 (244 s) | 76 (12 s) |
| LPS168_9, 6x | 84 (2.8 s) | 83 (1.3 s) | 87 (639 s) | 80 (284 s) |
| LPS189, 6x | 75 (4.4 s) | 75 (2.2 s) | 78 (531 s) | 72 (300 s) |

- **PolyploidNet and AllCoPol** solve the same problem, so their numbers can be
  compared. PolyploidNet's search was never worse and in four of five cases
  better. On the simulated data they reached the same number in 159 of 160 data
  sets; in one, AllCoPol found a lower one than the permutation method. The same
  number can belong to several MUL trees: in 6 of the 159 only one of the two
  programs had the right parents.
- **MPAllopp's** numbers are lower because it solves an easier problem: it does
  not have to share the alleles equally among the subgenomes.

## Which tool when?

| You want to ... | Use |
|---|---|
| know how probable every possible parent is, also other polyploids, unsampled parents and hybrids, or compare accessions | **PolyploidNet** with `parent_probabilities()` |
| decide quickly between auto- and allopolyploidy, or find out how many parents a polyploid has | **PolyploidNet** with `infer_parents()`; **Polyphest** as a check with another idea |
| know which allele belongs to which parental genome, with support values | **PolyploidNet** (or AllCoPol, slower) |
| analyse a high polyploid, up to 22x, or a polyploid that is itself a parent | **PolyploidNet** |
| use several sequences per genome or species, incomplete data, or several gene trees per locus | **PolyploidNet**, AllCoPol, MPAllopp |
| analyse hundreds of loci with one sequence per genome and several polyploids, for example from sequenced genomes | **Polyphest** |
| estimate a network with hybridisation among the diploid species as well | **MPAllopp**, for up to about two hybridisations; it can be called with `infer_network_phylonet()` |
| find out where a genome duplication happened, and count gene duplications and losses in gene families | **GRAMPA**, with a reliable species tree and resolved gene trees |
| look at the conflicts between a few well resolved gene trees in a graphical program | **PADRE** |
| use all the information in the alignments of a few loci, or date the origin | **homologizer**, **AlloppNET** |

Using two methods that work differently, for example PolyploidNet and Polyphest,
is a good check: if they agree, the result does not depend on the method.

## Limits of this comparison

- We know our own program best. The others were run with the settings of their
  manuals or examples where there are any, and their authors would perhaps choose
  better ones.
- The gene trees were simulated under the coalescent without gene duplication,
  loss or gene flow. This suits the methods that count extra lineages. GRAMPA was
  made for a different kind of data.
- MPAllopp and Polyphest choose at random among equally good results. In the
  comparison for version 0.4.0, 4 of 60 results of MPAllopp and 1 of 60 of Polyphest
  were different when they were run again. PolyploidNet, GRAMPA and PADRE always give
  the same result.
- Up to three parents, one polyploid at a time and 10 loci. With 50 loci all
  programs were nearly always right in the earlier comparison. Hundreds of loci,
  for which Polyphest was made, were not tested.
- **AllCoPol** was run with only 10 data sets per case because it takes so long. On
  these 60 data sets it was right in 75%, and `infer_parents()` in 90%.
- **AllCoPol** 0.1.2: hill climbing with 100 iterations, as its manual recommends
  for single analyses.
- **Polyphest**: the version on GitHub in December 2026 (commit `e053ae2`) did not
  start because of mixed tabs and spaces in the code; we corrected the
  indentation. Settings of the example in its manual (75th percentile, almost
  identical clusters allowed). It was told the right number of copies.
- **GRAMPA** 1.4.4 keeps one copy of the polyploid where it is in the given species
  tree. If it is not next to one of its parents there, the right answer cannot be
  found. We therefore tried it on every branch of the tree of the diploid species
  and took the result with the best score. It got fully resolved trees, as it
  requires.
- **PADRE** 2.0 (2008): clusters in at least half of the gene trees, and of the
  resulting trees the one with the fewest hybridisations. With polytomies it often
  crashed, so it got fully resolved trees too. The threshold matters, and its manual
  does not recommend one. Data sets (of 50) with the right parents if a cluster had
  to be in at least so many of the 10 trees, and in brackets how often it crashed:

  | | 2 | 3 | 4 | **5** | 6 | 7 |
  |---|---|---|---|---|---|---|
  | 4x allo, ML | 47 | 47 | 47 | 47 | 38 | 22 |
  | 4x allo, true | 49 | 49 | 49 | 48 | 40 | 30 |
  | 4x allo, close, ML | 46 (2) | 48 | 48 | 47 | 43 | 27 (1) |
  | 4x allo, close, true | 47 (2) | 48 | 48 | 48 | 43 | 32 (2) |
  | 4x allo, very close, ML | 28 (13) | 34 (3) | 33 | 29 | 19 (3) | 7 (14) |
  | 4x allo, very close, true | 37 (9) | 44 (2) | 43 | 36 | 28 (1) | 14 (5) |
  | 4x auto, ML | 6 (43) | 16 (32) | 36 (11) | 37 (4) | 24 (10) | 11 (29) |
  | 4x auto, true | 3 (47) | 16 (34) | 30 (17) | 41 (6) | 30 (9) | 11 (23) |
  | 4x auto, very close relative, ML | 10 (33) | 17 (19) | 21 (9) | 18 (6) | 8 (15) | 4 (29) |
  | 4x auto, very close relative, true | 3 (42) | 17 (25) | 23 (14) | 22 (6) | 8 (15) | 4 (22) |
  | 6x allo, ML | 50 | 50 | 50 | 49 | 41 | 29 |
  | 6x allo, true | 50 | 50 | 50 | 49 | 45 | 32 |
  | 8x allo, ML | 1 (49) | 1 (47) | 2 (46) | 5 (37) | 4 (27) | 1 (37) |
  | 8x allo, true | 0 (50) | 1 (49) | 6 (44) | 8 (40) | 12 (27) | 2 (38) |

  The best threshold (4) would have given 68% instead of 66% with ML trees.

- **MPAllopp**: PhyloNet 3.8.5, one hybridisation for tetraploids, two for the
  hexaploid and three for the octoploid (20 data sets, because each takes minutes).
