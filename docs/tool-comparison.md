# PolyploidNet and other programs for polyploid phylogenies

2026-12-24. Six programs that start from gene trees were run on the same data:
simulated gene trees with known parents, and the data of the 2017 paper. The
script is `inst/scripts/tool-comparison.R`. We wrote PolyploidNet, so please read
the [limits of this comparison](#limits-of-this-comparison) as well.

## The programs

| | PolyploidNet 0.4 | AllCoPol 0.1.2 | MPAllopp (PhyloNet 3.8.5) | Polyphest | GRAMPA 1.4 | PADRE 2.0 |
|---|---|---|---|---|---|---|
| Reference | Oberprieler et al. 2017 (method) | Lautenschlager et al. 2020 | Yan et al. 2022 | Yan et al. 2024 | Thomas et al. 2017 | Huber et al. 2006, Lott et al. 2009 |
| Idea | fewest extra lineages | fewest extra lineages (with PhyloNet) | fewest extra lineages on a network | frequent clusters of the gene trees | fewest gene duplications and losses | clusters in at least *t* gene trees |
| Models incomplete lineage sorting | yes | yes | yes | allows for it | no | no |
| Result | subgenome of every allele, MUL tree, network | subgenome of every allele, MUL tree | network | MUL tree, network | MUL tree, place of the doubling | MUL tree (network in the graphical version) |
| Assigns alleles to subgenomes | yes | yes | no | no | no | no |
| Several alleles per genome or accession | yes | yes | yes | no | no | no |
| Several polyploids | yes, together | one at a time, then combined | yes, slow for more than two hybridisations | yes | one doubling | yes |
| Ploidy | any | even | number of hybridisations is given | number of copies is given | two copies | any |
| Polyploid as parent of a polyploid | yes | no | yes | yes | no | yes |
| Unrooted trees, polytomies | yes, yes | no, yes | no, yes | no, yes | no, no | no, crashed often |
| Several gene trees per locus | yes | yes | yes | no | no | no |
| Support values | yes | with own scripts from repeated runs | no | no | no | no |
| Further input needed | allele table | allele table | allele table, maximum number of hybridisations | copies of each species | species tree with the polyploid in it | threshold |
| Needs | R | Python, Java, PhyloNet | Java | Python | Python | Java |
| Licence | GPL-3 | MIT | GPL-3 | MIT | GPL-3 | not stated |

Not run, because they work on alignments and take hours to days: homologizer
(Freyman et al. 2023, RevBayes), which finds the phase of the gene copies
together with the tree, and AlloppNET (Jones et al. 2013, BEAST), for
allotetraploids with dated trees. They use more of the information in the
sequences and are the better choice if the data set is small enough.

## Simulated data

Gene trees with known parents, 20 data sets for each column:

- **4x allo**: the parents A and C are not closely related; each has a sister
  species in the data.
- **4x auto**: both genomes come from A.
- **6x allo**: three parents.
- **4x allo, close parents**: the parents are sister species, which is easily
  taken for an autopolyploid.

There are four or five diploid species and an outgroup, and one sequence per
genome, because not all programs can use more. **ML** are maximum likelihood trees
from sequences of 500 bp (the data of
[validation.md, section 6](validation.md#6-gene-trees-estimated-from-sequences)),
without the branches of zero length. **True** are the true gene trees, which
differ from the species tree only by incomplete lineage sorting.

**Number of data sets (of 20) in which all parents of the polyploid were right:**

| | 4x allo | | | 4x auto | | | 6x allo | | | close parents | |
|---|---|---|---|---|---|---|---|---|---|---|---|
| | ML, 10 loci | true, 10 | true, 50 | ML, 10 loci | true, 10 | true, 50 | ML, 10 loci | true, 10 | true, 50 | true, 10 | true, 50 |
| PolyploidNet, best MUL tree only | 19 | 19 | 20 | 10 | 16 | 20 | 20 | 18 | 20 | 20 | 20 |
| **PolyploidNet with `compare_subgenomes()`** | 19 | 19 | 20 | 20 | 20 | 20 | 20 | 18 | 20 | 20 | 20 |
| AllCoPol | 19 | 19 | - | 13 | 15 | - | 20 | 19 | - | 20 | - |
| MPAllopp | 19 | 19 | 20 | 10 | 16 | 20 | 20 | 19 | 20 | 20 | 20 |
| Polyphest | 19 | 19 | 20 | 20 | 20 | 20 | 20 | 18 | 20 | 18 | 20 |
| GRAMPA | 18 | 19 | 20 | 11 | 13 | 19 | - | - | - | 20 | 20 |
| PADRE | 13 | 17 | 20 | 9 | 10 | 19 | 14 | 18 | 20 | 17 | 20 |

`-`: not run. GRAMPA knows only one doubling, and AllCoPol would have needed
about 10 minutes for each data set of 50 loci. Differences of up to three data
sets can easily be chance.

- **Allopolyploids:** all programs except PADRE were practically equally good.
  With 50 loci all of them were right.
- **Autopolyploids:** the programs that look for the fewest extra lineages
  (PolyploidNet, AllCoPol, MPAllopp) and GRAMPA often gave the second genome to
  a wrong parent. Polyphest never did. PolyploidNet did not either with the
  check that its guide recommends, `compare_subgenomes()`. (This comparison
  showed that the earlier limit of that check, 2 extra lineages, was wrong for
  one sequence per genome. The new one was worked out with
  [other simulations](validation.md#4-autopolyploid-or-allopolyploid), not with
  these data.)
- **Two sequences per genome:** with the second sequence of the same individuals,
  PolyploidNet was right in all 60 data sets with ML trees and all 60 with
  true trees of 10 loci, also without this check. AllCoPol and MPAllopp can use
  them too; Polyphest, GRAMPA and PADRE cannot.

**Seconds per data set** (median; ML trees, 10 loci; measured with several
programs running side by side, so only the order of magnitude counts):

| | 4x | 6x |
|---|---|---|
| PolyploidNet | 0.06 | 0.35 |
| PolyploidNet with `compare_subgenomes()` | 0.25 | 1.0 |
| GRAMPA (all positions) | 1.2 | - |
| PADRE | 0.7 | 0.7 |
| Polyphest | 0.6 | 0.6 |
| MPAllopp | 3 | 16 |
| AllCoPol | 136 | 331 |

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
  better. On the simulated data they reached the same number in 139 of 140 data
  sets; in one, AllCoPol found one that was lower than that of the permutation method.
- **MPAllopp's** numbers are lower because it solves an easier problem: it does
  not have to share the alleles equally among the subgenomes.

## Which tool when?

| You want to ... | Use |
|---|---|
| know which allele belongs to which parental genome, with support values | **PolyploidNet** (or AllCoPol, slower) |
| analyse a high polyploid, up to 22x, or a polyploid that is itself a parent | **PolyploidNet** |
| use several sequences per genome or species, incomplete data, or several gene trees per locus | **PolyploidNet**, AllCoPol, MPAllopp |
| analyse many loci with exactly one sequence per genome and several polyploids, for example from sequenced genomes | **Polyphest**, or PolyploidNet with `compare_subgenomes()` |
| estimate a network with hybridisation among the diploid species as well | **MPAllopp**, for up to about two hybridisations; it can be called with `infer_network_phylonet()` |
| find out where a genome duplication happened, and count gene duplications and losses in gene families | **GRAMPA**, with a reliable species tree and resolved gene trees |
| look at the conflicts between a few well resolved gene trees in a graphical program | **PADRE** |
| use all the information in the alignments of a few loci, or date the origin | **homologizer**, **AlloppNET** |

Using two methods that work differently, for example PolyploidNet and Polyphest,
is a good check: if they agree, the result does not depend on the method.

## Limits of this comparison

- We know our own program best. The others were run with the settings of their
  manuals or examples, and their authors would perhaps choose better ones.
- The gene trees were simulated under the coalescent without gene duplication,
  loss or gene flow. This suits the methods that count extra lineages. GRAMPA was
  made for a different kind of data.
- Up to three hybridisations or parents, one polyploid at a time and at most 50
  loci. Hundreds of loci, for which Polyphest was made, were not tested.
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
- **PADRE** 2.0 (2008): clusters in more than half of the gene trees, and of the
  resulting trees the one with the fewest hybridisations. With polytomies it
  crashed in 12 of 20 autotetraploid data sets, so it got fully resolved trees
  too (one crash in 60, counted as wrong).
- **MPAllopp**: PhyloNet 3.8.5, one hybridisation for tetraploids and two for the
  hexaploid.
