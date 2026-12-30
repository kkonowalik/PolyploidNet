# *Leucanthemopsis*: PolyploidNet compared with Oberprieler et al. (2017), Fig. 4a

Script: `inst/scripts/leucanthemopsis.R`. Input: four nuclear loci and one
plastid tree of the paper, rooted on *Castrilanthemum* (IA2170); two
tetraploids and two hexaploids. The codes are explained in the
[table](#taxa) below.

## How probable is every parent? Results with version 0.6.0

`parent_probabilities()` puts all diploids and the four polyploids into one species tree.
Run with `Rscript leucanthemopsis.R probabilities`: four chains, which continue until the
standard error of every probability is below 0.02 (1870 cycles, a bit more than three hours on
four cores), and the same again without each of the five loci (another two and a half hours).

![Flow chart of the origins](../man/figures/leucanthemopsis-floors.png)

| Polyploid | Type | Without one of the loci | Parents, or relatives of the parents |
|---|---|---|---|
| LPS189, *L. longipectinata* (6x) | allopolyploid **0.93** | 0.90 to 1.00 | one parent near *alpina* + *tomentosa* (0.95); the other one from a lineage that branched off before all sampled *Leucanthemopsis* (0.88) |
| LPS168_9, subsp. *cuneata* (6x) | allopolyploid **0.72** | 0.50 to 0.81 | the tetraploid *spathulifolia* (0.59; 0.33 to 0.67); all genomes near *pectinata*, *virescens*, *pulverulenta* and *bilbilitanum* (above 0.99) |
| LPS150_1, subsp. *spathulifolia* (4x) | allopolyploid **0.63** | 0.41 to 0.77 | *pectinata* + *virescens* (0.91); *pulverulenta* is possible as the second one (0.25) |
| LPS119_7, *L. alpina* (4x) | autopolyploid **0.73** | 0.44 to 0.77 | *alpina* + *tomentosa* (0.93) |

The most probable tree with the origins, `plot(p, "network")`:

![Network with one column for each ploidy](../man/figures/leucanthemopsis-network.png)

- **Every polyploid gets its most probable type and parents.** Only for
  *longipectinata* is the answer well supported. For the other three the most
  probable type has 0.63 to 0.73, and without a single locus it can fall to
  between 0.41 and 0.50. (Before looking at the data, "allopolyploid" and "autopolyploid" have 0.5
  each.)
- **_L. longipectinata_:** the parent from an early branch is the one in Fig. 4a.
  Without locus g1, its probability drops to 0.19, so it depends much on this gene.
- **Subsp. _cuneata_ and subsp. _spathulifolia_** share a lineage with a probability of 0.80.
  The most probable origin of *cuneata* is from *spathulifolia* alone (0.44), for example
  from an unreduced and a reduced gamete (4x + 2x sets). Before looking at the data, *spathulifolia* as a
  parent had 0.20. Version 0.3.0 had found the same parent with another method (see
  below). Fig. 4a does not show it. It also shows a copy of *cuneata* next to
  *longipectinata*; here the two share a lineage with a probability of only 0.05.
- **The diploids:** the charts show their most probable tree. The two groups in it are
  well supported (0.86 for *alpina* + *tomentosa* and their polyploid, 0.83 for the other four), but the
  order within *pectinata*, *virescens*, *bilbilitanum* and *pulverulenta* is open (below 0.55).
  This is why groups of species are more probable as parents than single species.
- **Repeatability:** a second, completely independent calculation (other random numbers from the first tree on, 1707
  cycles) gave the same types and the same most probable parents, and nearly the same numbers:

  | | First | Second |
  |---|---|---|
  | *longipectinata* is an allopolyploid | 0.93 | 0.95 |
  | *cuneata* is an allopolyploid | 0.72 | 0.75 |
  | *spathulifolia* is an allopolyploid | 0.63 | 0.67 |
  | *alpina* (4x) is an autopolyploid | 0.73 | 0.73 |
  | *spathulifolia* is a parent of *cuneata* | 0.59 | 0.61 |
  | *alpina* (4x) is a parent of *longipectinata* | 0.12 | 0.13 |

  Differences of this size are expected from standard errors of 0.01 to 0.02.
- **Hybrids among the diploids?** There is a hint, but no more. With `hybrids = TRUE`
  (1250 cycles until the standard error was at most 0.03), *tomentosa* is a hybrid with a probability
  of 0.43, most often of *alpina* (about 80%) and *pectinata* (about 20%). Then follow
  *pectinata* (0.20) and *pulverulenta* (0.14); all others have 0.06 or less. Before looking at the data,
  each had 0.07 to 0.08. That at least one of the eight is a hybrid has 0.71, against 0.46 before.
  The four chains agree: they gave between 0.40 and 0.48 for *tomentosa*.

  The types of the polyploids hardly depend on it: *longipectinata* is allopolyploid with 0.94,
  *cuneata* with 0.79, *spathulifolia* with 0.74, and *alpina* is autopolyploid with 0.70. *spathulifolia*
  is a parent of *cuneata* with 0.55.

  This is how the chart shows them: possible hybrids in purple with their probability, and arcs from
  their most probable parents.

  ![Flow chart of the origins, with possible hybrids among the diploids](figures/leucanthemopsis-hybrids.png)
- **Would more loci help?** Only partly. `loci_needed()` took four species trees that are probable according to these
  data, simulated gene trees for 5, 10 and 20 loci, and analysed them in the same way (12 data sets, 200 cycles each).
  Mean probability of the truth, and in brackets in how many of the four data sets the most probable answer was right:

  | Polyploid | True type: 5 loci | 10 loci | 20 loci | True parents: 5 loci | 10 loci | 20 loci |
  |---|---|---|---|---|---|---|
  | *longipectinata* | 1.00 (4) | 1.00 (4) | 1.00 (4) | 0.43 (2) | 0.47 (2) | 0.74 (3) |
  | *cuneata* | 0.74 (3) | 0.81 (3) | 0.62 (2) | 0.45 (2) | 0.45 (2) | 0.52 (2) |
  | *spathulifolia* | 0.66 (2) | 0.85 (3) | 0.64 (2) | 0.22 (1) | 0.25 (2) | 0.26 (1) |
  | *alpina* (4x) | 0.98 (4) | 1.00 (4) | 1.00 (4) | 0.74 (3) | 0.82 (3) | 0.95 (4) |

  More loci make the parents of *longipectinata* and *alpina* clearer. For *cuneata* and *spathulifolia*, even
  20 loci without errors in the gene trees hardly help, because the diploids that are possible parents are so closely related.
  For them, more accessions of the diploids or another kind of evidence is more promising. Four species trees
  are few, so these numbers are rough, and the type of *cuneata* and *spathulifolia* did not really become less certain with 20 loci.
- The polyploid alleles have only one code per species in the published
  data, so different accessions of a polyploid could not be compared.
- Polytomies in the gene trees are taken into account, but errors in resolved branches are
  not. The probabilities are therefore rather too high than too low.

## How many parents? Results with version 0.5.0

`infer_parents()` calculates how probable the gene trees are with one, two or three
parents. `support` compares these numbers; 0.5 means that two of them explain the
data equally well.

| Polyploid | 1 parent | 2 parents | 3 parents | Closest diploids of the best tree (support of each) |
|---|---|---|---|---|
| LPS189 (*L. longipectinata*, 6x) | 0.04 | **0.92** | 0.04 | 4x: an early branch of *Leucanthemopsis* (0.96); 2x: subsp. *tomentosa* (0.53) |
| LPS168_9 (*L. alpina* subsp. *cuneata*, 6x) | 0.43 | 0.55 | 0.02 | 4x: *L. pallida* var. *virescens* (0.55); 2x: the ancestor of *L. pallida*, *L. pectinata* and *L. pulverulenta* (0.51) |
| LPS150_1 (*L. pallida* subsp. *spathulifolia*, 4x) | 0.51 | 0.49 | | 4x: *L. pectinata* (0.55); with two parents also var. *virescens* |
| LPS119_7 (*L. alpina*, 4x) | 0.48 | 0.52 | | 2x: *L. alpina* (0.52); 2x: *L. alpina* + subsp. *tomentosa* (0.52) |

- **Only *L. longipectinata* is clearly an allopolyploid.** One parent is certain,
  an early branch of the genus as in Fig. 4a. The second one is somewhere near
  subsp. *tomentosa*, but could also be another lineage.
- **For the other three, these five loci cannot decide** between one and two
  parents. Where there are two, they are close relatives of each other. For
  *cuneata* this agrees with what `compare_subgenomes()` says below. Fig. 4a shows it
  as an allopolyploid of the *pulverulenta* / *bilbilitanum* lineage and the
  *longipectinata* lineage, which is possible, but not shown by these gene trees
  alone.
- More loci would help most. All four polyploids together took about eight minutes
  of computing time (less with `cores = 4`). The many polytomies and the two
  hexaploids with up to six alleles make these data slower than most.

## Assignment of the alleles: results with version 0.3.0 (built-in engine)

| Analysis | Extra lineages of the MUL tree |
|---|---|
| Original pipeline with PhyloNet's search (version 0.2.0) | 190 |
| Best tree like Fig. 4a, with the best assignment we found for it | 161 |
| Permutation method, built-in engine | 133 |
| **Search method** | **126** |
| Search method, 2 subgenomes for the hexaploids, 1 for the tetraploids | 130 |

All values are for the same rooted gene trees, so they can be compared.

1. **PhyloNet's default search is far from the best tree on these data.** The
   built-in engine gives every tree the same score as PhyloNet, but finds much
   better trees (133 instead of 190 with the same method). The published tree
   was probably affected in the same way: a tree like Fig. 4a needs about 161
   extra lineages even with the best assignment for it.
2. **With as many subgenomes as the ploidy allows, all four polyploids look
   like allopolyploids.** This is the bias described in
   [validation.md](validation.md), section 4.
3. **How many parents do the data support?** Extra lineages saved by one more
   subgenome, and in brackets how many can be saved by chance
   (`compare_subgenomes()`, version 0.4.0):

   | Polyploid | second subgenome | third subgenome | evidence for |
   |---|---|---|---|
   | LPS189 (*L. longipectinata*, 6x) | 7 (6) | -2 (4) | 2 parents |
   | LPS168_9 (*L. alpina* subsp. *cuneata*, 6x) | 5 (6) | -1 (3) | 1 parent; a second one is possible |
   | LPS150_1 (*L. pallida* subsp. *spathulifolia*, 4x) | 1 (4) | | 1 parent |
   | LPS119_7 (*L. alpina*, 4x) | 2 (4) | | 1 parent |

   Only four loci have more than one allele of each polyploid, so a second
   parent could easily be missed. Version 0.3.0 used a limit of 2, which was too
   low; with it subsp. *cuneata* seemed to have two parents as well. It still
   gets two subgenomes below, as in Fig. 4a, but these data alone do not show
   that it is an allopolyploid.

4. **Compared with Fig. 4a**, three of the four polyploids are of the same type
   (auto- or allopolyploid), but the closest relatives differ in part. The type
   mostly follows from the number of subgenomes that they were given (one for
   the tetraploids, two for the hexaploids).

   | Polyploid | Fig. 4a | Version 0.3.0 |
   |---|---|---|
   | LPS119_7 | autopolyploid, near *L. alpina* + subsp. *tomentosa* | autopolyploid, near *L. alpina* |
   | LPS150_1 | autopolyploid, near the *pulverulenta* group | autopolyploid, near *L. pallida* var. *virescens* + *L. pectinata* |
   | LPS168_9 | allopolyploid: *pulverulenta* + *bilbilitanum*, and the LPS189 lineage | allopolyploid: near var. *bilbilitanum*, and near var. *virescens* + *L. pectinata* |
   | LPS189 | one parent, an early branch of *Leucanthemopsis* | allopolyploid: an early branch of *Leucanthemopsis*, and near subsp. *tomentosa* |

5. **The support for the parents is low.** In a bootstrap of the five loci the
   two hexaploids, with two subgenomes each, have two different parents in 96%
   and 100% of the replicates, but which ones they are is uncertain: the closest diploid of a subgenome is the
   same in 28-61% of the replicates, and most clades within *Leucanthemopsis*
   have 26-55%. Five loci are too few to settle the parents.
6. **A polyploid as a parent?** In the best tree the hexaploid subsp. *cuneata*
   (LPS168_9) has the tetraploid subsp. *spathulifolia* (LPS150_1) as one
   parent, and a lineage near var. *bilbilitanum* as the other
   (`polyploid_parents()`). The ploidies would fit (4x + 2x = 6x), and Fig. 4a
   does not show it. The bootstrap support is only 54%, and
   *spathulifolia* was given a single subgenome here, which is easier to match
   than two. It is a hypothesis for more loci, not a result.

Fig. 4a was transcribed by eye for this comparison (see below), so please check
it against the paper before you rely on the table. The value 161 is the best of
the four ways to resolve the LPS189 clade, each with a heuristic search for the
best assignment; the true minimum may be slightly lower.

PhyloNet's own network method (`infer_network_phylonet()`, PhyloNet 3.8.5) was
tried as well. For one tetraploid or hexaploid at a time it takes 3-5 seconds.
For LPS119_7 its network has two parents, near *L. alpina* and near var.
*bilbilitanum*, as the search method gives it with two subgenomes. For all four
polyploids together it did not finish within seven minutes.

## Earlier analysis with PhyloNet (version 0.2.0)

This analysis can be repeated with `engine = "phylonet"` and PhyloNet 3.8.2. It
is kept because it explains the differences from the paper in detail. The
result files it mentions are no longer part of the package.

Date: 2026-12-15. PolyploidNet 0.1.0 (with the v1.1 fixes), PhyloNet 3.8.2,
`Infer_ST_MDC` with default settings (`branch_lengths = FALSE`).

### Run

Script: `inst/scripts/leucanthemopsis.R` (result saved as
`inst/extdata/leucanthemopsis_result.rds`; the script also runs and prints,
but does not save, the rooted-gene-tree analysis described in the last
section).

```r
library(PolyploidNet)
mainz <- read_matlab_input(
  system.file("extdata", "Input_Mainz.txt", package = "PolyploidNet"),
  polyploids = c(LPS119_7 = 4L, LPS150_1 = 4L, LPS168_9 = 6L, LPS189 = 6L)
)
# with version 0.3.0 add engine = "phylonet", which was the only one then
res <- assign_homoeologs(mainz$trees, mainz$alleles, outgroup = "IA2170",
                         engine = "phylonet")
```

Input: five gene trees, read as `g1`..`g5` (nuclear B12, B20, C12, C16 and
the concatenated plastid psbA-trnH + trnC-petN tree). `check_alleles()`
reports no errors, 19 warnings (diploid *species* with more than two
alleles, because the mapping lumps several accessions into one species)
and 14 notes: all five gene trees are unrooted (basal polytomy), all five
have further polytomies (4, 9, 5, 7 and 2 in g1..g5, kept as they are),
and every polyploid has one allele in the plastid tree.

The gene trees are used here as they are in the original data, i.e.
unrooted, so that this run stays comparable with the previous versions of
this document and with the MATLAB input. For new analyses, rooting the gene
trees on the outgroup with `root_gene_trees()` is recommended; the result
of doing so for this data set is in the section "Rerun with gene trees
rooted on IA2170" below.

- PhyloNet runs: 116 in step 1, 1328 in step 2 (648 + 648 for the two
  hexaploids, 16 + 16 for the two tetraploids), 1 final run and 1 run that
  scores the final tree rooted on the outgroup (1446 in total).
- Run time: 25.9 s.
- Extra lineages of the returned (outgroup-rooted) MUL tree: **193**.
  PhyloNet's score for its own rooting of the same tree: 195
  (`res$phylonet_extra_lineages`).

#### Changes from the v1 run of this document

- Step 2 now runs each distinct allele mapping once. Each hexaploid has one
  plastid allele and two empty places at g5; swapping the two empty places
  gave the same mapping twice, so the step-2 runs per hexaploid went from
  1296 to 648 and their step-2 tie counts from 48 to 24.
- `extra_lineages` is now the score of the tree that is printed, plotted
  and exported (193); v1 reported PhyloNet's score for its own rooting
  (195). The MUL tree's branch lengths are now the per-branch counts for
  the outgroup rooting.
- The pairings and the MUL tree topology are identical to v1 (checked:
  `identical()` on `pairings`, and `ape::all.equal.phylo(...,
  use.edge.length = FALSE)` on the MUL trees). Run time fell from 47.6 s
  to 25.9 s.

<a id="taxa"></a>Taxa (codes as in the mapping line; the diploid codes lump several
accessions):

| Code | Taxon | Ploidy |
|---|---|---|
| IA2170 | *Castrilanthemum debeauxii* (outgroup) | 2x |
| LPS131 | *Hymenostemma pseudanthemis* | 2x |
| LPS135 | *Prolongoa hispanica* | 2x |
| LPS134 | *L. pulverulenta* (LPS134, 137, 142, 159) | 2x |
| LPS138 | *L. pallida* var. *bilbilitanum* | 2x |
| LPS163 | *L. pallida* var. *virescens* (LPS163, 185) | 2x |
| LPS166 | *L. pectinata* (LPS166, 167) | 2x |
| LPS064 | *L. alpina* (subsp. *tatrae* LPS064, subsp. *alpina* LPS074) | 2x |
| LPS181 | *L. alpina* subsp. *tomentosa* (LPS181, 182) | 2x |
| LPS119_7 | *L. alpina* | 4x |
| LPS150_1 | *L. pallida* subsp. *spathulifolia* | 4x |
| LPS168_9 | *L. alpina* subsp. *cuneata* | 6x |
| LPS189 | *L. longipectinata* | 6x |

### MUL tree obtained

```
((LPS119_7_2:1,((LPS131:1,LPS135:1):3,((LPS189_3:1,LPS181:4):4,(((LPS138:3,
LPS134:13):13,(LPS168_9_1:2,LPS168_9_2:1):3):18,((LPS150_1_1:3,LPS150_1_2:1):5,
((LPS163:3,LPS166:3):7,((LPS168_9_3:2,(LPS189_2:0,LPS189_1:0):1):6,(LPS119_7_1:1,
LPS064:3):5):14):21):26):14):4):3):1,IA2170:2):0;
```

(Branch lengths are PhyloNet's per-branch extra-lineage counts for this
rooting.)

In words, rooted on *Castrilanthemum* (IA2170):

1. One *L. alpina* 4x subgenome (LPS119_7_2) branches off first, outside
   all other ingroup taxa.
2. *Hymenostemma* + *Prolongoa* form a clade, sister to *Leucanthemopsis*.
3. Within *Leucanthemopsis*, one *L. longipectinata* subgenome (LPS189_3)
   + *L. alpina* subsp. *tomentosa* (LPS181) are sister to the rest.
4. The rest splits into
   - *L. pulverulenta* + *L. pallida* var. *bilbilitanum*, sister to two
     *L. alpina* subsp. *cuneata* subgenomes (LPS168_9_1, LPS168_9_2); and
   - both *L. pallida* subsp. *spathulifolia* subgenomes (LPS150_1_1, _2),
     sister to a clade of: *L. pallida* var. *virescens* + *L. pectinata*;
     the third *cuneata* subgenome (LPS168_9_3) + two *L. longipectinata*
     subgenomes (LPS189_1, _2); and the other *L. alpina* 4x subgenome
     (LPS119_7_1) + *L. alpina* (LPS064).

### Pairings

| Accession | Loci | Step-1 runs | Step-2 runs | Best step-2 score | Tie records |
|---|---|---|---|---|---|
| LPS168_9 (6x) | 5 | 54 | 648 | 90 | 3 |
| LPS189 (6x) | 5 | 43 | 648 | 78 | 2 |
| LPS150_1 (4x) | 5 | 10 | 16 | 84 | 3 |
| LPS119_7 (4x) | 5 | 9 | 16 | 74 | 4 |

Alleles per subgenome (loci: g1 = B12, g2 = B20, g3 = C12, g4 = C16,
g5 = plastid):

- LPS119_7_1: B12, B20, C16 and the plastid allele; LPS119_7_2: B20 and C12
  only.
- LPS150_1_1: B12, B20, C12, C16 and plastid; LPS150_1_2: B12 (1 allele)
  and C12 only.
- LPS168_9_1: all five loci; LPS168_9_2: B12, C12 and C16; LPS168_9_3:
  B12, B20, C12 and C16.
- LPS189_1: all five loci; LPS189_2: B12, B20, C12 and C16; LPS189_3: B12,
  B20 and C12.

(Full table: `res$pairings`.)

### Ties

The first optimum was kept every time, with ties broken in the same order
as the original MATLAB code; all are recorded in `res$ties`:

- LPS168_9: step 1 at g2 (2 tied) and g4 (3 tied); step 2: 24 tied
  mappings.
- LPS189: step 1 at g4 (4 tied); step 2: 24 tied mappings.
- LPS150_1: step 1 at g1 (2) and g4 (2); step 2: 4 tied mappings.
- LPS119_7: step 1 at g1, g2, g3 and g4 (2 each); step 2: no tie.

The step-2 counts are distinct allele mappings. (Label-swapped duplicates
can remain only when the fixed first step-2 locus has two or more empty
pairs; here that locus is g1, where no polyploid has an empty pair.)

### Comparison with Fig. 4a

Fig. 4a, written with the same codes (x2 = both copies):
`(IA2170, ((LPS131, LPS135), ([((((((LPS134, LPS138), LPS168x2), LPS150x2), LPS163), LPS166), ((LPS064, LPS181), LPS119x2))], [(LPS189x3, LPS168x1)])))`

This transcription was made from the published figure for this comparison
and has not been checked independently; please verify it against Fig. 4a
of the paper before relying on the verdicts below.

| Point | Fig. 4a | This run | Verdict |
|---|---|---|---|
| Outgroup | *Castrilanthemum* outermost | *Castrilanthemum* outermost (rooted on it) | matches |
| *Hymenostemma* + *Prolongoa* | clade, sister to *Leucanthemopsis* | clade, sister to *Leucanthemopsis* | matches |
| Ingroup = *Hymenostemma* + *Prolongoa* + *Leucanthemopsis* | yes | no: LPS119_7_2 falls outside it | differs |
| LPS119_7 (*L. alpina* 4x) | both copies together, sister to *alpina* + *tomentosa*: autopolyploid | copy 1 sister to *L. alpina* (LPS064); copy 2 outside the ingroup | differs (copy 1 agrees on an *alpina* parent) |
| LPS150_1 (*L. pallida* subsp. *spathulifolia* 4x) | both copies together, sister to the *pulverulenta* / *bilbilitanum* / *cuneata* clade: autopolyploid | both copies together (autopolyploid signal), but sister to the clade with *virescens* + *pectinata*, LPS168_9_3 + LPS189 and LPS119_7_1 + *alpina* | copies together: matches; position: differs |
| LPS168_9 (*L. alpina* subsp. *cuneata* 6x) | two copies sister to *pulverulenta* + *bilbilitanum*; one copy with LPS189: allohexaploid | two copies sister to *pulverulenta* + *bilbilitanum*; third copy with two LPS189 copies | matches |
| LPS189 (*L. longipectinata* 6x) | all three copies in one clade with one LPS168 copy; this clade is early-diverging in *Leucanthemopsis* | two copies with LPS168_9_3 (as in Fig. 4a), but the third copy is sister to *L. alpina* subsp. *tomentosa*; the LPS189/LPS168 clade is nested, not early-diverging | differs: here LPS189 has two different parents |
| *L. alpina* + subsp. *tomentosa* | sister diploids | not sisters (*tomentosa* with LPS189_3, *alpina* with LPS119_7_1) | differs |
| *pulverulenta* + *bilbilitanum* | sister diploids | sister diploids | matches |
| *virescens*, *pectinata* | successive sisters to the *pulverulenta* clade | sister to each other, in the other main clade | differs |

Summary: the allohexaploid origin of *L. alpina* subsp. *cuneata*
(LPS168_9) and the LPS168/LPS189 link are reproduced, as are the outgroup
structure and the autopolyploid-like grouping of the two LPS150_1 copies.
The placements of LPS119_7, LPS150_1 and the third LPS189 copy, and the
backbone among the *Leucanthemopsis* diploids, differ.

### What plausibly explains the differences

No package code was changed to make the results agree with the paper. The
following were checked:

1. **The default MDC search did not return the best tree for this allele
   assignment.** We scored fixed species trees with PhyloNet's
   `DeepCoalCount_tree`, using the gene trees and the allele mapping of this
   run's final step. The trees scored had the Fig. 4a topology as
   transcribed above, with our subgenome tips put in the Fig. 4a places
   (two LPS168_9 copies next to *pulverulenta* + *bilbilitanum*, both
   LPS150_1 copies, both LPS119_7 copies next to *alpina* + *tomentosa*).
   Fig. 4a does not resolve the LPS189 + LPS168 clade, so we tried all 45
   variants of it (15 rooted resolutions of 4 tips x 3 choices of which
   LPS168 copy joins LPS189). The best variant scores **186** extra
   lineages, and 12 of the 45 score below **193**, the score of our MUL
   tree rooted on IA2170 (3 score exactly 193). These numbers were
   rechecked for this version with the allele mapping of this
   (unrooted-tree) run, scoring the 45 variants once against the unrooted
   gene trees of this run and once against the same gene trees rooted on
   IA2170 with `root_gene_trees()`: both gave 186, 12 below 193 and 3 equal
   (the MUL tree itself scored 193 both times). The rerun in the last
   section uses rooted gene trees for the whole analysis, which changes the
   allele mapping, and gives different numbers (185; 8 below 190).

   What this shows: for the same allele assignment, a tree resembling
   Fig. 4a fits the gene trees better than the tree `Infer_ST_MDC`
   returned, so the default `Infer_ST_MDC` search is not exhaustive on this
   data set, and at least part of the topological differences can come from
   the species-tree search rather than from the allele assignment.

   What was not tested: (a) the exact Fig. 4a tree, because the LPS189 +
   LPS168 clade is unresolved in our transcription and the transcription
   itself was not checked against the figure; (b) the paper's own allele
   assignment (its pairings are not available to us); (c) whether some
   other tree scores even lower than 186 for our assignment, i.e. what the
   true optimum is, so we cannot say how many of the individual differences
   (LPS119_7_2, the position of LPS150_1, the *virescens*/*pectinata* and
   *alpina*/*tomentosa* backbone) the search alone accounts for. Asking
   PhyloNet for its exhaustive search (`-x`) on the final run did not finish
   within 8 minutes (tested with v1, whose final run is the same).

   How to reproduce: rerun with
   `assign_homoeologs(..., workdir = "leuc_work", keep_files = TRUE)`. The
   file `leuc_work/final_score.nex` holds the gene trees `g1`..`g5` and the
   outgroup-rooted MUL tree (TREES block) and the `DeepCoalCount_tree`
   command with the allele mapping `<...>` (internal codes: `s1` = IA2170,
   `s2` = LPS131, `s3` = LPS135, `s4` = LPS134, `s5` = LPS163, `s6` =
   LPS166, `s7` = LPS138, `s8` = LPS064, `s9` = LPS181, `s10_j` =
   LPS168_9_j, `s11_j` = LPS189_j, `s12_j` = LPS150_1_j, `s13_j` =
   LPS119_7_j). Add the species trees to its TREES block and a
   `DeepCoalCount_tree` line for each to its PHYLONET block (PhyloNet
   3.8.2, `java -jar PhyloNet.jar fig4.nex`):

   ```
   BEGIN TREES;
   Tree g1 = ...;   (g1..g5 and mul as in final_score.nex)
   Tree st45 = (s1,((s2,s3),(((((((s4,s7),(s10_1,s10_2)),(s12_1,s12_2)),s5),s6),((s8,s9),(s13_1,s13_2))),(s10_3,(s11_3,(s11_1,s11_2))))));
   END;
   BEGIN PHYLONET;
   DeepCoalCount_tree {mul} (g1,g2,g3,g4,g5) -a <mapping from final_score.nex>;
   DeepCoalCount_tree {st45} (g1,g2,g3,g4,g5) -a <mapping from final_score.nex>;
   END;
   ```

   `st45` is the best Fig. 4a variant (186); `mul` is our MUL tree rooted
   on IA2170 (193). The other 44 variants differ only in the last clade.
   The exhaustive-search attempt was `final.nex` with its command changed
   to

   ```
   Infer_ST_MDC(g1,g2,g3,g4,g5) -x -a <mapping from final.nex>;
   ```

   run as `timeout 500 java -jar PhyloNet.jar final_x.nex` (killed after
   500 s with no output).
2. **Scores depend on the root.** PhyloNet's own tree for the final run is
   rooted with LPS119_7_2 outermost and scores 195; rooted on the outgroup,
   as PolyploidNet returns it, the same topology scores 193 with
   `DeepCoalCount_tree`. PolyploidNet now reports 193 as `extra_lineages`
   and prints 195 in brackets as PhyloNet's own rooting.
3. **Ties: unlikely to be the cause, if the paper used these scripts.**
   There are 12 tie records (above). PolyploidNet breaks ties in the same
   order as the MATLAB code (its step-1 and step-2 commands were checked
   one by one against the MATLAB output, but for the example data only, not
   for this data set), so on the same scores it should carry forward the
   same tied candidate.
4. **Polytomies in the gene trees.** The MATLAB code rewrote every gene
   tree for steps 1 and 2 through MATLAB's `phytreeread`/`getnewickstr`,
   which turns polytomies into arbitrarily resolved binary trees with
   zero-length branches; only its final run used the original trees.
   PolyploidNet passes polytomies to PhyloNet unchanged (a deliberate
   difference). These gene trees have many polytomies: the root alone has
   3, 3, 11, 6 and 3 children in g1..g5. Scoring arbitrarily resolved trees
   in steps 1 and 2 can change the chosen pairings, so this plausibly
   explains part of the differences.
5. **Absent diploid alleles: not the cause.** Listing diploid alleles that
   are absent from a tree in the mapping, as the MATLAB step-1 mappings did,
   was tested (with v1) and does not change PhyloNet's score.
6. **PhyloNet version: not the cause.** The whole pipeline rerun with
   PhyloNet 3.5.0 (the version of the paper) gave the same pairings, the
   same ties and the same MUL tree (tested with v1, before the step-2
   deduplication). Only 9 of the 2740 step-1/step-2 scores differed between
   the versions (all for candidates that were not chosen), which again
   shows that the search is heuristic.
7. **Rooting of the gene trees: changes little here.** See the next
   section.

### Rerun with gene trees rooted on IA2170

This is an extra analysis, reported here and not asserted by the package
tests. Same data, allele table, PhyloNet version and settings as above,
but every gene tree first rooted on the outgroup:

```r
rooted <- root_gene_trees(mainz$trees, mainz$alleles, outgroup = "IA2170")
res_rooted <- assign_homoeologs(rooted, mainz$alleles, outgroup = "IA2170")
```

Rooting (`attr(rooted, "rooting")`): g1, g3, g4 and g5 were rooted on the
clade of their IA2170 alleles. At g2 the three IA2170 alleles are not
monophyletic, so g2 was rooted on the first one in table order
(IA2170_4_2), with a message. Afterwards `check_alleles()` gives no
"unrooted" notes; the polytomy counts are unchanged (4, 9, 5, 7, 2).

Result:

- PhyloNet runs as above (116 + 1328 + 1 + 1 = 1446); run time 26.8 s.
- Extra lineages of the returned (outgroup-rooted) MUL tree: **190**;
  PhyloNet's own rooting: 193. These are not directly comparable with the
  193 / 195 above, because the gene trees differ (rooted vs unrooted).
- Best step-2 scores: LPS168_9 91, LPS189 78, LPS150_1 85, LPS119_7 73
  (unrooted run: 90, 78, 84, 74; again on different gene trees).
- Ties: 13 records. Compared with the unrooted run, step-1 ties appear at
  g3 for LPS168_9 (2 tied) and LPS189 (2 tied), and the LPS119_7 step-1
  tie at g3 disappears; the step-2 ties are 24 / 24 / 4 / none as before.
- Pairings: identical to the unrooted run at every accession and locus
  except locus g3 (C12) of two accessions:
  - LPS119_7: unrooted, both C12 alleles went to LPS119_7_2 (the two step-1
    candidates tied at 30 and the first was kept); rooted, splitting them
    scores 29 against 30, so LPS119_7_C12_2 now goes to LPS119_7_1 and
    LPS119_7_C12_1 stays in LPS119_7_2.
  - LPS189: unrooted, LPS189_C12_1 and LPS189_C12_2 went to LPS189_1 and
    LPS189_2 separately; rooted, both go to LPS189_1 (step-1 tie at 29, the
    first candidate kept), and LPS189_2 has no C12 allele.
- MUL tree: the same topology as the unrooted run (checked with
  `ape::all.equal.phylo(..., use.edge.length = FALSE)`; the two runs differ
  only in branch lengths):

  ```
  ((LPS119_7_2:0,((LPS131:1,LPS135:1):3,((LPS189_3:1,LPS181:4):4,(((LPS138:3,
  LPS134:13):13,(LPS168_9_1:2,LPS168_9_2:1):3):18,((LPS150_1_1:3,LPS150_1_2:1):5,
  ((LPS163:3,LPS166:3):7,((LPS168_9_3:2,(LPS189_1:0,LPS189_2:0):1):6,(LPS119_7_1:1,
  LPS064:3):5):14):21):26):14):3):2):1,IA2170:2):0;
  ```

Comparison with Fig. 4a: because the topology is the same, every verdict
in the table above is unchanged (same matches, same differences). Rooting
the gene trees does not bring the result closer to Fig. 4a as transcribed.

Fig. 4a variants scored again (point 1 above, with this run's rooted gene
trees and allele mapping, i.e. `final_score.nex` of this run): the best of
the 45 variants scores **185** (the same tree as `st45`), and 8 of the 45
score below **190**, the score of this run's MUL tree (4 score exactly
190). The conclusion of point 1 therefore also holds with rooted gene
trees: for this run's allele assignment, a tree resembling Fig. 4a fits
the gene trees better than the tree `Infer_ST_MDC` returned. As before,
this does not test the exact Fig. 4a tree or the paper's own allele
assignment.

This run is not shipped as an `.rds` file; `inst/scripts/leucanthemopsis.R`
reruns and prints it.
