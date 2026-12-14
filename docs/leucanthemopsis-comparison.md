# Leucanthemopsis: PolyploidNet v1 compared with Oberprieler et al. (2017), Fig. 4a

Date: 2026-12-14. PolyploidNet 0.1.0, PhyloNet 3.8.2, `Infer_ST_MDC` with
default settings (`branch_lengths = FALSE`).

## Run

Script: `inst/scripts/leucanthemopsis.R` (result saved as
`inst/extdata/leucanthemopsis_result.rds`).

```r
mainz <- read_matlab_input("inst/extdata/Input_Mainz.txt",
  c(LPS119_7 = 4L, LPS150_1 = 4L, LPS168_9 = 6L, LPS189 = 6L))
res <- assign_homoeologs(mainz$trees, mainz$alleles, outgroup = "IA2170")
```

Input: five gene trees, read as `g1`..`g5` (nuclear B12, B20, C12, C16 and
the concatenated plastid psbA-trnH + trnC-petN tree). `check_alleles()`
reports no errors (19 warnings: diploid *species* with more than two
alleles, because the mapping lumps several accessions into one species;
9 notes: all five gene trees are unrooted, with a basal polytomy, and every
polyploid has one allele in the plastid tree).

- PhyloNet runs: 116 in step 1, 2624 in step 2, 1 final run (2741 in total).
- Run time: 47.6 s.
- Extra lineages of the final tree: 195 (as reported by PhyloNet for its own
  rooting; see point 2 under "What plausibly explains the differences").

Taxa (codes as in the mapping line; the diploid codes lump several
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

## MUL tree obtained

```
((LPS119_7_2:4,((LPS131:1,LPS135:1):3,((LPS189_3:1,LPS181:4):4,(((LPS138:3,LPS134:13):13,
(LPS168_9_1:2,LPS168_9_2:1):3):18,((LPS150_1_1:3,LPS150_1_2:1):5,((LPS163:3,LPS166:3):7,
((LPS168_9_3:2,(LPS189_2:0,LPS189_1:0):1):6,(LPS119_7_1:1,LPS064:3):5):14):21):26):14):4):3):0,IA2170:2);
```

(Branch lengths are PhyloNet's per-branch extra-lineage counts.)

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

## Pairings

| Accession | Loci | Step-1 runs | Step-2 runs | Best step-2 score | Tie records |
|---|---|---|---|---|---|
| LPS168_9 (6x) | 5 | 54 | 1296 | 90 | 3 |
| LPS189 (6x) | 5 | 43 | 1296 | 78 | 2 |
| LPS150_1 (4x) | 5 | 10 | 16 | 84 | 3 |
| LPS119_7 (4x) | 5 | 9 | 16 | 74 | 4 |

Alleles per subgenome (loci: g1 = B12, g2 = B20, g3 = C12, g4 = C16,
g5 = plastid):

- LPS119_7_1: B12, B20, C16 and the plastid allele; LPS119_7_2: B20 and C12
  only.
- LPS150_1_1: B12, B20, C12, C16 and plastid; LPS150_1_2: B12 (1 allele)
  and C12 only.
- LPS168_9 and LPS189: all three subgenomes have alleles at three or more
  loci (full table: `res$pairings`).

## Ties

The first optimum was kept every time, with ties broken in the same order
as the original MATLAB code; all are recorded in `res$ties`:

- LPS168_9: step 1 at g2 (2 tied) and g4 (3 tied); step 2: 48 tied
  combinations.
- LPS189: step 1 at g4 (4 tied); step 2: 48 tied combinations.
- LPS150_1: step 1 at g1 (2) and g4 (2); step 2: 4 tied combinations.
- LPS119_7: step 1 at g1, g2, g3 and g4 (2 each); step 2: no tie.

For the two hexaploids, the 48 tied step-2 combinations are only 24
distinct allele mappings: the plastid tree has one allele and two empty
places, and swapping the two empty places gives the same mapping twice.

## Comparison with Fig. 4a

Fig. 4a, written with the same codes (x2 = both copies):
`(IA2170, ((LPS131, LPS135), ([((((((LPS134, LPS138), LPS168x2), LPS150x2), LPS163), LPS166), ((LPS064, LPS181), LPS119x2))], [(LPS189x3, LPS168x1)])))`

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

## What plausibly explains the differences

No package code was changed for this comparison. (Later, the tie-break
order was changed to match the MATLAB code exactly; rerunning the analysis
with it gave exactly the same pairings, ties, MUL tree and score as
reported here.) The following were checked:

1. **The default MDC search did not return the best tree for this allele
   assignment.** We scored fixed species trees with PhyloNet's
   `DeepCoalCount_tree`, using the gene trees and the allele mapping of this
   run's final step (all trees rooted on IA2170). The trees scored had the
   Fig. 4a topology as transcribed above, with our subgenome tips put in the
   Fig. 4a places (LPS168_9_1/_2 or another two copies next to
   *pulverulenta* + *bilbilitanum*, both LPS150_1 copies, both LPS119_7
   copies next to *alpina* + *tomentosa*). Fig. 4a does not resolve the
   LPS189 + LPS168 clade, so we tried all 45 variants of it (15 rooted
   resolutions of 4 tips x 3 choices of which LPS168 copy joins LPS189).
   The best variant scores **186** extra lineages, and 12 of the 45 score
   below **193**, the score of our MUL tree rooted on IA2170.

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
   within 8 minutes.

   How to reproduce: rerun with
   `assign_homoeologs(..., workdir = "leuc_work", keep_files = TRUE)`. The
   file `leuc_work/final.nex` holds the gene trees `g1`..`g5` (TREES block)
   and the final command with the allele mapping `<...>` (internal codes:
   `s1` = IA2170, `s2` = LPS131, `s3` = LPS135, `s4` = LPS134, `s5` =
   LPS163, `s6` = LPS166, `s7` = LPS138, `s8` = LPS064, `s9` = LPS181,
   `s10_j` = LPS168_9_j, `s11_j` = LPS189_j, `s12_j` = LPS150_1_j,
   `s13_j` = LPS119_7_j). Copy its TREES block, add the species trees to
   it, and replace the PHYLONET block (PhyloNet 3.8.2, `java -jar
   PhyloNet.jar fig4.nex`):

   ```
   BEGIN TREES;
   Tree g1 = ...;   (g1..g5 copied from final.nex)
   Tree st45 = (s1,((s2,s3),(((((((s4,s7),(s10_1,s10_2)),(s12_1,s12_2)),s5),s6),((s8,s9),(s13_1,s13_2))),(s10_3,(s11_3,(s11_1,s11_2))))));
   Tree st46 = ((s13_2,((s2,s3),((s11_3,s9),(((s7,s4),(s10_1,s10_2)),((s12_1,s12_2),((s5,s6),((s10_3,(s11_2,s11_1)),(s13_1,s8)))))))),s1);
   END;
   BEGIN PHYLONET;
   DeepCoalCount_tree {st45} (g1,g2,g3,g4,g5) -a <mapping from final.nex>;
   DeepCoalCount_tree {st46} (g1,g2,g3,g4,g5) -a <mapping from final.nex>;
   END;
   ```

   `st45` is the best Fig. 4a variant (186); `st46` is our MUL tree rooted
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
   as PolyploidNet reports it, the same topology scores 193 with
   `DeepCoalCount_tree`. The printed "Extra lineages: 195" therefore refers
   to PhyloNet's rooting, not to the plotted tree.
3. **Ties: not the cause, if the paper used these scripts.** There are 12
   tie records (above). PolyploidNet breaks ties in the same order as the
   MATLAB code (its step-1 and step-2 commands were checked one by one
   against the MATLAB output for the example), so on the same scores it
   carries forward the same tied candidate.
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
   was tested and does not change PhyloNet's score.
6. **PhyloNet version: not the cause.** The whole pipeline rerun with
   PhyloNet 3.5.0 (the version of the paper) gives the same pairings, the
   same ties and the same MUL tree. Only 9 of the 2740 step-1/step-2 scores
   differ between the versions (all for candidates that were not chosen),
   which again shows that the search is heuristic.
