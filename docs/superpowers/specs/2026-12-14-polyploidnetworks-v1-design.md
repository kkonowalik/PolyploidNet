# PolyploidNet v1 — design

Date: 2026-12-14
Status: approved 2026-12-14 (name and PhyloNet version updated after approval)

## Intent

Modernise the permutation/MDC method of Oberprieler, Wagner, Tomasello &
Konowalik (2017, *Methods Ecol. Evol.* 8: 835–849) and make it usable by
other people. The original is a set of MATLAB scripts (Bioinformatics
Toolbox + PhyloNet 3.5.0) driven by editing a header and pressing F5. The
new form is an R package on GitHub that anyone with R and Java can install
and run on their own gene trees.

No paper and no CRAN release are planned. The package should still be
tidy and documented enough for strangers to use from GitHub.

## Goals (v1)

1. Reproduce the published method: two permutation steps per polyploid
   accession, then a final MDC run for the multilabelled (MUL) species
   tree. The result must be the same as the MATLAB scripts on the same
   input.
2. Replace "edit the header and press F5" with R functions, R objects and
   readable results.
3. Help users build and check the allele table (which tip belongs to which
   accession and species, and the ploidy of each accession).
4. Fix the weak points found in the MATLAB code:
   - PhyloNet output read by fixed line positions;
   - taxa found by name pattern rather than by exact name;
   - even ploidy only, with no clear error;
   - hard-coded `Data/` paths;
   - fake unit branch lengths after pruning when the branch-length
     option is on;
   - ties broken silently.
5. Read the original MATLAB input format, so `example.txt` and
   `Input_Mainz.txt` work unchanged.

## Non-goals (v1)

- A native R/C++ MDC species-tree search. PhyloNet does the search. A
  small native function that scores one *fixed* species tree is allowed,
  for checking results only.
- Network inference from the MUL tree (PADRE, Dendroscope). v1 exports the
  MUL tree for those tools.
- Following all tied solutions through the search, jackknife support,
  posterior tree samples, heuristic search, and matching subgenomes across
  several accessions of one species. All of these are planned for v2.
- Odd ploidy levels (triploids, pentaploids). v1 stops with a clear error.
- CRAN submission.

## Anti-goals (failure even if it "works")

- Results that differ silently from the published method on the same input.
- Making users rename alleles by hand (the MATLAB "g1/g2" rule) to keep
  names unique across loci.
- Failures that are hard to understand: a missing jar, a missing Java, or
  an unmatched tip label must each produce a plain message naming the
  problem.
- Starting a run of millions of PhyloNet jobs without warning.

## Constraints

- R ≥ 4.1. Hard dependency: `ape`. Suggests: `testthat` (≥ 3), `knitr`,
  `rmarkdown`.
- Java ≥ 8 on the user's machine.
- PhyloNet is not bundled (its own licence is not stated in the jar). The
  user downloads it from the PhyloNet website and points the package at the
  jar. **Target version: PhyloNet 3.8.2** (current). On the example data,
  3.8.2 gives scores identical to 3.5.0 for all 543 runs; it prints them as
  `33.0` instead of `33`. The output reader accepts both formats, so the
  shipped 3.5.0 outputs remain usable as test fixtures. Other versions run
  with a warning, and the reader stops if its assumptions fail.
- The README states that PolyploidNet is built on PhyloNet but is not part
  of it.
- The package lives at the root of the existing repository
  `kkonowalik/polyploid_species_networks`.

## Approaches considered

| | Approach | Trade-off |
|---|---|---|
| **A (chosen)** | Call PhyloNet as an external program (`system2("java", …)`). Write each step's commands into one NEXUS file, as the MATLAB code does, so Java starts once per step. | Simple, transparent and matches the paper exactly. Needs Java and the jar, and writes temporary files. |
| B | Call PhyloNet inside R through `rJava`. | Avoids temporary files, but `rJava` is often hard to install (especially on macOS and Windows), which works against accessibility. |
| C | Write our own MDC species-tree search. | No Java needed and potentially much faster, but it is a research project in itself. Deferred to v2+. |

## Design

### User-facing functions

```r
# 1. Inputs
trees <- read_gene_trees(c(B12 = "B12.tre", B20 = "B20.tre"))  # Newick/NEXUS files, text, or ape objects; named by locus
legacy <- read_matlab_input("Input_Mainz.txt")                   # -> list(trees, alleles)

# 2. Allele table helper
tab <- allele_table_template(trees,
                             accessions = c("LPS119_7", "LPS168_9", ...),  # optional
                             file = "alleles.csv")                         # user checks/edits in a spreadsheet
tab <- read_allele_table("alleles.csv")
check_alleles(trees, tab)          # validation report; errors on fatal problems
plot_alleles(trees, tab, locus = "B12")   # tree with tips coloured by accession

# 3. Analysis
set_phylonet("~/bin/PhyloNet_3.5.0.jar")   # or env var PHYLONET_JAR
res <- assign_homoeologs(trees, tab, outgroup = "Castrilanthemum",
                         branch_lengths = FALSE)
res                     # print: chosen pairings, extra lineages, ties
plot(res)               # MUL tree
write_mul_tree(res, "mul_tree.tre")
```

### Allele table

There is one row per tip label per locus. Columns:

- `locus`
- `allele`: the tip label as it appears in the tree
- `accession`
- `species`: taxon used in the species tree. For diploids several
  accessions may share one species. For polyploids it defaults to the
  accession, because each polyploid accession is analysed on its own, as
  in the paper.
- `ploidy`: an integer. 2 means diploid.

How `allele_table_template()` fills the table:

- With `accessions` given, each tip gets the longest accession code that
  prefixes it.
- Without them, the accession is a guess: the label minus trailing
  `_<number>` and locus-name parts. The `note` column marks every row as
  "guessed".
- `species` defaults to the accession and `ploidy` to `NA`. The user fills
  these in.

`check_alleles()` checks that:

- every tip of every tree is in the table and every table row is in a tree;
- no tip label belongs to two accessions;
- ploidy is filled in, even and at least 2;
- a polyploid has no more alleles at a locus than its ploidy (error);
- a polyploid with 0 or 1 alleles at a locus gets a note (that locus is
  skipped in step 1, as in the MATLAB code);
- a diploid accession has no more than 2 alleles at a locus (warning only);
- the outgroup exists.

It also returns an accession × locus matrix of allele counts.

`read_matlab_input()` builds the same table from the legacy mapping line.
Diploids get their species from the mapping. Polyploid tips (unmapped)
are grouped by the accession codes the user passes, with their ploidies.

### Internal pipeline (for each polyploid accession, as in the paper)

0. **Rename.** Internally rename every polyploid allele to a unique,
   PhyloNet-safe name (`<allele>__<locus>`) and map back in all output.
   Users never have to make names unique across loci.
1. **Prune.** Drop the other polyploid accessions from every tree
   (`ape::drop.tip`, exact labels). Branch lengths are kept only when
   `branch_lengths = TRUE`. In that case every tree must have them,
   otherwise the function stops with an error.
2. **Step 1, pairs within each locus.** At each locus with ≥ 2 alleles,
   list every split of the alleles into ploidy/2 unordered pairs. Missing
   alleles are padded as "empty", as in the MATLAB code, and duplicate
   mappings are removed. For each split, map pair *i* to the pseudo-diploid
   `<acc>_i` and run `Infer_ST_MDC` (or `Infer_ST_MDC_Time`) on that one
   locus together with all diploids. Keep the split with the fewest extra
   lineages. Ties: keep the first, as in the paper, and record all tied
   splits.
3. **Step 2, matching pairs across loci.** Fix the order at the first
   locus. At every other locus try all (ploidy/2)! ways of assigning its
   pairs to `<acc>_1 … <acc>_p`, which gives (p!)^(k−1) combinations. Run
   MDC on all loci for each combination and keep the minimum. Record ties.
4. **Final run.** Run one MDC analysis on the unpruned trees with every
   polyploid's chosen assignment. The result is the MUL tree and its number
   of extra lineages. Root it on the outgroup (exact label).

### Running PhyloNet and reading its output

- **Running:** each step writes one NEXUS file (TREES block + PHYLONET
  block with one command per combination) into `workdir` (default: a
  temporary folder; `keep_files = TRUE` keeps it). It runs
  `java -jar <jar> file.nex`, capturing stdout and stderr separately.
- **Reading:** split stdout into blocks at each echoed `Infer_ST_MDC…`
  line. From each block take the species tree and the integer from
  "Total number of extra lineages:N" (or the `_Time` form "…; N extra
  lineages in total"). Match blocks to commands in order, and confirm by
  comparing the echoed allele mapping (whitespace removed). If the counts
  differ or a block cannot be read, stop with the PhyloNet output attached.
- **Size check:** before any Java call, count the planned runs. If they
  exceed `max_runs` (default 1e5), stop and say how many runs and why.
  Very large step-2 files are split into chunks.

### Result object (`polyploid_mdc` S3 class)

- `pairings`: data frame (accession, locus, subgenome, alleles).
- `step1`, `step2`: data frames of every combination tried with its
  score, so the scores can be inspected.
- `ties`: which steps had tied minima.
- `mul_tree`: `phylo`, rooted.
- `extra_lineages`.
- `settings`: command, branch-length flag, PhyloNet version, call.

Methods: `print`, `plot`, `summary`, plus `write_mul_tree()` (Newick).

## Testing

- **Unit tests** (no Java needed) for:
  - the pair and permutation generators, checked against the paper's
    counts N_apc and N_tuples;
  - renaming and mapping back;
  - the allele-table helper and checks;
  - the output reader, run on the shipped PhyloNet output files.
- **Golden tests** (skipped when Java or the jar is missing), on
  `example.txt`:
  - the generated step-1 and step-2 NEXUS command sets match the shipped
    `T_step1.nex` and `T_step2.nex` (as sets, allowing for renaming);
  - the chosen pairings match `final_run_step3.nex`. Note: step 2 of the
    example has a two-way tie at 33 extra lineages (2 of 512
    combinations); the first one is the published choice, and the tie must
    be reported;
  - the final run gives 33 extra lineages.
- **Real-data check** (`Input_Mainz.txt`, skipped on CRAN-like checks): it
  runs, and the MUL tree is compared with Fig. 4a of the paper. This
  comparison is reported, not asserted, because ties may resolve
  differently.

## Repository layout

```
DESCRIPTION, NAMESPACE, LICENSE, README.md
R/                      package code
man/                    roxygen-generated docs
tests/testthat/         tests + fixtures (shipped PhyloNet outputs)
inst/extdata/           example.txt, Input_Mainz.txt
inst/matlab/            original MATLAB scripts, for reference
vignettes/getting-started.Rmd   (evaluated only if PhyloNet is available; otherwise shows precomputed results)
docs/superpowers/       design + plan
```

The PhyloNet jar is not committed and is listed in `.gitignore`.

## Left to the builder

- Internal function structure and file names under `R/`.
- The exact separator used when renaming (it must be PhyloNet-safe).
- How the vignette shows results when PhyloNet is missing.
- Package licence: proposed GPL-3, so it is compatible with PhyloNet.
  Confirm with the user before release.
