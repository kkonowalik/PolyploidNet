# Plan: improvements for PolyploidNet after 0.2.0

Date: 2026-12-15. Status: **done in version 0.3.0** (2026-12-23), except where
noted. The plan is kept as it was written; what changed:

- **A** (tree sets): `tree_sets()`, `read_tree_sets()`, `homoeolog_support()`
  (replicates and consensus) and `sets = "average"` / `"best"`. With the
  built-in engine 100 replicates take minutes on one core, not hours.
- **B** (unrooted): `gene_trees = "unrooted"`, built-in engine only.
- **C** (ties, label twins, jackknife): `ties = "all"`, `equal_trees`,
  `homoeolog_support(type = "jackknife")`.
- **D** (scalability): `method = "search"`; tested up to 22x.
- **E** (several accessions): `pool_accessions = TRUE`.
- **F** (network): `mul_to_network()`, `write_network()`. Polyphest's folding
  with a tolerance was not added.
- **G** (back-ends): **two statements below were wrong.** PhyloNet 3.8.5 with
  `InferNetwork_MP_Allopp` can be downloaded from
  <https://github.com/NakhlehLab/PhyloNet/releases>; only the page at Rice
  University still has 3.8.2. It is supported by `infer_network_phylonet()`.
  PhyNetPy does state a licence (MIT, on PyPI). It was tested (version 0.7.0):
  with two alleles per diploid it gave a wrong network after two minutes, with
  one allele per species and subgenome the right one in a second. It would only
  be useful after our assignment, and is still an alpha version, so it was not
  added. The scorer in C++ became the built-in engine.
- **H** (odd ploidy): treated as the next even ploidy with one allele missing.
- **I** (housekeeping): done.

## Starting point

PolyploidNet 0.2.0 reproduces the 2017 method exactly on the published
example and has these features:
- gene-tree rooting;
- encoding-safe input;
- deduplicated step 2;
- the reported score refers to the returned tree;
- CI on Linux, macOS and Windows (R release and 4.1).

The 2017 paper itself lists open problems in "Concerns and prospects", points 1–6:
1. ties;
2. confidence of the pairing;
3. gene-tree uncertainty;
4. likelihood instead of parsimony;
5. scalability;
6. several accessions per polyploid.

A reviewer asked for sets of trees per locus. AllCoPol (2020, same group)
addressed points 3 and 5 with posterior samples, tabu search and a
consensus. The items below are ordered by value to users and by how much
later items depend on them.

## A. Gene-tree uncertainty: sets of trees per locus (highest priority)

**Goal:** accept, for each locus, either a posterior sample (e.g. MrBayes `.t` / `.trees` after burn-in) or a set of equally parsimonious trees (PAUP*, TNT, MPBoot), and report how stable the pairings and the MUL tree are.

**Facts that constrain the design:**
- **PhyloNet cannot take a set of trees per locus.** PhyloNet 3.8.2 rejects tree sets per locus in `Infer_ST_MDC` and `DeepCoalCount_tree` ("Expected identifier list, found identifier set list"; tested). Sets therefore have to be handled in R.
- **Run time per analysis:** one complete analysis of the *Leucanthemopsis* data takes about 27 s (1,448 PhyloNet runs, ≈ 19 ms each when run in batch). The example takes about 10 s.

**Options:**

| Option | What it does | Cost for *Leucanthemopsis*, 100 trees per locus | Verdict |
|---|---|---|---|
| A1 **Replicates + consensus** (like AllCoPol) | draw M joint samples (one tree per locus each), run the full analysis on each, then summarise | M × 27 s: 100 replicates ≈ 45 min on 1 core, ≈ 6 min on 8 cores | **recommended**; embarrassingly parallel |
| A2 **Best tree per locus in step 1** | step 1 also chooses, per locus, the (tree, pairing) with the fewest extra lineages; steps 2 and final then use those trees | step 1: 116 × 100 = 11,600 runs ≈ 4 min; step 2 unchanged | cheap; in the spirit of MDC, but optimistic (picks the tree that fits best), so it gives no support values |
| A3 **All combinations** | every combination of one tree per locus | 100⁵ = 10¹⁰ analyses | **not tractable**; listed only to rule it out |

**Posterior set and parsimony set together:** yes, both are possible, with the same machinery. A tree source is just a list of tree sets per locus. A posterior sample and a set of equally parsimonious trees are two sources:
- each can be analysed with A1 separately, and the two summaries compared;
- or the two can be pooled with weights.
For parsimony sets, the trees are equally optimal and are weighted uniformly. If a set is large (thousands of trees), it is subsampled to M trees per locus, just like a posterior sample.

**Summary output:**
- frequency of each pairing per polyploid and locus;
- frequency of each subgenome assignment, with subgenome labels aligned across replicates, as AllCoPol's `align_clusters` does;
- majority-rule consensus MUL tree with clade frequencies;
- distribution of extra-lineage scores.

**Work:**
- **Readers:** MrBayes `.t` with burn-in, NEXUS tree blocks with many trees, plain Newick lists. Map allele labels per tree using the existing allele table.
- **Execution:** `analyse_tree_sets(tree_sets, alleles, outgroup, replicates = 100, cores = 1, seed)`. Replicates run with `parallel` (base R; on Windows via a PSOCK cluster). Each replicate uses its own work folder.
- **Summary:** `summarise_replicates()` with print and plot methods.
- **Tests:** a small posterior set, checked for determinism with a seed and for identical results whether run on 1 core or 2.

## B. Rooting choices: unrooted MDC as an alternative

- **PhyloNet 3.8.2 has `Infer_ST_MDC_UR`, which treats gene trees as unrooted** (tested: on four example trees it gives 6 extra lineages against 8 with the rooted command). Its output format is like the `_Time` variant. The `-ur` flag on `Infer_ST_MDC` appears to be ignored.
- **Proposal:** `assign_homoeologs(..., gene_trees = c("rooted", "unrooted"))`. With "unrooted", every step uses `Infer_ST_MDC_UR`, and the final rescore needs an unrooted counterpart (to check: whether `DeepCoalCount_tree` has an unrooted option).
- Rooting with `root_gene_trees()` and running unrooted are then both available, and the docs explain the difference.

## C. Ties and support

1. **Follow all ties:**
   - **step 1:** carry every tied pairing into step 2, which multiplies the step-2 candidates;
   - **step 2:** run the final analysis for each tied assignment;
   - **output:** all tied MUL trees, plus their strict consensus.
   - Cap the number of tied paths and warn when the cap is reached.
2. **Remove the remaining label-symmetry twins** (when the fixed first locus has ≥ 2 empty subgenomes). This makes tie counts exact.
3. **Jackknife over loci:** rerun the analysis with each locus left out, and report how often each pairing and clade survives. This is cheap: k reruns.

## D. Scalability

- **The problem:** exhaustive step 2 grows as (p!)^(k−1). For an octoploid with 10 loci that is 24⁹ ≈ 2.6 × 10¹².
- **Fix:** add a heuristic search mode, used when the count exceeds `max_runs`. Start from the best step-1 pairing, then search by local moves (swap the subgenome labels of two pairs at one locus) as hill-climbing with restarts, or as a tabu search like AllCoPol's. Exhaustive search stays the default when it is feasible.
- **Faster runs:** run PhyloNet in parallel by splitting the step-2 chunks across several JVMs.
- **Octoploids:** the combinatorics already support even ploidy of any level. Add tests and documentation for 8x.

## E. Several accessions per polyploid species

- **Problem:** subgenomes are inferred separately for each accession, so they have to be matched across accessions of the same species. The 2017 paper, point 6, notes this is not implemented.
- **Approach:** a permutation step over subgenome labels between accessions that minimises extra lineages. AllCoPol's label alignment is a model.
- **Output:** one pseudo-diploid set per species.

## F. From MUL tree to network

- **Today:** the MUL tree is exported for PADRE or Dendroscope.
- **Add:** fold the MUL tree into a network in R, in the PADRE style. Optionally use Polyphest's tolerance-based folding, which models ILS. Then export the network as extended Newick, which Dendroscope and PhyloNet read.
- **Optional:** score candidate networks with PhyloNet `DeepCoalCount_network`, which is available in 3.8.2.

## G. Back-ends and newer PhyloNet software (question 3)

- **PhyloNet 3.8.3 / MPAllopp:**
  - **Status:** the command page lists `InferNetwork_MP_Allopp` and `DeepCoalCount_AlloppNet` "since 3.8.3", but the download is still 3.8.2, built in March 2022, and does not contain them (verified in the jar).
  - **Assessment:** once a 3.8.3 jar is available, it makes sense to support it as an optional network step that takes PolyploidNet's pairings as its subgenome assignment. The package already detects the PhyloNet version, and the output reader is version-tolerant.
  - **Action:** ask the Nakhleh lab for the jar, or build it from the source.
- **PhyNetPy (v0.7.0, Python):**
  - **What it offers:** MDC, likelihood, pseudo-likelihood and Bayesian criteria, an allopolyploid model, simulators, and network comparison.
  - **How we could use it:** it could be called from R through `reticulate`, as an optional back-end (Suggests, not Imports).
  - **Assessment:** worth a time-boxed prototype later, for network inference and comparison after the MUL tree, but not as a replacement for PhyloNet now:
    - the licence is not stated;
    - there is no publication yet;
    - the API is young (versions 0.2–0.7);
    - it does not mention allele-to-subgenome assignment, which is PolyploidNet's core.
  - **Action:** revisit when it reaches 1.0 or has a paper.
- **PhyloNet-HMM:**
  - **What it is:** a 2014 HMM method that detects introgression along genome alignments.
  - **Assessment:** it answers a different question and does not use gene trees per locus. Integrating it does not make sense for this package.
- **Native MDC scorer in R/C++:** scores a fixed species tree without Java. It makes rescoring, jackknife and replicate summaries faster, and is a stepping stone towards removing Java for small problems.

## H. Odd ploidy (triploids, pentaploids)

- **Design question:** should alleles form pairs plus one singleton subgenome, matching an odd number of parental genomes such as 2x + 1x gametes? This needs biological input from you before any design.

## I. Housekeeping (small, can be done any time)

Deferred items from PR #1:
- remove the unused `n_step2_combinations()`;
- strengthen two test assertions;
- stop the internal `fmt_num` showing in `plot()` usage;
- word the "10^15" run-count message better;
- include the CI skip count in the "PhyloNet tests" line.

## Suggested order

1. A (tree sets: A1 replicates + consensus, with A2 as a quick option), together with C3 (jackknife). These share the replicate machinery.
2. B (unrooted MDC option): small and independent.
3. C1–C2 (ties).
4. D (heuristic search, parallel runs, octoploids).
5. E (several accessions), then F (network).
6. G (back-ends) as the tools mature; H after the biological design is settled.

Rough effort, in working days including tests and review: A 4–6, B 1, C 3–4, D 4–6, E 3–4, F 3–5, G 2–3 per back-end.
