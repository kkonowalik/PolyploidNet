# PolyploidNet v1.1 fixes — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Fix every item deferred from the v1 reviews, add gene-tree rooting and encoding handling, credit the original publication correctly, and verify the package on Windows/macOS/Linux via CI.

**Architecture:** Same package, same structure (R/ files per responsibility). Where a better behaviour than the MATLAB original exists, prefer it (user decision 2026-12-14: "we do not need to mimic exactly the MATLAB implementation if something may be done better"), but keep MATLAB's tie-break ORDER (already matched, harmless).

**Tech Stack:** R ≥ 4.1, ape, testthat 3e, roxygen2; PhyloNet 3.8.2; GitHub Actions (r-lib/actions).

**Spec:** `docs/superpowers/specs/2026-12-14-polyploidnetworks-v1-design.md` (v1 design; this plan amends it with the user decisions below).

## User decisions (2026-12-14, binding)
- Polytomies must never be resolved silently (current behaviour keeps them; make their presence visible).
- Offer rooting of every gene tree (MrBayes output is unrooted).
- Licence GPL (>= 3) stays. Do NOT list the paper's co-authors in DESCRIPTION; the package author is Kamil Konowalik alone (aut, cre). Point to the original publication (Oberprieler, Wagner, Tomasello & Konowalik 2017, Methods Ecol. Evol. 8: 835–849, doi:10.1111/2041-210X.12694) as the source of the method and the citation.
- Encoding: read UTF-8 correctly and handle non-UTF-8 (Excel cp1250/cp1252) files.
- Windows must be checked.
- Fix all deferred review items; prefer better behaviour over MATLAB mimicry.

## Global Constraints
- `Imports`: ape plus base packages (graphics, grDevices, stats, utils, tools). No new non-base dependencies.
- Every Java-dependent test calls `skip_if_no_phylonet()`. PhyloNet jar never committed.
- Tests must stay pristine (no stray warnings/output); `devtools::check()` 0 errors / 0 warnings.
- Published example must still give: 33 extra lineages, the published pairings, MATLAB-order golden tests passing.
- Commit trailers as in the session instructions. Do not push (controller pushes).

## Review Focus
1. A user's MrBayes NEXUS trees where the outgroup's alleles are not monophyletic in some gene tree → rooting must not fail silently or crash; report what was done per locus.
2. A CSV saved by Polish Excel (cp1250) with "ł", "ś" in a note or species column → readable with a clear path; no silent truncation.
3. After step-2 deduplication, the count checked against `max_runs` and the tie counts must refer to distinct mappings; order of first occurrences must stay MATLAB order (golden tests).
4. The reported `extra_lineages` must be the score of the tree that is printed/plotted/exported.
5. CI on Windows: paths with spaces (runner temp dirs), Java discovery, jar download.

---

### Task 1: Inputs — encoding, rooting, polytomy visibility, metadata, allele-table minors

**Files:** Modify `DESCRIPTION`, `R/allele_table.R`, `R/check.R`, `R/plot_alleles.R`; Create `R/root_trees.R`, `inst/CITATION`; tests in `tests/testthat/test-allele-table.R`, `test-check.R`, create `test-root-trees.R`.

**Interfaces — Produces:**
- `read_allele_table(file, encoding = NULL)`: reads raw bytes; strips a UTF-8 BOM; if the bytes are valid UTF-8 (`validUTF8`) decode as UTF-8; otherwise, if `encoding` is given (e.g. "cp1250", "latin1", "windows-1252"), convert with `iconv(from = encoding, to = "UTF-8")`; otherwise stop: "file is not UTF-8 encoded. Save it as 'CSV UTF-8' in your spreadsheet program, or pass encoding = \"cp1250\" (Central European Windows/Excel) or encoding = \"windows-1252\" (Western)". Separator detection (`,`/`;`) and other behaviour unchanged. Never truncate silently.
- `root_gene_trees(trees, alleles, outgroup)`: exported. For each locus, the outgroup species' alleles present in that tree: if monophyletic → `ape::root(tree, outgroup = those tips, resolve.root = TRUE)`; if not monophyletic → root on the first outgroup allele (in table order) with `resolve.root = TRUE`; if no outgroup allele present → leave unchanged. Returns the rooted `multiPhylo` (names kept) with attribute `"rooting"` = `data.frame(locus, method = c("outgroup clade","first outgroup allele","not rooted"), tips)`. Emits one `message()` summarising loci that were not rooted on the full outgroup clade. Branch lengths kept.
- `check_alleles()`: adds a `note` per tree with polytomies: "gene tree <locus> has <n> polytom(y/ies); they are kept as they are (not resolved)". The unrooted note now suggests `root_gene_trees()`.
- DESCRIPTION: `Authors@R: person("Kamil", "Konowalik", role = c("aut","cre"), email = "kamil.konowalik@gmail.com")` only. `inst/CITATION`: `bibentry("Article", ...)` for the 2017 paper (title "A permutation approach for inferring species networks from gene trees in polyploid complexes by minimising deep coalescences", journal "Methods in Ecology and Evolution", volume 8, pages "835--849", year 2017, doi "10.1111/2041-210X.12694", authors Christoph Oberprieler, Florian Wagner, Salvatore Tomasello, Kamil Konowalik), with a `textVersion`, plus a header line saying the package implements that method.
- Allele-table minors: `allele_table_template()` writes `note` as NA (not "") for matched rows so a CSV round trip is identical; accession guess (no codes given) strips ONE trailing `_<digits>` allele number, then ONE `_<locus name>` token, then stops (still flagged "guessed"); `plot_alleles()` shows polyploid accessions with missing ploidy in a legend entry "<acc> (ploidy unknown)" in dark grey instead of plain black.

- [ ] Tests first (RED), then implement (GREEN), then full suite, then commit. Tests must cover: cp1250 file with "łś" errors with the message above without `encoding`, reads correctly with `encoding = "cp1250"`; BOM+UTF-8 "łś" reads correctly; `root_gene_trees` on example trees (all rooted on O, `ape::is.rooted` TRUE, attribute present), on a tree where O's alleles are split (method "first outgroup allele"), and a tree lacking O (method "not rooted"); polytomy note on Input_Mainz trees; DESCRIPTION has a single person; `citation("PolyploidNet")` works after install (`utils::readCitationFile("inst/CITATION")` in a test); note round trip; guess heuristic on "LPS168_9_B12_1" → "LPS168_9"; plot_alleles with NA ploidy runs under pdf(NULL).

### Task 2: Pipeline — step-2 deduplication, score of the returned tree, robustness minors

**Files:** Modify `R/pipeline.R`, `R/ids.R`, `R/phylonet.R`, `R/methods.R`; tests `test-pipeline.R`, `test-phylonet.R`, `test-methods.R`.

**Interfaces — Produces:**
- Step-2 deduplication: per locus, keep only the permutation rows that give a DISTINCT assignment of pairs to subgenomes when empty pairs are considered identical (keep the first occurrence in `subgenome_permutations` order). The step-2 candidate set is the product of these per-locus sets, in the existing MATLAB order (second locus fastest). The run count checked against `max_runs` = sum of step-1 commands + product of per-locus distinct counts (computed before enumeration). `step2` table and `ties` refer to distinct candidates. Golden tests vs T_step2.nex: the example has no empty pairs, so 512 commands remain identical in order. Add a unit test on a hexaploid-like locus with one allele (3 permutations of 6 → 3 distinct... i.e. p = 3 with two empty pairs → 3 distinct rows).
- Final score of the returned tree: after rooting the MUL tree on the outgroup, run PhyloNet `DeepCoalCount_tree {mul} (g1,...,gk) -a <mapping>` on that rooted tree (with internal IDs, using the same unpruned trees and final mapping; tree `mul` added to the TREES block; one extra Java run). New internal parser for its output (`Species_Tree#1 = ...` line and `Total number of extra lineages: N`). Result fields: `extra_lineages` = score of the returned (rooted) tree; new `phylonet_extra_lineages` = PhyloNet's score for its own rooting. `print()` shows "Extra lineages: 193" and, only if different, "(PhyloNet's own rooting: 195)". If the rooting fell back (outgroup not monophyletic) the rescore still applies to the returned tree. If DeepCoalCount fails, warn and keep `extra_lineages = phylonet_extra_lineages`.
- Robustness minors:
  - pruning that leaves a gene tree with < 2 tips for a polyploid run: drop that locus from that polyploid's runs with a `note` in the result (`result$notes`, character vector, printed under "Notes:") instead of failing.
  - step NEXUS file names index-based (`step1_<i>.nex`, `step2_<i>_<chunk>.nex`) so accession names differing only in case cannot collide; the accession name is written in a comment line `[accession: <name>]` at the top of each file.
  - run-count message never prints "Inf": use `format(n, big.mark = ",", scientific = TRUE)` for huge values, and say "more than 10^15" when `!is.finite`.
  - move `diploid_mapping`, `format_mapping`, `user_mapping` (and similar ID/mapping helpers) from pipeline.R to ids.R so pipeline.R is under 300 lines.
  - parser: a block whose echoed line has no `<...>` mapping is an error when `commands` is given; the command-mismatch error attaches the first 20 output lines; add a fragment assertion for the no-tree error; jar-resolution test exercises the env-var branch (option NULL, `PHYLONET_JAR` set, restored after); document in `phylonet_jar()` that an argument/option pointing to a missing file is an error (no fall-through).
  - methods: `plot(x, main = NULL)` suppresses the title (explicit NULL respected); `mul_tip_colors()` ignores NA subgenome values.
  - tests to add: `branch_lengths = TRUE` stops before Java when trees lack lengths; a live `_Time` run on example trees with unit branch lengths (`compute.brlen(tr, 1)`); `keep_files = FALSE` with a pre-existing workdir deletes only the run's files; a single-locus polyploid; remove the two tautological `grepl("U", ...)` assertions in test-pipeline.R (keep the tip-count assertions).

- [ ] Tests first (RED), implement (GREEN), full suite with PHYLONET_JAR, commit in logical commits.

### Task 3: Docs, data, CI

**Files:** Modify `README.md`, `vignettes/getting-started.Rmd`, `docs/leucanthemopsis-comparison.md`, `inst/scripts/leucanthemopsis.R`, `inst/extdata/*.rds`; Create `.github/workflows/R-CMD-check.yaml`.

- [ ] Regenerate `example_result.rds` and `leucanthemopsis_result.rds` (script: install package first; strip jar path). Record what changed (expected: Leucanthemopsis `extra_lineages` 193 with `phylonet_extra_lineages` 195; hexaploid step-2 runs 648 instead of 1296 each; tie counts halved; pairings unchanged).
- [ ] Update `docs/leucanthemopsis-comparison.md` (new numbers; example code uses `system.file()`; mention `root_gene_trees()` as a recommended step and, as an extra section, the result of rerunning with gene trees rooted on IA2170 via `root_gene_trees()` — report pairings/MUL tree/score, compare with Fig. 4a again; this is reported, not asserted).
- [ ] README + vignette: credit the original publication as the source and citation (`citation("PolyploidNet")`); new "Prepare your gene trees" section (rooting with `root_gene_trees()`, polytomies kept and reported); encoding note for CSVs (`encoding = "cp1250"`); outgroup rooting fallback; precise wording "the first locus with at least two alleles is fixed"; reported score is that of the returned tree; tie counts are distinct mappings; re-wrap long lines.
- [ ] `.github/workflows/R-CMD-check.yaml`: on push/PR; matrix `ubuntu-latest`, `windows-latest`, `macos-latest`, R release; steps: checkout, `actions/setup-java@v4` (temurin, 17), `r-lib/actions/setup-r@v2`, `r-lib/actions/setup-pandoc@v2`, `r-lib/actions/setup-r-dependencies@v2` (extra-packages: any::rcmdcheck, needs: check), download PhyloNet 3.8.2 from https://phylogenomics.rice.edu/media/PhyloNet.jar into `${{ runner.temp }}` and set `PHYLONET_JAR` via `$GITHUB_ENV` (bash shell on all OSes), verify its MD5 is 24548ecd3ebeb9a51824a5176010fb16 (warn, don't fail, if different), then `r-lib/actions/check-r-package@v2` with `error-on: '"warning"'`. If the jar download fails, the job continues and Java tests skip.
- [ ] `devtools::check()` locally: 0 errors / 0 warnings. Commit.
