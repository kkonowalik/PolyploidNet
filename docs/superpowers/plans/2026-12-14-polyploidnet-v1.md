# PolyploidNet v1 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** An R package, `PolyploidNet`, that reimplements the permutation/MDC homoeolog-assignment method of Oberprieler et al. (2017), using PhyloNet as an external program and adding helpers to build and check the allele table.

**Architecture:** Pure R plus `ape`. A tidy allele table describes every tip. The pipeline renames all taxa to opaque, PhyloNet-safe IDs. For each step it writes one NEXUS file, runs `java -jar PhyloNet.jar` once, reads the output by content, and maps the results back to the user's names. The result is an S3 object holding the chosen pairings, every score tried, the ties, and the rooted MUL tree.

**Tech Stack:** R ≥ 4.1, ape, testthat 3e, roxygen2, devtools (development only), Java + PhyloNet 3.8.2 (3.5.0 output also readable).

**Spec:** `docs/superpowers/specs/2026-12-14-polyploidnetworks-v1-design.md`

## Global Constraints

- Package name `PolyploidNet`. It lives at the repository root. Licence GPL-3, provisional and to be confirmed by the user before release.
- `Imports: ape` only. `Suggests: testthat (>= 3.0.0), knitr, rmarkdown`. `Depends: R (>= 4.1)`.
- The PhyloNet jar is never committed (`.gitignore`: `*.jar`). Jar location order: argument, then `getOption("PolyploidNet.phylonet")`, then env var `PHYLONET_JAR`.
- Known jar MD5s: `24548ecd3ebeb9a51824a5176010fb16` = "3.8.2", `6ba994bdaf48a953bbb6410b5967af14` = "3.5.0". Any other jar gives a warning ("untested PhyloNet version") and the run continues.
- Every Java-dependent test calls `skip_if_no_phylonet()`.
- Ties: keep the first optimum in enumeration order and record all of them. The enumeration order is defined in Task 4.
- Odd ploidy, or ploidy < 2, stops with an error. Default `max_runs = 1e5`. If the planned PhyloNet runs exceed it, stop before any Java call. The message gives the number of runs.
- With `branch_lengths = TRUE`, every tree must have branch lengths; otherwise stop. With `FALSE`, branch lengths and node labels are stripped before writing.
- README states: "PolyploidNet is built on PhyloNet but is not part of it."

## Review Focus

1. **Tip labels or species names with spaces, dots, quotes or hyphens** (e.g. `L. alpina`). Users expect it to just work. Internal opaque IDs make this safe. The test is in Task 4 (`test-pipeline.R`, "odd labels").
2. **MrBayes consensus trees carrying support values as node labels.** These must not reach PhyloNet. The test is in Task 3 (`write_phylonet_nexus` strips node labels).
3. **A polyploid with 0 alleles at some locus.** That locus should be skipped for that polyploid, not crash the run. Test in Task 4.
4. **Several polyploid accessions in one run** (as in `Input_Mainz.txt`, which has 4). Each must be pruned from the others' runs and all must appear together in the final tree. Test in Task 4 (two-polyploid synthetic case) and Task 6 (real data).
5. **Java missing or jar path wrong.** This must give a plain message naming the problem, not a `system2` status code. Test in Task 3.

---

### Task 0: Environment and package skeleton

**Files:**
- Create: `DESCRIPTION`, `NAMESPACE` (roxygen-managed), `LICENSE`, `.Rbuildignore`, `.gitignore`, `R/PolyploidNet-package.R`, `tests/testthat.R`, `tests/testthat/helper-phylonet.R`, `tests/testthat/test-skeleton.R`
- Create (copied from the Dryad archive `mee312694-sup-0003-datas1.zip`):
  - `inst/extdata/example.txt` and `inst/extdata/Input_Mainz.txt`;
  - `inst/matlab/*.m` and `inst/matlab/README.docx`;
  - `tests/testthat/fixtures/pn350/{T_step1,T_step2,final_run_step3}.{nex,txt}`.
- Create: `tests/testthat/fixtures/pn382/{T_step1,T_step2,final_run_step3}.txt`. Make these by running PhyloNet 3.8.2 on the shipped `.nex` files with stdout only.

- [ ] **Step 1:** Install the toolchain: `apt-get install -y r-base-core r-cran-ape r-cran-testthat r-cran-roxygen2 r-cran-devtools r-cran-knitr r-cran-rmarkdown`. Check: `Rscript -e 'library(ape); library(testthat); packageVersion("ape")'` prints a version.
- [ ] **Step 2:** Write `DESCRIPTION` (fields as in Global Constraints, `Roxygen: list(markdown = TRUE)`, `Config/testthat/edition: 3`). `.Rbuildignore` excludes `^docs$` and `^\.github$`.
- [ ] **Step 3:** Write `tests/testthat/helper-phylonet.R`, defining:
  - `skip_if_no_phylonet()`, which skips unless `Sys.which("java") != ""` and `file.exists(Sys.getenv("PHYLONET_JAR"))`;
  - `fixture(...)`, which is `testthat::test_path("fixtures", ...)`.
- [ ] **Step 4:** Write `test-skeleton.R` with `expect_true(file.exists(system.file("extdata", "example.txt", package = "PolyploidNet")))`.
- [ ] **Step 5:** Run `Rscript -e 'devtools::document(); devtools::test()'`. Expected: 1 pass, 0 fail.
- [ ] **Step 6:** Commit with the message "Package skeleton, example data, MATLAB reference, fixtures".

### Task 1: Combinatorics

**Files:** Create `R/combinatorics.R`, `tests/testthat/test-combinatorics.R`

**Interfaces — Produces:**
- `pair_partitions(alleles, ploidy)`: a list of partitions. Each partition is a list of `ploidy/2` character vectors (pairs, length 0–2). Missing alleles are padded with `NA` and then dropped. Partitions that become identical (as sets of pairs) are removed. Order: recursive. Pair the first slot with each later slot in turn, then recurse on the rest. For 4 slots `a,b,c,d` this gives `{ab,cd},{ac,bd},{ad,bc}`.
- `subgenome_permutations(p)`: a matrix of all permutations of `1:p`, one per row, with the identity first and the rest in lexicographic order.
- `n_step2_combinations(p, n_loci)`: `factorial(p)^(n_loci - 1)`.

- [ ] **Step 1: Write failing tests**

```r
test_that("pair partition counts match the paper (N_apc)", {
  expect_length(pair_partitions(letters[1:4], 4), 3)
  expect_length(pair_partitions(letters[1:6], 6), 15)
  expect_length(pair_partitions(letters[1:8], 8), 105)
})
test_that("missing alleles are padded and deduplicated", {
  expect_length(pair_partitions(c("a","b","c"), 4), 3)
  expect_length(pair_partitions(c("a","b"), 4), 2)   # {ab,-} and {a,b}
  expect_equal(pair_partitions(letters[1:4], 4)[[1]], list(c("a","b"), c("c","d")))
})
test_that("step-2 counts match N_tuples", {
  expect_equal(nrow(subgenome_permutations(3)), 6)
  expect_equal(subgenome_permutations(3)[1, ], 1:3)
  expect_equal(n_step2_combinations(3, 10), 6^9)
})
test_that("odd ploidy is rejected", {
  expect_error(pair_partitions(letters[1:3], 3), "even")
})
```

- [ ] **Step 2:** Run `Rscript -e 'devtools::test(filter="combinatorics")'`. Expected: FAIL ("could not find function").
- [ ] **Step 3:** Implement the three functions in `R/combinatorics.R`.
- [ ] **Step 4:** Run the same command. Expected: all pass.
- [ ] **Step 5:** Commit with the message "Allele pair partitions and subgenome permutations".

### Task 2: Gene trees, allele table, legacy input, checks

**Files:** Create `R/trees.R`, `R/allele_table.R`, `R/legacy.R`, `R/check.R`, `R/plot_alleles.R`; tests `test-trees.R`, `test-allele-table.R`, `test-legacy.R`, `test-check.R`

**Interfaces — Produces:**
- `read_gene_trees(x)`: `x` is a named character vector of file paths, a character vector of Newick strings, a `phylo`, or a `multiPhylo`. Returns a `multiPhylo` with `names()` = locus names. Unnamed input gets `g1..gk`. Uses `ape::read.tree`, falling back to `ape::read.nexus` when the file starts with `#NEXUS`.
- `allele_table(locus, allele, accession, species = accession, ploidy = NA_integer_)`: a `data.frame` with class `c("allele_table","data.frame")` and exactly these columns, plus an optional `note`.
- `allele_table_template(trees, accessions = NULL, file = NULL)`:
  - With `accessions`: the longest code that prefixes the label (`startsWith`) wins. No match gives `accession = NA` and `note = "no matching accession"`.
  - Without: accession = label with trailing `_<digits>` groups and `_<locus name>` tokens removed, and `note = "guessed"`.
  - Writes a CSV if `file` is given and returns the table invisibly.
- `read_allele_table(file)`: reads a CSV and returns an `allele_table`.
- `read_matlab_input(file, polyploids)`: `polyploids` is a named integer vector of accession code to ploidy, e.g. `c(T = 4L)`. Returns `list(trees = multiPhylo, alleles = allele_table)`.
  - Diploid rows come from the mapping line (`species = mapping species`, `accession = species`, `ploidy = 2L`).
  - Polyploid rows are unmapped tips whose label starts with a `polyploids` code (longest prefix), with `species = accession`.
  - Unmapped tips matching no code cause an error listing them.
  - Mapping entries absent from every tree are dropped with a single message listing them.
- `check_alleles(trees, alleles, outgroup = NULL)` returns an object of class `allele_check`: `list(ok = logical(1), problems = data.frame(level, message), counts = matrix)`. `counts` is accessions × loci. Levels:
  - `error` (makes `ok` FALSE): tip not in table; table row not in any tree; label assigned to two accessions; ploidy NA, odd or < 2; polyploid count > ploidy; outgroup not a species.
  - `warning`: diploid accession with > 2 alleles at a locus.
  - `note`: polyploid with 0 or 1 alleles at a locus.
  - It has a `print` method.
- `plot_alleles(trees, alleles, locus)`: draws `ape::plot.phylo` with tips coloured by accession (polyploids in distinct colours, diploids grey) and returns `invisible(NULL)`.

- [ ] **Step 1: Write failing tests** (key assertions)

```r
ex <- system.file("extdata", "example.txt", package = "PolyploidNet")
test_that("legacy example is read", {
  x <- read_matlab_input(ex, polyploids = c(T = 4L))
  expect_s3_class(x$trees, "multiPhylo"); expect_length(x$trees, 10)
  expect_equal(nrow(x$alleles), 10 * 12)
  expect_setequal(unique(x$alleles$species), c("A","B","C","O","T"))
  expect_true(all(x$alleles$ploidy[x$alleles$species == "T"] == 4L))
  expect_true(check_alleles(x$trees, x$alleles, outgroup = "O")$ok)
})
test_that("Mainz input: 5 loci, 4 polyploids, typo entries dropped with a message", {
  mz <- system.file("extdata", "Input_Mainz.txt", package = "PolyploidNet")
  expect_message(x <- read_matlab_input(mz, c(LPS119_7 = 4L, LPS150_1 = 4L, LPS168_9 = 6L, LPS189 = 6L)), "not found in any tree")
  expect_true(check_alleles(x$trees, x$alleles, outgroup = "IA2170")$ok)
})
test_that("template uses longest accession prefix", {
  tr <- read_gene_trees(c(L1 = "((LPS168_9_1,LPS168_2),(LPS16_1,X1));"))
  tab <- allele_table_template(tr, accessions = c("LPS16", "LPS168", "LPS168_9"))
  expect_equal(tab$accession[match(c("LPS168_9_1","LPS168_2","LPS16_1"), tab$allele)], c("LPS168_9","LPS168","LPS16"))
  expect_equal(tab$note[tab$allele == "X1"], "no matching accession")
})
test_that("check flags too many polyploid alleles and odd ploidy", {
  tr <- read_gene_trees(c(L1 = "((T1,T2),(T3,(T4,(T5,(A1,A2)))));"))
  tab <- allele_table("L1", c(paste0("T",1:5),"A1","A2"), c(rep("T",5),"A","A"), ploidy = c(rep(4L,5),2L,2L))
  chk <- check_alleles(tr, tab)
  expect_false(chk$ok); expect_match(paste(chk$problems$message, collapse=" "), "more alleles than ploidy")
  tab$ploidy[1:5] <- 3L
  expect_match(paste(check_alleles(tr, tab)$problems$message, collapse=" "), "even")
})
test_that("read_gene_trees names loci and reads NEXUS", { ... })  # NEXUS fixture: tests/testthat/fixtures/pn350/T_step1.nex has 10 trees named g1..g10
```

- [ ] **Step 2:** Run `devtools::test(filter="trees|allele|legacy|check")`. Expected: FAIL.
- [ ] **Step 3:** Implement the functions with the signatures above.
- [ ] **Step 4:** Run the same tests. Expected: all pass.
- [ ] **Step 5:** Commit with the message "Gene tree input, allele table, template helper, legacy reader, checks".

### Task 3: PhyloNet interface

**Files:** Create `R/phylonet.R`, `tests/testthat/test-phylonet.R`

**Interfaces — Produces:**
- `set_phylonet(path)`: checks that the file exists and sets the option. Returns the normalised path invisibly.
- `phylonet_jar(jar = NULL)`: resolves the path (order as in Global Constraints). Errors: "PhyloNet jar not found. Download it from https://phylogenomics.rice.edu/html/phylonet.html and call set_phylonet('<path>')." and "Java not found on PATH; install Java (>= 8)."
- `phylonet_version(jar)`: "3.8.2", "3.5.0" or "unknown", from the MD5. Warns once per session for "unknown".
- `phylonet_command(tree_names, mapping, branch_lengths)`: returns the string `Infer_ST_MDC(g1,g2) -a <A:a1,a2;B:b1>;`, or `Infer_ST_MDC_Time(...)` when `branch_lengths` is TRUE. `mapping` is a named list from species to a character vector of alleles; empty species are omitted.
- `write_phylonet_nexus(trees, commands, file, branch_lengths)`: `trees` is a named `multiPhylo` (names are the NEXUS tree names). It writes `#NEXUS`, a `BEGIN TREES;` block with `Tree <name> = <newick>`, then a `BEGIN PHYLONET;` block with one command per line. Node labels are always removed. Branch lengths are removed unless `branch_lengths` is TRUE.
- `run_phylonet(nexus_file, jar)`: runs `system2("java", c("-jar", jar, nexus_file), stdout = TRUE, stderr = <tempfile>)`. On non-zero status it errors with the first 20 stderr lines. Returns the stdout character vector.
- `parse_phylonet_output(lines, n_expected)`: returns a `data.frame(command, tree, extra_lineages)`, with `extra_lineages` numeric.
  - Blocks start at lines matching `^Infer_ST_MDC(_Time)? \(`.
  - The tree is the next line starting with `(`. For `_Time` the score is on the tree line, so the trailing `; N extra lineages in total` is cut off the tree string.
  - The score regex is `extra lineages:\s*([0-9.]+)|([0-9.]+) extra lineages in total`, which accepts both `33` and `33.0`.
  - Error if the number of blocks differs from `n_expected`, or a block lacks a tree or a score.

- [ ] **Step 1: Write failing tests**

```r
test_that("parser reads 3.5.0 and 3.8.2 outputs identically", {
  a <- parse_phylonet_output(readLines(fixture("pn350","T_step2.txt")), 512)
  b <- parse_phylonet_output(readLines(fixture("pn382","T_step2.txt")), 512)
  expect_equal(a$extra_lineages, b$extra_lineages)
  expect_equal(min(a$extra_lineages), 33); expect_equal(sum(a$extra_lineages == 33), 2)
})
test_that("parser ignores stray lines and reads the _Time form", {
  x <- c("Picked up JAVA_TOOL_OPTIONS: x", "", "Infer_ST_MDC_Time (g1) -a <A:a1>",
         "(O:0,(A:1,B:1):2):0; 8 extra lineages in total")
  r <- parse_phylonet_output(x, 1)
  expect_equal(r$extra_lineages, 8); expect_equal(r$tree, "(O:0,(A:1,B:1):2):0;")
})
test_that("parser errors on a count mismatch", {
  expect_error(parse_phylonet_output(readLines(fixture("pn350","T_step1.txt")), 31), "expected 31")
})
test_that("nexus writer strips node labels and branch lengths", {
  tr <- ape::read.tree(text = "((A1:1,A2:1)0.95:1,B1:2);"); trs <- c(g1 = tr)
  f <- tempfile(); write_phylonet_nexus(trs, "Infer_ST_MDC(g1) -a <A:A1,A2;B:B1>;", f, FALSE)
  txt <- readLines(f); expect_true(any(grepl("Tree g1 = ((A1,A2),B1);", txt, fixed = TRUE)))
})
test_that("missing jar gives a plain message", {
  withr_opt <- options(PolyploidNet.phylonet = NULL); on.exit(options(withr_opt))
  expect_error(phylonet_jar("/nonexistent.jar"), "PhyloNet jar not found")
})
test_that("live run reproduces the shipped final score", {
  skip_if_no_phylonet()
  out <- run_phylonet(fixture("pn350","final_run_step3.nex"), phylonet_jar(Sys.getenv("PHYLONET_JAR")))
  expect_equal(parse_phylonet_output(out, 1)$extra_lineages, 33)
})
```

- [ ] **Step 2:** Run `devtools::test(filter="phylonet")`. Expected: FAIL.
- [ ] **Step 3:** Implement as specified. Note: no `withr` dependency; use `options()` with `on.exit` as above.
- [ ] **Step 4:** Run `PHYLONET_JAR=<path to 3.8.2 jar> Rscript -e 'devtools::test(filter="phylonet")'`. Expected: all pass, live test included.
- [ ] **Step 5:** Commit with the message "PhyloNet runner and content-based output parser".

### Task 4: The homoeolog assignment pipeline

**Files:** Create `R/ids.R`, `R/pipeline.R`, `tests/testthat/test-pipeline.R`

**Interfaces:**
- Consumes: Tasks 1–3 as declared.
- Produces:
  - `make_ids(alleles)` returns `list(table = alleles + columns allele_id ("a1".."aN") and species_id ("s1".."sM"), pseudo = function(species_id, i) paste0(species_id, "_", i))`. The `back_labels(tree, ids, accession_names)` helper replaces IDs in tip labels with `species` or `"<accession>_<i>"`.
  - `assign_homoeologs(trees, alleles, outgroup, branch_lengths = FALSE, jar = NULL, max_runs = 1e5, workdir = tempfile("polyploidnet_"), keep_files = FALSE)` returns an object of class `polyploid_mdc` (fields below).

The algorithm follows the spec, "Internal pipeline". The decisions it leaves open are fixed here:

1. Run `check_alleles()` first and stop with its printed problems if `!ok`. Polyploids are accessions with `ploidy > 2`, analysed in table order.
2. **Renaming:** relabel tips with `allele_id`. Species and pseudo-diploids use `species_id` names. Tree names in NEXUS files are `g1..gk` (the locus order of `trees`).
3. **Diploid mapping per command:** each diploid species maps to its alleles present in the trees used by that command. A species with none is omitted.
4. **Step 1:** loci where the polyploid has ≥ 2 alleles, in locus order. For each, run `pair_partitions(its alleles, ploidy)` in that order; pair `i` maps to pseudo `i`. One NEXUS file holds all loci's commands; parse it with `n_expected` = total commands. Choose the first minimum per locus. Loci with 0 or 1 alleles: the single allele (if any) is pair 1.
5. **Step 2:** loci are those where the polyploid has ≥ 1 allele. The first such locus is fixed to the identity. Every other locus takes each row of `subgenome_permutations(p)`. Order: lexicographic over loci (first varying locus slowest), with permutation rows in `subgenome_permutations` order. Check the `max_runs` limit against the summed step-1 and step-2 count before any Java call. Write the commands in chunks of at most 5000 per NEXUS file. The first minimum is chosen. This tie rule reproduces the published choice on `example.txt`.
6. **Final:** one command over all loci on the unpruned trees, with every polyploid's chosen assignment. Root on the outgroup species with `ape::root(tree, outgroup, resolve.root = TRUE)`.

`polyploid_mdc` fields:
- `pairings`: `data.frame(accession, locus, subgenome, alleles)`, where `alleles` is comma-joined user labels;
- `step1`: `data.frame(accession, locus, candidate, mapping, extra_lineages, chosen)`;
- `step2`: `data.frame(accession, candidate, assignment, extra_lineages, chosen)`;
- `ties`: `data.frame(accession, step, locus, n_tied)`, one row per step and locus with `n_tied > 1`;
- `mul_tree`: a `phylo` with user labels;
- `extra_lineages`: numeric(1);
- `settings`: `list(command, branch_lengths, phylonet_version, jar, call)`.

- [ ] **Step 1: Write failing tests**

```r
ex <- read_matlab_input(system.file("extdata","example.txt",package="PolyploidNet"), c(T = 4L))
test_that("example reproduces the published result (PhyloNet live)", {
  skip_if_no_phylonet()
  res <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "O")
  expect_equal(res$extra_lineages, 33)
  expect_equal(nrow(res$step1), 30); expect_equal(nrow(res$step2), 512)
  # published choice from final_run_step3.nex, compared as a set of subgenomes
  # (allele order within a pair and the labels 1/2 are not significant)
  sg <- function(v) paste(sort(unlist(strsplit(v, ","))), collapse = ",")
  got <- sort(tapply(res$pairings$alleles, res$pairings$subgenome, sg))
  pub_T1 <- "T4g1,T3g1,T4g2,T3g2,T4g3,T3g3,T3g4,T4g4,T3g5,T4g5,T2g6,T1g6,T3g7,T4g7,T3g8,T4g8,T3g9,T4g9,T3g10,T4g10"
  all_T <- paste0("T", rep(1:4, 10), "g", rep(1:10, each = 4))
  pub <- sort(c(sg(pub_T1), sg(paste(setdiff(all_T, strsplit(pub_T1, ",")[[1]]), collapse = ","))))
  expect_equal(unname(got), pub)
  expect_equal(res$ties$n_tied[res$ties$step == "step2"], 2)
  expect_true(ape::is.rooted(res$mul_tree)); expect_setequal(res$mul_tree$tip.label, c("A","B","C","O","T_1","T_2"))
})
test_that("max_runs stops before any Java call", {
  expect_error(assign_homoeologs(ex$trees, ex$alleles, "O", jar = "/nonexistent", max_runs = 10), "542 PhyloNet runs")
})
test_that("odd labels survive the round trip", { skip_if_no_phylonet()
  # rename species A -> "L. alpina", allele A1 -> "A 1'x" in both trees and table; run; expect "L. alpina" in mul_tree tips
})
test_that("polyploid absent from one locus is skipped", { skip_if_no_phylonet()
  # drop T*g10 tips from tree 10 and their rows; run; expect 9 loci in res$pairings for T and no error
})
test_that("two polyploids are pruned from each other's runs and both appear", { skip_if_no_phylonet()
  # duplicate T as U (rename T1..T4 -> U1..U4 in a copy of trees 1–3 only, using 3 loci) ; expect tips T_1,T_2,U_1,U_2 in mul_tree
})
```

(`max_runs` count: step 1 is 30 and step 2 is 512, so 542 in total. Check the limit before resolving the jar so the test needs no Java.)

- [ ] **Step 2:** Run `devtools::test(filter="pipeline")` with `PHYLONET_JAR` set. Expected: FAIL.
- [ ] **Step 3:** Implement `R/ids.R` and `R/pipeline.R`.
- [ ] **Step 4:** Run `PHYLONET_JAR=… Rscript -e 'devtools::test()'`. Expected: all pass.
- [ ] **Step 5:** Commit with the message "Homoeolog assignment pipeline reproducing the published example".

### Task 5: Result methods and export

**Files:** Create `R/methods.R`, `tests/testthat/test-methods.R`

**Interfaces — Produces:** `print.polyploid_mdc`, `summary.polyploid_mdc`, `plot.polyploid_mdc(x, ...)` (`ape::plot.phylo` of `mul_tree`, pseudo-diploid tips coloured per accession), and `write_mul_tree(x, file)` (Newick via `ape::write.tree`, returns `file` invisibly).

- [ ] **Step 1:** Write tests on a hand-built `polyploid_mdc` object (no Java needed):
  - `print` output matches `"Extra lineages: 33"`, `"Ties"` and `"T"`;
  - `write_mul_tree` creates a file that `ape::read.tree` reads back with 6 tips;
  - `plot` runs inside `pdf(NULL)` without error.
- [ ] **Step 2:** Run the tests. Expected: FAIL. **Step 3:** Implement. **Step 4:** Run the tests. Expected: pass.
- [ ] **Step 5:** Commit with the message "Print, summary, plot and Newick export for results".

### Task 6: Documentation and real-data check

**Files:** Modify `README.md`; create `vignettes/getting-started.Rmd`, `inst/scripts/leucanthemopsis.R`, `inst/extdata/leucanthemopsis_result.rds`

- [ ] **Step 1:** Write `inst/scripts/leucanthemopsis.R`. It runs `read_matlab_input()` on `Input_Mainz.txt` with `c(LPS119_7 = 4L, LPS150_1 = 4L, LPS168_9 = 6L, LPS189 = 6L)` and `outgroup = "IA2170"`, then saves the result to `inst/extdata/leucanthemopsis_result.rds`. Run it with the 3.8.2 jar. Expected: it finishes, and printing the result shows the MUL tree. Write a short comparison with Fig. 4a in the commit message: where LPS119 and LPS150 sit, whether LPS189 has two different parents, and any ties.
- [ ] **Step 2:** Write the vignette with a full walk-through on `example.txt`: reading, `check_alleles`, `plot_alleles`, `assign_homoeologs`, `plot`, ties, export, and `allele_table_template` on Mainz. Chunks that call PhyloNet use `eval = nzchar(Sys.getenv("PHYLONET_JAR"))`. Otherwise they load the precomputed `.rds`.
- [ ] **Step 3:** Rewrite the README:
  - install (`remotes::install_github("kkonowalik/polyploid_species_networks")`);
  - getting PhyloNet 3.8.2 and calling `set_phylonet()`;
  - a 10-line quick start;
  - "built on PhyloNet but not part of it";
  - how to cite (Oberprieler et al. 2017) and the original MATLAB location (`inst/matlab`).
- [ ] **Step 4:** Run `PHYLONET_JAR=… Rscript -e 'devtools::document(); devtools::check(error_on = "warning")'`. Expected: 0 errors and 0 warnings. A note about the non-standard `docs/` folder is acceptable.
- [ ] **Step 5:** Commit with the message "README, getting-started vignette, Leucanthemopsis run". Push.
