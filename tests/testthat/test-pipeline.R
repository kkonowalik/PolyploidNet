ex <- read_matlab_input(system.file("extdata", "example.txt", package = "PolyploidNet"), c(T = 4L))

test_that("make_ids gives per-row allele IDs and per-species/per-accession IDs", {
  tab <- allele_table(c("g1", "g1", "g1", "g2", "g2"), c("A1", "B1", "T1", "A1", "T1"),
                      c("A", "B", "T", "A", "T"), c("A", "B", "T", "A", "T"), c(2, 2, 4, 2, 4))
  ids <- make_ids(tab)
  expect_equal(ids$table$allele_id, paste0("a", 1:5))
  expect_equal(ids$table$species_id, c("s1", "s2", "s3", "s1", "s3"))
  expect_equal(ids$pseudo("s3", 2), "s3_2")
  tr <- ape::read.tree(text = "((s1,s3_2),(s2,s3_1));")
  expect_setequal(back_labels(tr, ids)$tip.label, c("A", "B", "T_1", "T_2"))
})

test_that("make_ids uses the species column for diploids and the accession for polyploids", {
  tab <- allele_table(c("g1", "g1", "g1"), c("x1", "y1", "p1"),
                      c("acc1", "acc2", "P"), c("L. alpina", "L. alpina", "Pspec"), c(2, 2, 4))
  ids <- make_ids(tab)
  expect_equal(ids$table$species_id, c("s1", "s1", "s2"))
  tr <- ape::read.tree(text = "(s1,(s2_1,s2_2));")
  expect_setequal(back_labels(tr, ids)$tip.label, c("L. alpina", "P_1", "P_2"))
})

test_that("example reproduces the published result (PhyloNet live)", {
  skip_if_no_phylonet()
  res <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "O")
  expect_s3_class(res, "polyploid_mdc")
  expect_equal(res$extra_lineages, 33)
  expect_equal(res$phylonet_extra_lineages, 33)
  # branch lengths are the per-branch extra lineages of the returned tree
  expect_equal(sum(res$mul_tree$edge.length), 33)
  expect_identical(res$notes, character(0))
  expect_equal(nrow(res$step1), 30); expect_equal(nrow(res$step2), 512)
  # published choice from final_run_step3.nex, compared as a set of subgenomes
  # (allele order within a pair and the labels 1/2 are not significant)
  sg <- function(v) paste(sort(unlist(strsplit(v, ","))), collapse = ",")
  got <- sort(as.vector(tapply(res$pairings$alleles, res$pairings$subgenome, sg)))
  pub_T1 <- "T4g1,T3g1,T4g2,T3g2,T4g3,T3g3,T3g4,T4g4,T3g5,T4g5,T2g6,T1g6,T3g7,T4g7,T3g8,T4g8,T3g9,T4g9,T3g10,T4g10"
  all_T <- paste0("T", rep(1:4, 10), "g", rep(1:10, each = 4))
  pub <- sort(c(sg(pub_T1), sg(paste(setdiff(all_T, strsplit(pub_T1, ",")[[1]]), collapse = ","))))
  expect_equal(unname(got), pub)
  expect_equal(res$ties$n_tied[res$ties$step == "step2"], 2)
  expect_true(ape::is.rooted(res$mul_tree))
  expect_setequal(res$mul_tree$tip.label, c("A", "B", "C", "O", "T_1", "T_2"))
  expect_equal(sum(res$step1$chosen), 10)
  expect_equal(sum(res$step2$chosen), 1)
  expect_equal(res$step2$extra_lineages[res$step2$chosen], 33)
  expect_equal(res$settings$command, "Infer_ST_MDC")
  expect_false(res$settings$branch_lengths)
})

test_that("max_runs stops before any Java call", {
  expect_error(assign_homoeologs(ex$trees, ex$alleles, "O", jar = "/nonexistent", max_runs = 10),
               "542 PhyloNet runs")
})

test_that("argument and table problems stop with a plain message", {
  expect_error(assign_homoeologs(ex$trees, ex$alleles, outgroup = "Z", jar = "/nonexistent"),
               "outgroup")
  dip <- ex$alleles[ex$alleles$ploidy == 2, ]
  trees_dip <- ex$trees
  for (i in seq_along(trees_dip)) {
    tr <- trees_dip[[i]]
    trees_dip[[i]] <- ape::drop.tip(tr, grep("^T", tr$tip.label, value = TRUE))
  }
  expect_error(assign_homoeologs(trees_dip, dip, "O", jar = "/nonexistent"), "polyploid")
})

test_that("odd labels survive the round trip", {
  skip_if_no_phylonet()
  trees <- ex$trees
  for (i in seq_along(trees)) {
    tl <- trees[[i]]$tip.label
    tl[tl == "A1"] <- "A 1'x"
    trees[[i]]$tip.label <- tl
  }
  tab <- ex$alleles
  tab$allele[tab$allele == "A1"] <- "A 1'x"
  tab$species[tab$species == "A"] <- "L. alpina"
  res <- assign_homoeologs(trees, tab, outgroup = "O")
  expect_true("L. alpina" %in% res$mul_tree$tip.label)
  expect_setequal(res$mul_tree$tip.label, c("L. alpina", "B", "C", "O", "T_1", "T_2"))
  expect_equal(res$extra_lineages, 33)
  expect_equal(min(res$step2$extra_lineages), 33)
})

test_that("polyploid absent from one locus is skipped", {
  skip_if_no_phylonet()
  trees <- ex$trees
  trees[[10]] <- ape::drop.tip(trees[[10]], grep("^T", trees[[10]]$tip.label, value = TRUE))
  tab <- ex$alleles[!(ex$alleles$locus == "g10" & ex$alleles$accession == "T"), ]
  res <- assign_homoeologs(trees, tab, outgroup = "O")
  expect_equal(length(unique(res$pairings$locus[res$pairings$accession == "T"])), 9)
  expect_false("g10" %in% res$pairings$locus)
  expect_equal(nrow(res$step1), 27)
  expect_equal(nrow(res$step2), 256)
  expect_setequal(res$mul_tree$tip.label, c("A", "B", "C", "O", "T_1", "T_2"))
})

test_that("two polyploids are pruned from each other's runs and both appear", {
  skip_if_no_phylonet()
  lines <- readLines(system.file("extdata", "example.txt", package = "PolyploidNet"), warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  nw <- gsub("T(\\d)g(\\d+)", "(T\\1g\\2,U\\1g\\2)", lines[1:3], perl = TRUE)
  f <- tempfile(fileext = ".txt")
  writeLines(c(nw, lines[length(lines)]), f)
  two <- read_matlab_input(f, c(T = 4L, U = 4L))
  expect_true(all(c("T", "U") %in% two$alleles$accession))
  wd <- tempfile("pn_two_")
  res <- assign_homoeologs(two$trees, two$alleles, outgroup = "O", workdir = wd,
                           keep_files = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  expect_true(all(c("T_1", "T_2", "U_1", "U_2") %in% res$mul_tree$tip.label))
  expect_setequal(unique(res$pairings$accession), c("T", "U"))
  ntips <- function(file) {
    tl <- grep("^Tree g", readLines(file), value = TRUE)
    vapply(sub("^Tree g[0-9]+ = ", "", tl),
           function(x) ape::Ntip(ape::read.tree(text = x)), 1L, USE.NAMES = FALSE)
  }
  # 8 diploid tips + 4 tips of the polyploid itself; the other polyploid is pruned
  expect_equal(ntips(file.path(wd, "step1_1.nex")), rep(12L, 3))
  expect_equal(ntips(file.path(wd, "step1_2.nex")), rep(12L, 3))
  expect_equal(ntips(file.path(wd, "step2_1_1.nex")), rep(12L, 3))
  expect_equal(ntips(file.path(wd, "final.nex")), rep(16L, 3))
  # files are named by polyploid index; the accession is in a comment
  expect_equal(readLines(file.path(wd, "step1_1.nex"))[1:2], c("#NEXUS", "[accession: T]"))
  expect_equal(readLines(file.path(wd, "step1_2.nex"))[2], "[accession: U]")
  expect_equal(readLines(file.path(wd, "step2_2_1.nex"))[2], "[accession: U]")
})

test_that("workdir is removed unless keep_files = TRUE", {
  skip_if_no_phylonet()
  trees <- ex$trees[1:2]
  tab <- ex$alleles[ex$alleles$locus %in% c("g1", "g2"), ]
  wd <- tempfile("pn_wd_")
  res <- assign_homoeologs(trees, tab, outgroup = "O", workdir = wd)
  expect_false(dir.exists(wd))
  expect_equal(nrow(res$step2), 2)
})

# Pseudo-diploid part of each PhyloNet command in a NEXUS file, in file order,
# as "T_1:<sorted alleles>|T_2:<sorted alleles>" (diploid part ignored).
# `labels` maps internal IDs to user labels (identity for MATLAB files).
polyploid_keys <- function(file, labels = NULL, pseudo = "^T_[0-9]+$") {
  lab <- function(x) if (is.null(labels)) x else unname(labels[x])
  cmds <- grep("^Infer_ST_MDC", readLines(file, warn = FALSE), value = TRUE)
  vapply(cmds, function(cmd) {
    m <- sub(">;$", "", sub("^.*-a <", "", cmd))
    segs <- strsplit(strsplit(m, ";", fixed = TRUE)[[1]], ":", fixed = TRUE)
    nm <- lab(vapply(segs, `[`, "", 1L))
    al <- lapply(segs, function(s) sort(lab(strsplit(s[2], ",", fixed = TRUE)[[1]])))
    keep <- grepl(pseudo, nm)
    o <- order(nm[keep])
    paste0(nm[keep][o], ":", vapply(al[keep][o], paste, "", collapse = ","), collapse = "|")
  }, "", USE.NAMES = FALSE)
}

test_that("step-1 and step-2 commands come in the MATLAB order (golden, PhyloNet live)", {
  skip_if_no_phylonet()
  wd <- tempfile("pn_golden_")
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  res <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "O", workdir = wd,
                           keep_files = TRUE)
  labels <- make_ids(ex$alleles)$labels
  got1 <- polyploid_keys(file.path(wd, "step1_1.nex"), labels)
  want1 <- polyploid_keys(fixture("pn350", "T_step1.nex"))
  expect_length(got1, 30)
  expect_equal(got1, want1)
  got2 <- polyploid_keys(file.path(wd, "step2_1_1.nex"), labels)
  want2 <- polyploid_keys(fixture("pn350", "T_step2.nex"))
  expect_length(got2, 512)
  expect_equal(got2, want2)
  # the step-1 table follows the same order
  expect_equal(res$step1$mapping[res$step1$locus == "g1"],
               c("T_1:T4g1,T1g1;T_2:T3g1,T2g1", "T_1:T4g1,T2g1;T_2:T3g1,T1g1",
                 "T_1:T4g1,T3g1;T_2:T1g1,T2g1"))
})

test_that("step 2 puts loci with one allele after loci with two or more (MATLAB order)", {
  trees <- ex$trees
  drop <- c("T2g2", "T3g2", "T4g2")
  trees[[2]] <- ape::drop.tip(trees[[2]], drop)
  tab <- ex$alleles[!(ex$alleles$locus == "g2" & ex$alleles$allele %in% drop), ]
  ids <- make_ids(tab)
  ctx <- list(tab = ids$table, ids = ids, loci = names(trees),
              tnames = paste0("g", seq_along(trees)))
  pl <- plan_polyploid("T", 1L, id_trees(trees, ctx), ctx)
  expect_equal(pl$s1_loci, c(1L, 3:10))
  expect_equal(pl$s2_loci, c(1L, 3:10, 2L))
})

test_that("a non-monophyletic outgroup warns and roots on its first species (PhyloNet live)", {
  skip_if_no_phylonet()
  expect_warning(res <- assign_homoeologs(ex$trees, ex$alleles, outgroup = c("O", "A")),
                 "not monophyletic.*rooted on O instead")
  expect_s3_class(res, "polyploid_mdc")
  expect_true(ape::is.rooted(res$mul_tree))
  expect_true(ape::is.monophyletic(res$mul_tree, "O"))
  expect_equal(res$extra_lineages, 33)
})

test_that("rooting falls back to PhyloNet's rooting when the outgroup cannot be used", {
  tr <- ape::read.tree(text = "((A,B),(C,D));")
  expect_warning(out <- root_mul_tree(tr, c("A", "C")), "rooted on A instead")
  expect_true(ape::is.monophyletic(out, "A"))
  expect_warning(out <- root_mul_tree(tr, c("X", "Y")), "keeps PhyloNet's rooting")
  expect_identical(out, tr)
  expect_warning(out <- root_mul_tree(tr, "X"), "keeps PhyloNet's rooting")
  expect_identical(out, tr)
  expect_no_warning(out <- root_mul_tree(tr, c("A", "B")))
  expect_true(ape::is.monophyletic(out, c("A", "B")))
})

# The example's T as a hexaploid on the first `n` loci, with `drop` removed.
hexaploid_example <- function(n = 2L, drop = c("T2g2", "T3g2", "T4g2")) {
  trees <- ex$trees[seq_len(n)]
  for (i in seq_along(trees)) {
    d <- intersect(trees[[i]]$tip.label, drop)
    if (length(d)) trees[[i]] <- ape::drop.tip(trees[[i]], d)
  }
  tab <- ex$alleles[ex$alleles$locus %in% names(trees) & !ex$alleles$allele %in% drop, ]
  tab$ploidy[tab$accession == "T"] <- 6L
  list(trees = trees, alleles = tab)
}

plan_for <- function(trees, tab, acc = "T") {
  ids <- make_ids(tab)
  ctx <- list(tab = ids$table, ids = ids, loci = names(trees),
              tnames = paste0("g", seq_along(trees)))
  plan_polyploid(acc, 1L, id_trees(trees, ctx), ctx)
}

test_that("the step-2 run count counts distinct assignments only", {
  hx <- hexaploid_example(10L, drop = c("T2g2", "T3g2", "T4g2", "T3g3", "T4g3"))
  pl <- plan_for(hx$trees, hx$alleles)
  # g2 has one allele (3 distinct of 6); g3 has two (up to 6); the rest 6 each
  expect_equal(pl$n_step2, 6^8 * 3)
  expect_equal(pl$n_step1, sum(lengths(pl$parts[pl$s1_loci])))
  # tetraploids are unchanged
  expect_equal(plan_for(ex$trees, ex$alleles)$n_step2, 2^9)
})

test_that("step 2 keeps one candidate per distinct assignment (PhyloNet live)", {
  skip_if_no_phylonet()
  hx <- hexaploid_example()
  wd <- tempfile("pn_hex_")
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  res <- assign_homoeologs(hx$trees, hx$alleles, outgroup = "O", workdir = wd,
                           keep_files = TRUE)
  expect_equal(nrow(res$step2), 3)
  expect_equal(res$step2$assignment, c("g2=123", "g2=213", "g2=231"))
  cmds <- grep("^Infer_ST_MDC", readLines(file.path(wd, "step2_1_1.nex")), value = TRUE)
  expect_length(unique(cmds), 3)
  expect_true(all(res$ties$n_tied <= 3))
})

test_that("run counts are formatted without Inf", {
  expect_equal(format_run_count(542), "542")
  expect_equal(format_run_count(1234567), "1,234,567")
  expect_match(format_run_count(6^30), "e\\+23$")
  expect_equal(format_run_count(Inf), "more than 10^15")
})

test_that("branch_lengths = TRUE stops before Java when trees lack lengths", {
  expect_error(assign_homoeologs(ex$trees, ex$alleles, "O", branch_lengths = TRUE,
                                 jar = "/nonexistent"),
               "no branch lengths: g1, g2")
})

test_that("Infer_ST_MDC_Time runs on trees with unit branch lengths (PhyloNet live)", {
  skip_if_no_phylonet()
  trees <- ex$trees[1:3]
  for (i in seq_along(trees)) trees[[i]] <- ape::compute.brlen(trees[[i]], 1)
  tab <- ex$alleles[ex$alleles$locus %in% names(trees), ]
  res <- assign_homoeologs(trees, tab, outgroup = "O", branch_lengths = TRUE)
  expect_equal(res$settings$command, "Infer_ST_MDC_Time")
  expect_true(res$settings$branch_lengths)
  expect_equal(nrow(res$step2), 4)
  expect_setequal(res$mul_tree$tip.label, c("A", "B", "C", "O", "T_1", "T_2"))
  expect_true(ape::is.rooted(res$mul_tree))
  # DeepCoalCount_tree cannot score the time-based criterion: PhyloNet's score is kept
  expect_equal(res$extra_lineages, res$phylonet_extra_lineages)
  expect_equal(res$extra_lineages, min(res$step2$extra_lineages))
  expect_match(res$notes, "Infer_ST_MDC_Time", all = FALSE)
})

test_that("extra_lineages is the score of the returned (rerooted) tree (PhyloNet live)", {
  skip_if_no_phylonet()
  res <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "C")
  expect_equal(res$phylonet_extra_lineages, 33)
  expect_true(ape::is.monophyletic(res$mul_tree, "C"))
  expect_gt(res$extra_lineages, 33)
  expect_equal(sum(res$mul_tree$edge.length), res$extra_lineages)
  expect_output(print(res), paste0("Extra lineages: ", res$extra_lineages,
                                   " \\(PhyloNet's own rooting: 33\\)"))
})

test_that("a failed rescore warns and keeps PhyloNet's score (PhyloNet live)", {
  skip_if_no_phylonet()
  local_mocked_bindings(parse_deepcoal_output = function(...) stop("boom"))
  tab <- ex$alleles[ex$alleles$locus %in% c("g1", "g2"), ]
  expect_warning(res <- assign_homoeologs(ex$trees[1:2], tab, outgroup = "C"),
                 "could not be rescored.*boom")
  expect_equal(res$extra_lineages, res$phylonet_extra_lineages)
  expect_true(ape::is.monophyletic(res$mul_tree, "C"))
})

test_that("keep_files = FALSE in an existing workdir removes only the run's files", {
  skip_if_no_phylonet()
  wd <- tempfile("pn_keep_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  writeLines("mine", file.path(wd, "notes.txt"))
  tab <- ex$alleles[ex$alleles$locus %in% c("g1", "g2"), ]
  res <- assign_homoeologs(ex$trees[1:2], tab, outgroup = "O", workdir = wd)
  expect_true(dir.exists(wd))
  expect_equal(list.files(wd), "notes.txt")
  expect_equal(readLines(file.path(wd, "notes.txt")), "mine")
})

test_that("a polyploid with a single locus gets one step-2 candidate (PhyloNet live)", {
  skip_if_no_phylonet()
  trees <- ex$trees[1:3]
  for (i in 2:3) {
    trees[[i]] <- ape::drop.tip(trees[[i]], grep("^T", trees[[i]]$tip.label, value = TRUE))
  }
  tab <- ex$alleles[ex$alleles$locus %in% names(trees) &
                      (ex$alleles$locus == "g1" | ex$alleles$accession != "T"), ]
  res <- assign_homoeologs(trees, tab, outgroup = "O")
  expect_equal(nrow(res$step1), 3)
  expect_equal(nrow(res$step2), 1)
  expect_equal(res$step2$assignment, "")
  expect_true(res$step2$chosen)
  expect_equal(unique(res$pairings$locus), "g1")
  expect_setequal(res$mul_tree$tip.label, c("A", "B", "C", "O", "T_1", "T_2"))
})

# Example g1-g2 plus a locus g3 with three alleles of a second tetraploid U
# and one allele of T: pruning U leaves T a single tip at g3.
pruning_example <- function() {
  trees <- structure(list(g1 = ex$trees[[1]], g2 = ex$trees[[2]],
                          g3 = ape::read.tree(text = "((U1g3,U2g3),(T1g3,U3g3));")),
                     class = "multiPhylo")
  tab <- ex$alleles[ex$alleles$locus %in% c("g1", "g2"), ]
  extra <- allele_table(rep("g3", 4), c("U1g3", "U2g3", "U3g3", "T1g3"),
                        c("U", "U", "U", "T"), c("U", "U", "U", "T"), 4L)
  list(trees = trees, alleles = rbind(tab, extra))
}

test_that("a locus left with fewer than 2 tips after pruning is dropped with a note", {
  pe <- pruning_example()
  pl <- plan_for(pe$trees, pe$alleles, "T")
  expect_equal(pl$s1_loci, 1:2)
  expect_equal(pl$s2_loci, 1:2)
  expect_equal(names(pl$pruned), c("g1", "g2"))
  expect_match(pl$notes, "T: locus g3")
  pu <- plan_for(pe$trees, pe$alleles, "U")
  expect_equal(pu$s2_loci, 3L)
  expect_identical(pu$notes, character(0))
})

test_that("pruning to fewer than 2 tips does not stop the analysis (PhyloNet live)", {
  skip_if_no_phylonet()
  pe <- pruning_example()
  res <- assign_homoeologs(pe$trees, pe$alleles, outgroup = "O")
  expect_match(res$notes, "T: locus g3", all = FALSE)
  expect_false("g3" %in% res$step1$locus[res$step1$accession == "T"])
  expect_true(all(c("T_1", "T_2", "U_1", "U_2") %in% res$mul_tree$tip.label))
  # T's lone g3 allele goes to subgenome 1 untested
  expect_equal(res$pairings$alleles[res$pairings$accession == "T" & res$pairings$locus == "g3"],
               "T1g3")
  expect_output(print(res), "Notes:")
})
