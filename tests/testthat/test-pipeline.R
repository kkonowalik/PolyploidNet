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
  expect_false(any(grepl("U", res$step1$mapping[res$step1$accession == "T"])))
  expect_false(any(grepl("T", res$step1$mapping[res$step1$accession == "U"])))
  ntips <- function(file) {
    tl <- grep("^Tree g", readLines(file), value = TRUE)
    vapply(sub("^Tree g[0-9]+ = ", "", tl),
           function(x) ape::Ntip(ape::read.tree(text = x)), 1L, USE.NAMES = FALSE)
  }
  # 8 diploid tips + 4 tips of the polyploid itself; the other polyploid is pruned
  expect_equal(ntips(file.path(wd, "step1_T.nex")), rep(12L, 3))
  expect_equal(ntips(file.path(wd, "step1_U.nex")), rep(12L, 3))
  expect_equal(ntips(file.path(wd, "step2_T_1.nex")), rep(12L, 3))
  expect_equal(ntips(file.path(wd, "final.nex")), rep(16L, 3))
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
  got1 <- polyploid_keys(file.path(wd, "step1_T.nex"), labels)
  want1 <- polyploid_keys(fixture("pn350", "T_step1.nex"))
  expect_length(got1, 30)
  expect_equal(got1, want1)
  got2 <- polyploid_keys(file.path(wd, "step2_T_1.nex"), labels)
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
  pl <- plan_polyploid("T", "T", id_trees(trees, ctx), ctx)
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
