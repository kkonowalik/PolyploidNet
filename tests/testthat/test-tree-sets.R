ex <- example_data()
copies <- function(t, n) structure(rep(list(t), n), class = "multiPhylo")

test_that("tree_sets checks its input", {
  s <- tree_sets(list(a = ex$trees[[1]], copies(ex$trees[[2]], 2)))
  expect_s3_class(s, "tree_sets")
  expect_equal(names(s), c("a", "g2"))
  expect_equal(lengths(s), c(a = 1L, g2 = 2L))
  expect_output(print(s), "g2: 2 trees, 12 tips")
  expect_s3_class(s["a"], "tree_sets")
  expect_error(tree_sets(ex$trees), "must be a list")
  expect_error(tree_sets(list(a = ex$trees[1:2])), "same tips \\(tree 2")
  expect_error(tree_sets(list(a = 1)), "not a phylo")
  expect_error(tree_sets(list(a = ex$trees[[1]], a = ex$trees[[1]])), "duplicate")
})

test_that("MrBayes files are read with translate table, burn-in and thinning", {
  f <- tempfile(fileext = ".t"); on.exit(unlink(f))
  tr <- sprintf("   tree gen.%d = [&U] ((1:%.2f,2:0.1):0.1,3:0.2,4:0.3);", 1:20 * 100, 1:20 / 100)
  writeLines(c("#NEXUS", "[ID: 1]", "[Param: tree]", "begin trees;", "   translate", "      1 A_1,", "      2 A_2,",
               "      3 B_1,", "      4 O1;", tr, "end;"), f)
  s <- read_tree_sets(c(x = f), burnin = 0.25, n = Inf)
  expect_length(s$x, 15)
  expect_setequal(s$x[[1]]$tip.label, c("A_1", "A_2", "B_1", "O1"))
  # the first tree after the burn-in is tree 6
  e <- s$x[[1]]; i <- which(e$tip.label == "A_1")
  expect_equal(e$edge.length[e$edge[, 2] == i], 0.06)
  s <- read_tree_sets(list(x = c(f, f)), burnin = 0.5, n = 5)
  expect_length(s$x, 5)
  expect_equal(s, read_tree_sets(list(x = c(f, f)), burnin = 0.5, n = 5))
})

test_that("parsimony trees are read from Newick lists and PAUP files", {
  f <- tempfile(); g <- tempfile(); on.exit(unlink(c(f, g)))
  writeLines(c("((A,B),(C,D));", "((A,C),(B,D));", "((A,D),(B,C));"), f)
  writeLines(c("#NEXUS", "Begin trees;", "\tTranslate", "\t\t1 A,", "\t\t2 B,", "\t\t3 C,", "\t\t4 D", "\t\t;",
               "tree PAUP_1 = [&R] ((1,2),(3,4));", "tree PAUP_2 = [&R] ((1,3),(2,4));", "End;"), g)
  s <- read_tree_sets(c(n = f, p = g), burnin = 0)
  expect_equal(lengths(s), c(n = 3L, p = 2L))
  expect_equal(unname(vapply(unclass(s$n), tree_key, "")[1:2]), unname(vapply(unclass(s$p), tree_key, "")))
  expect_error(read_tree_sets(f), "named by locus")
  expect_error(read_tree_sets(c(a = "nope")), "not found")
  expect_error(read_tree_sets(c(a = f), burnin = 1), "burnin")
})

test_that("root_gene_trees roots every tree of a set", {
  s <- tree_sets(lapply(unclass(ex$trees[1:2]), function(t) copies(ape::unroot(t), 2)))
  r <- suppressMessages(root_gene_trees(s, ex$alleles, "O"))
  expect_s3_class(r, "tree_sets")
  for (l in names(r)) for (t in unclass(r[[l]])) {
    o <- ex$alleles$allele[ex$alleles$locus == l & ex$alleles$species == "O"]
    expect_true(ape::is.rooted(t))
    expect_true(ape::is.monophyletic(t, o))
  }
})

test_that("average: copies of one tree change nothing, and scores are means", {
  one <- assign_homoeologs(ex$trees, ex$alleles, "O")
  r <- assign_homoeologs(tree_sets(lapply(unclass(ex$trees), copies, 3)), ex$alleles, "O")
  expect_equal(r$extra_lineages, one$extra_lineages)
  expect_equal(r$step2$extra_lineages, one$step2$extra_lineages)
  expect_equal(r$pairings, one$pairings)
  # two different trees at one locus: mean of the two scores on the same tree
  tab <- ex$alleles[ex$alleles$locus == "g1", ]
  lab <- c("A", "B", "C", "O", "T")
  set.seed(1)
  t2 <- ex$trees[[1]]; t2$tip.label <- sample(t2$tip.label)
  f <- function(...) {
    x <- list(...)
    engine_score_tree(encode_trees(x, tab$allele, weights = rep(1 / length(x), length(x))),
                      match(tab$accession, lab), lab,
                      ape::read.tree(text = "(O,(C,(T,(A,B))));"))$extra_lineages
  }
  expect_equal(f(ex$trees[[1]], t2), (f(ex$trees[[1]]) + f(t2)) / 2)
})

test_that("best: each locus uses its best tree", {
  # wrong trees (labels shuffled) added to every locus
  set.seed(3)
  s <- tree_sets(lapply(unclass(ex$trees[1:5]), function(t) {
    bad <- lapply(1:3, function(i) { t$tip.label <- sample(t$tip.label); t })
    structure(c(bad[1:2], list(t), bad[3]), class = "multiPhylo")
  }))
  tab <- ex$alleles[ex$alleles$locus %in% names(s), ]
  r <- assign_homoeologs(s, tab, "O", sets = "best")
  clean <- assign_homoeologs(ex$trees[1:5], tab, "O", method = "search")
  expect_equal(r$trees_used$tree, rep(3L, 5))
  expect_equal(r$extra_lineages, clean$extra_lineages)
  expect_error(assign_homoeologs(s, tab, "O", sets = "best", method = "permutation"), "best")
  expect_error(assign_homoeologs(s, tab, "O", engine = "phylonet"), "several trees per locus")
})

test_that("plot_alleles draws the first tree of a set", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_no_error(plot_alleles(tree_sets(list(g1 = copies(ex$trees[[1]], 2))), ex$alleles, "g1"))
})

test_that("a table template can be made from tree sets", {
  s <- tree_sets(list(g1 = copies(ex$trees[[1]], 2), g2 = copies(ex$trees[[2]], 2)))
  acc <- c("A", "B", "C", "O", "T")
  expect_equal(allele_table_template(s, accessions = acc), allele_table_template(ex$trees[1:2], accessions = acc))
})

test_that("sets = \"best\": the result is as good as what the search found", {
  tips <- c("O", "A", "B", "C", "D", "T_1", "T_2")
  a <- sub("_.*", "", tips)
  for (seed in c(140, 141)) {
    set.seed(seed)
    g <- lapply(1:4, function(l) structure(lapply(1:10, function(k) {
      t <- ape::rtree(7, br = NULL); t$tip.label <- sample(tips); t
    }), class = "multiPhylo"))
    names(g) <- paste0("L", 1:4)
    d <- do.call(rbind, lapply(names(g), function(l) allele_table(l, tips, a, a, ifelse(a == "T", 4L, 2L))))
    r <- assign_homoeologs(tree_sets(g), d, "O", sets = "best", starts = 4)
    expect_lte(r$extra_lineages, r$search$best_score[1])
    expect_equal(r$trees_used$locus, names(g))
    expect_true(all(r$trees_used$tree %in% 1:10))
  }
})
