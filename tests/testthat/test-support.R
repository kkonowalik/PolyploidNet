ex <- example_data()

test_that("bootstrap and jackknife results have the right structure", {
  b <- homoeolog_support(ex$trees, ex$alleles, "O", replicates = 10)
  expect_equal(b$type, "bootstrap")
  expect_equal(b$replicates, 10)
  expect_length(b$scores, 10)
  # frequencies add up to 1 for every allele, polyploid and subgenome
  m <- b$membership
  s <- tapply(m$frequency, paste(m$locus, m$allele), sum)
  expect_equal(as.vector(s[!is.na(s)]), rep(1, sum(!is.na(s))))
  expect_equal(sum(m$reference), 40)
  expect_equal(sum(b$origins$frequency), 1)
  expect_equal(as.vector(tapply(b$closest$frequency, b$closest$subgenome, sum)), c(1, 1))
  expect_output(print(b), "Support from 10 replicates \\(bootstrap")
  j <- homoeolog_support(ex$trees, ex$alleles, "O", type = "jackknife")
  expect_equal(j$replicates, 10)
  expect_equal(j$reference$extra_lineages, 33)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_no_error(plot(b)); expect_no_error(plot(b, "consensus")); expect_no_error(plot(b, "alleles"))
  expect_error(plot(b, "alleles", polyploid = "Q"), "no such")
})

test_that("support does not depend on the number of cores or on R's generator", {
  set.seed(5); a <- homoeolog_support(ex$trees, ex$alleles, "O", replicates = 6)
  set.seed(6); b <- homoeolog_support(ex$trees, ex$alleles, "O", replicates = 6, cores = 2)
  expect_equal(a$membership, b$membership)
  expect_equal(a$scores, b$scores)
})

test_that("identical trees per locus give full support, wrong ones lower it", {
  same <- tree_sets(lapply(unclass(ex$trees), function(t) structure(list(t, t), class = "multiPhylo")))
  s <- homoeolog_support(same, ex$alleles, "O", replicates = 5)
  expect_equal(s$type, "trees")
  expect_true(all(s$membership$frequency == 1))
  expect_true(all(s$mul_tree$node.label[-1] == "1.00"))
  expect_equal(s$scores, rep(33, 5))
  set.seed(1)
  mixed <- tree_sets(lapply(unclass(ex$trees), function(t) {
    u <- t; u$tip.label <- sample(u$tip.label)
    structure(list(t, u), class = "multiPhylo")
  }))
  m <- homoeolog_support(mixed, ex$alleles, "O", replicates = 10)
  expect_lt(mean(m$membership$frequency[m$membership$reference]), 1)
  b <- homoeolog_support(mixed, ex$alleles, "O", type = "both", replicates = 4)
  expect_equal(b$type, "both")
})

test_that("subgenome numbers are matched before counting", {
  # replicates whose subgenomes are numbered the other way round
  r <- assign_homoeologs(ex$trees, ex$alleles, "O")
  sw <- r
  sw$pairings$subgenome <- 3L - sw$pairings$subgenome
  sw$mul_tree$tip.label <- chartr("12", "21", sw$mul_tree$tip.label)
  s <- summarise_support(list(r, sw, sw), r, "bootstrap")
  expect_true(all(s$membership$frequency == 1))
  expect_true(all(s$mul_tree$node.label[-1] == "1.00"))
})

test_that("unusable requests are errors", {
  f <- function(...) homoeolog_support(ex$trees, ex$alleles, "O", ...)
  expect_error(f(type = "trees"), "several gene trees")
  expect_error(f(replicates = 1), "replicates")
  expect_error(f(engine = "phylonet"), "built-in engine")
  expect_error(f(nonsense = 1), "nonsense")
  expect_error(homoeolog_support(ex$trees[1:2], ex$alleles[ex$alleles$locus %in% c("g1", "g2"), ], "O"),
               "at least 3 loci")
})
