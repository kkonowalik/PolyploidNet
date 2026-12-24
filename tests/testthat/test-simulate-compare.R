test_that("simulated coalescence times follow the coalescent", {
  set.seed(1)
  # two alleles of one species: exponential with mean 1; three: 1/3 + 1
  st <- ape::read.tree(text = "(A:50,B:50);")
  g <- simulate_gene_trees(st, 1500, alleles = c(A = 2, B = 1))
  h <- vapply(unclass(g), function(t) ape::cophenetic.phylo(t)["A_a1", "A_a2"] / 2, 0)
  expect_lt(abs(mean(h) - 1), 0.1)
  g <- simulate_gene_trees(st, 1500, alleles = c(A = 3, B = 1))
  a <- paste0("A_a", 1:3)
  h <- vapply(unclass(g), function(t) max(ape::cophenetic.phylo(t)[a, a]) / 2, 0)
  expect_lt(abs(mean(h) - 4 / 3), 0.1)
  # three species: P(gene tree = species tree) = 1 - 2/3 exp(-t)
  st <- ape::read.tree(text = "((A:1,B:1):0.5,C:1.5);")
  g <- simulate_gene_trees(st, 2000, alleles = 1)
  same <- vapply(unclass(g), function(t) ape::is.monophyletic(t, c("A_a1", "B_a1")), TRUE)
  expect_lt(abs(mean(same) - (1 - 2 / 3 * exp(-0.5))), 0.04)
  expect_true(ape::is.ultrametric(g[[1]]))
})

test_that("simulate_gene_trees checks its input", {
  st <- ape::read.tree(text = "((A:1,B:1):1,C:2);")
  g <- simulate_gene_trees(st, 2, alleles = c(A = 0, B = 1, C = 2), sep = ".")
  expect_equal(names(g), c("g1", "g2"))
  expect_setequal(g[[1]]$tip.label, c("B.1", "C.1", "C.2"))
  expect_error(simulate_gene_trees(ape::unroot(st), 1), "rooted")
  expect_error(simulate_gene_trees(ape::read.tree(text = "((A,B),C);"), 1), "branch lengths")
  expect_error(simulate_gene_trees(st, 1, alleles = c(A = 1)), "B, C")
})

test_that("compare_subgenomes separates one parent from two", {
  allo <- simulated_data("(O:9,((A:1,T_1:1):3,(B:1,T_2:1):3):5);", 8, 4L)
  x <- compare_subgenomes(allo$trees, allo$alleles, "O")
  expect_equal(x$subgenomes, 1:2)
  expect_gt(x$saved[2], 5)
  auto <- simulated_data("(O:9,((A:1,(T_1:0.5,T_2:0.5):0.5):3,B:4):5);", 8, 4L)
  y <- compare_subgenomes(auto$trees, auto$alleles, "O")
  expect_lte(y$saved[2], 2)
  expect_equal(y$parents[1], "A")
  expect_true(is.na(y$saved[1]))
  expect_output(print(x), "by_chance")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_no_error(plot(x))
  expect_error(compare_subgenomes(allo$trees, allo$alleles, "O", polyploids = "Q"), "Q")
  expect_error(compare_subgenomes(allo$trees, allo$alleles, "O", k = 0), "whole numbers")
  expect_error(compare_subgenomes(allo$trees, allo$alleles, "O", method = "search"), "cannot be used")
})

test_that("impossible numbers of subgenomes are explained", {
  ex <- example_data()
  expect_error(compare_subgenomes(ex$trees, ex$alleles, "O", k = 5), "T has 1 to 4 subgenomes")
})

test_that("compare_subgenomes says how much can be saved by chance", {
  tree <- "(O:9,((A:1,(T_1:0.5,T_2:0.5):0.5):1,B:2):5);"
  two <- simulated_data(tree, 8, 4L)
  expect_equal(compare_subgenomes(two$trees, two$alleles, "O", starts = 2, iterations = 2)$by_chance, c(NA, 2))
  # one sequence per genome: the copies are arranged anew at every locus
  first <- function(t) ape::keep.tip(t, grep("_a1$", t$tip.label))
  one <- two
  one$trees[] <- lapply(two$trees, first)
  one$alleles <- two$alleles[grepl("_a1$", two$alleles$allele), ]
  x <- compare_subgenomes(one$trees, one$alleles, "O", starts = 2, iterations = 2)
  expect_equal(x$by_chance, c(NA, 8))
  # only loci with at least two alleles of the polyploid count
  one$trees[[1]] <- ape::drop.tip(one$trees[[1]], "T_1_a1")
  one$alleles <- one$alleles[!(one$alleles$locus == names(one$trees)[1] & one$alleles$allele == "T_1_a1"), ]
  expect_equal(compare_subgenomes(one$trees, one$alleles, "O", starts = 2, iterations = 2)$by_chance, c(NA, 7))
  # fewer subgenomes than the ploidy allows
  six <- simulated_data("(O:9,((A:1,(T_1:0.5,T_2:0.5,T_3:0.5):0.5):1,B:2):5);", 5, 6L)
  expect_equal(compare_subgenomes(six$trees, six$alleles, "O", starts = 2, iterations = 2)$by_chance, c(NA, 5, 2))
})
