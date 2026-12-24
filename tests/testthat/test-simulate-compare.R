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
  quick <- function(d, ...) compare_subgenomes(d$trees, d$alleles, "O", starts = 2, iterations = 2, ...)
  without <- function(d, i, tip) {
    d$trees[i] <- lapply(unclass(d$trees)[i], ape::drop.tip, tip = tip)
    d$alleles <- d$alleles[!(d$alleles$locus %in% names(d$trees)[i] & d$alleles$allele %in% tip), ]
    d
  }
  two <- simulated_data("(O:9,((A:1,(T_1:0.5,T_2:0.5):0.5):1,B:2):5);", 8, 4L)
  expect_equal(quick(two)$by_chance, c(NA, 2))
  # three sequences at two loci
  expect_equal(quick(without(two, 1:2, "T_1_a2"))$by_chance, c(NA, 3))
  # one sequence per genome: the copies are arranged anew at every locus
  one <- without(two, 1:8, c("T_1_a2", "T_2_a2"))
  expect_equal(quick(one)$by_chance, c(NA, 8))
  # only loci with at least two alleles of the polyploid count
  expect_equal(quick(without(one, 1, "T_1_a1"))$by_chance, c(NA, 7))
  # fewer subgenomes than genomes
  six <- simulated_data("(O:9,((A:1,(T_1:0.5,T_2:0.5,T_3:0.5):0.5):1,B:2):5);", 9, 6L)
  expect_equal(quick(six)$by_chance, c(NA, 12, 2))
  # two accessions with one sequence per genome are not two sequences per genome
  pooled <- two
  t <- pooled$alleles$species == "T"
  pooled$alleles$accession[t] <- sub(".*_a", "P", pooled$alleles$allele[t])
  expect_equal(quick(pooled, pool_accessions = TRUE)$by_chance, c(NA, 11))
  expect_equal(quick(pooled)$by_chance, c(NA, 8, NA, 8))
  pooled$alleles$ploidy[t] <- 6L
  expect_equal(quick(pooled, pool_accessions = TRUE)$by_chance, c(NA, 14, 11))
})

test_that("by_chance: triploids", {
  tri <- simulated_data("(O:9,((A:1,(T_1:0.5,T_2:0.5):0.5):1,B:2):5);", 8, 3L, alleles = c(O = 2, A = 2, T_1 = 2, T_2 = 1, B = 2))
  expect_equal(compare_subgenomes(tri$trees, tri$alleles, "O", starts = 2, iterations = 2)$by_chance, c(NA, 8))
})

test_that("another parent needs a different closest diploid", {
  allo <- simulated_data("(O:9,((A:1,T_1:1):3,(B:1,T_2:1):3):5);", 8, 4L)
  x <- compare_subgenomes(allo$trees, allo$alleles, "O")
  expect_equal(x$another_parent, c(NA, TRUE))
  expect_output(print(x), "yes")
  # both genomes from A, but separated long before
  old <- simulated_data("(O:19,((A:4,T_1:4):4,T_2:8,B:12):7);", 8, 4L)
  y <- compare_subgenomes(old$trees, old$alleles, "O")
  expect_equal(y$another_parent[2], y$saved[2] > y$by_chance[2] && !grepl("(2x)", y$parents[2], fixed = TRUE))
  same <- simulated_data("(O:19,(((A1:4,T_1:4):4,(A1x:4,T_2:4):4):4,B:12):7);", 8, 4L)
  same$alleles$species <- sub("A1x", "A1", same$alleles$species)
  z <- compare_subgenomes(same$trees, same$alleles, "O")
  expect_false(z$another_parent[2])
  # parts of the result can be printed too
  expect_output(print(x[1:4]), "saved")
  expect_output(print(x[0, ]), "polyploid")
})
