# Coalescent likelihood (src/coal.h) and infer_parents()

DIP <- c("A", "B", "C", "O")

coal_data_for <- function(g, dip = DIP, locus = seq_along(g), weight = rep(1, length(g)), locus_weight = rep(1, length(g))) {
  tr <- lapply(g, coal_tree)
  list(lapply(tr, `[[`, "parent"),
       lapply(tr, function(t) ifelse(startsWith(t$tips, "T"), 0L, match(substr(t$tips, 1, 1), dip)) - 1L),
       as.integer(locus - 1L), as.numeric(weight), as.numeric(locus_weight))
}
species_tree_for <- function(newick, genomes, dip = DIP) {
  t <- phylo_to_coal(ape::read.tree(text = newick), c(dip, paste0("T_", seq_along(genomes))))
  src <- t$tip >= length(dip)
  t$tip[src] <- -2L - (t$tip[src] - length(dip))
  t$genomes <- as.integer(genomes)
  t
}
loglik <- function(g, tree, per = 1, eps = 0, fit = FALSE, ...) {
  control <- c(eps, 1, 0.05, 8, per, 3, 8, 3, 1, 2e6)
  .Call(C_coal_tree, coal_data_for(g, ...), length(DIP), tree, fit, control)
}
ALLO <- "((((A:0.4,T_1:0.4):0.5,(B:0.6,T_2:0.6):0.3):0.7,C:1.6):1.2,O:2.8);"

test_that("the probability of a gene tree of two species is the known formula", {
  # two alleles of A, one of B: probability that A's alleles coalesce first
  g <- list(ape::read.tree(text = "((A_1,A_2),B_1);"), ape::read.tree(text = "((A_1,B_1),A_2);"))
  t <- phylo_to_coal(ape::read.tree(text = "(A:0.7,B:0.7);"), DIP)
  l <- loglik(g, t)$fit$locus
  expect_equal(exp(l), c(1 - 2 / 3 * exp(-0.7), exp(-0.7) / 3))
})

test_that("the probabilities of all gene trees add up to 1", {
  skip_if_not_installed("phangorn")
  all <- phangorn::allTrees(5, rooted = TRUE, tip.label = c("A_1", "T_x", "T_y", "B_1", "O_1"))
  for (genomes in list(c(1, 1), c(2, 1))) for (per in 1:2) {
    l <- loglik(all, species_tree_for(ALLO, genomes), per)$fit$locus
    expect_equal(sum(exp(l)), 1)
  }
})

test_that("the probability is the sum over the assignments of the alleles", {
  # one sequence per genome: alleles x and y come from T_1 and T_2 or the reverse
  g <- simulate_gene_trees(ape::read.tree(text = ALLO), 6, c(A = 2, B = 1, C = 1, O = 1, T_1 = 1, T_2 = 1))
  both <- loglik(g, species_tree_for(ALLO, c(1, 1)))$fit$locus
  # the same with known origins: T_1 and T_2 as if they were diploid species
  dip <- c(DIP, "X", "Y")
  known <- function(swap) {
    h <- lapply(unclass(g), function(t) { t$tip.label <- sub("T_1", if (swap) "Y" else "X", sub("T_2", if (swap) "X" else "Y", t$tip.label)); t })
    t <- phylo_to_coal(ape::read.tree(text = gsub("T_2", "Y", gsub("T_1", "X", ALLO))), dip)
    .Call(C_coal_tree, coal_data_for(h, dip), 6L, t, FALSE, c(0, 1, 0.05, 8, 1, 3, 8, 3, 1, 2e6))$fit$locus
  }
  expect_equal(exp(both), (exp(known(FALSE)) + exp(known(TRUE))) / 2)
})

test_that("a polytomy has the probability of all its resolutions", {
  skip_if_not_installed("phangorn")
  tips <- c("A_1", "B_1", "T_x", "T_y")
  full <- lapply(phangorn::allTrees(4, rooted = TRUE, tip.label = tips), function(t) {
    ape::read.tree(text = paste0("(O_1,", sub(";", "", ape::write.tree(t)), ");"))
  })
  star <- list(ape::read.tree(text = "(O_1,(A_1,B_1,T_x,T_y));"))
  t <- species_tree_for(ALLO, c(1, 1))
  a <- loglik(star, t); b <- loglik(full, t)
  expect_equal(exp(a$fit$locus), sum(exp(b$fit$locus)))
  # several trees of one locus: the weighted mean
  s <- loglik(full[1:3], t, locus = c(1, 1, 1), weight = c(0.2, 0.3, 0.5))
  expect_equal(exp(s$fit$loglik), sum(exp(b$fit$locus[1:3]) * c(0.2, 0.3, 0.5)))
  expect_equal(sum(s$share), 1)
  expect_equal(loglik(full[1:2], t, locus_weight = c(1, 0.5))$fit$loglik, sum(b$fit$locus[1:2] * c(1, 0.5)))
})

test_that("simulated gene trees are as frequent as the likelihood says", {
  t <- species_tree_for(ALLO, c(2, 1))
  set.seed(1)
  n <- 4000L
  s <- .Call(C_coal_simulate, t, 1L, matrix(c(1L, 1L, 0L, 1L, 2L, 0L), n, 6, byrow = TRUE))
  key <- function(p, g) {
    topology_key(list(parent = p, tips = as.character(seq_along(g))), stats::setNames(ifelse(g < 0, "T", g), seq_along(g)))
  }
  k <- mapply(key, s$parent, s$group)
  first <- which(!duplicated(k))
  one <- list(s$parent[first], s$group[first], seq_along(first) - 1L, rep(1, length(first)), rep(1, length(first)))
  p <- exp(.Call(C_coal_tree, one, 4L, t, FALSE, c(0, 1, 0.05, 8, 1, 3, 8, 3, 1, 2e6))$fit$locus)
  # number of labelled trees of this shape: the two alleles of T can change places
  twins <- vapply(first, function(i) { q <- s$parent[[i]][s$group[[i]] < 0]; if (q[1] == q[2]) 1 else 2 }, 1)
  expect_equal(sum(p * twins), 1, tolerance = 0.01)
  f <- as.numeric(table(factor(k, k[first])))
  expect_gt(stats::chisq.test(f[p * twins > 0.002], p = (p * twins)[p * twins > 0.002], rescale.p = TRUE)$p.value, 0.001)
})

test_that("leaving out improbable states changes nothing that matters", {
  set.seed(5)
  g <- simulate_gene_trees(ape::read.tree(text = ALLO), 8, 2)
  t <- species_tree_for(ALLO, c(1, 1))
  expect_equal(loglik(g, t, 2, eps = 1e-5)$fit$loglik, loglik(g, t, 2)$fit$loglik, tolerance = 1e-3)
})

test_that("fitting the branch lengths finds a maximum", {
  set.seed(6)
  g <- simulate_gene_trees(ape::read.tree(text = ALLO), 10, 2)
  t <- species_tree_for(ALLO, c(1, 1))
  f <- loglik(g, t, 2, fit = TRUE)$fit
  # (the nodes of the fitted tree are in another order)
  score <- function(len) { x <- f[1:5]; x$length <- len; free <- !is.na(f$length); loglik(g, x, 2)$fit$loglik - 0.05 * sum(len[free]) }
  len <- ifelse(is.na(f$length), 1, f$length)
  expect_equal(score(len), f$score, tolerance = 1e-5)
  expect_gt(f$score, loglik(g, t, 2)$fit$loglik - 0.05 * sum(t$length[t$tip != 3L]) - 1e-6)
  for (i in which(!is.na(f$length) & f$length > 0.05 & f$length < 7.9)) for (d in c(-0.04, 0.04)) {
    expect_lte(score(replace(len, i, len[i] + d)), f$score + 1e-3)
  }
})

test_that("the origin of the alleles adds up and is right for clear cases", {
  g <- list(ape::read.tree(text = "(O_1,(C_1,((A_1,T_x),(B_1,(T_y,T_z)))));"))
  a <- loglik(g, species_tree_for("((((A:1,T_1:1):3,(B:1,T_2:1):3):1,C:5):1,O:6);", c(1, 2)))
  p <- a$posterior[[1]]
  expect_equal(rowSums(p), rep(1, 3))
  expect_equal(max.col(p), c(1, 2, 2))
  expect_equal(colSums(p), c(1, 2))                       # one sequence per genome
})

test_that("impossible trees are refused, not calculated", {
  g <- list(ape::read.tree(text = "(O_1,(C_1,(A_1,B_1)));"))
  single <- species_tree_for("((((A:1,B:1):1),C:2):1,O:3);", integer())
  expect_error(loglik(g, single), "wrong species tree")
  t <- species_tree_for(ALLO, c(1, 1))
  t$tip[t$tip == 0L] <- 1L
  expect_error(loglik(g, t), "wrong species tree")
  d <- coal_data_for(g); d[[2]][[1]][1] <- 9L
  expect_error(.Call(C_coal_tree, d, 4L, species_tree_for(ALLO, c(1, 1)), FALSE, c(0, 1, 0.05, 8, 1, 3, 8, 3, 1, 2e6)), "unknown species")
})

# ---- infer_parents() ----

test_that("the published example has the published parents and allele pairs", {
  ex <- example_data()
  r <- infer_parents(ex$trees, ex$alleles, "O")
  expect_s3_class(r, "parent_inference")
  expect_equal(r$parents$closest_diploids, c("A", "B"))
  expect_equal(r$parents$sets, c(2L, 2L))
  expect_equal(r$models$best, c(FALSE, TRUE))
  expect_equal(sum(r$models$support), 1)
  m <- assign_homoeologs(ex$trees, ex$alleles, "O")
  o <- polyploid_origins(m)
  near <- stats::setNames(o$closest_diploids, sub("T_", "", o$subgenomes))
  mdc <- strsplit(m$pairings$alleles, ",")
  mdc <- data.frame(locus = rep(m$pairings$locus, lengths(mdc)), allele = unlist(mdc), near = rep(near[as.character(m$pairings$subgenome)], lengths(mdc)))
  x <- merge(r$alleles, mdc, by = c("locus", "allele"))
  expect_equal(nrow(x), nrow(r$alleles))
  expect_gte(mean(x$parent == x$near), 0.9)
  expect_equal(polyploid_origins(r$trees$T, "T")$closest_diploids, c("A", "B"))
  expect_true(all(r$alleles$probability > 0.5 - 1e-6 & r$alleles$probability <= 1))
})

test_that("auto- and allotetraploids with close parents are told apart", {
  allo <- simulated_data("(O:6,(((A:0.5,T_1:0.5):0.5,(B:0.5,T_2:0.5):0.5):2,C:3):3);", 20, 4L)
  auto <- simulated_data("(O:6,(((A:0.5,T_1:0.5,T_2:0.5):0.5,B:1):2,C:3):3);", 20, 4L)
  r <- infer_parents(allo$trees, allo$alleles, "O")
  expect_equal(r$parents$closest_diploids, c("A", "B"))
  expect_gt(max(r$models$support), 0.95)
  s <- infer_parents(auto$trees, auto$alleles, "O")
  expect_equal(s$parents$closest_diploids, "A")
  expect_equal(s$parents$sets, 4L)
  expect_equal(s$parents$origin, "auto")
})

test_that("the support of a parent says whether another diploid could be meant", {
  # A and B are hardly different, C and D are
  d <- simulated_data("(O:8,(((A:1,T_1:1):0.05,B:1.05):3,((C:1,T_2:1):3,D:4):0.05):3.95);", 8, 4L)
  r <- infer_parents(d$trees, d$alleles, "O")
  expect_equal(nrow(r$parents), 2L)
  expect_gt(max(r$models$support), 0.99)
  near_c <- r$parents$closest_diploids == "C"
  expect_gt(r$parents$support[near_c], 0.95)
  expect_lt(r$parents$support[!near_c], 0.9)
  expect_gte(r$parents$support[!near_c], 0.4)
})

test_that("the number of genomes from every parent is found", {
  d <- simulated_data("(O:7,(((A:1,T_1:1,T_2:1,T_3:1):1,B:2):2,((C:1,T_4:1):1,D:2):2):3);", 10, 8L, alleles = 1L)
  r <- infer_parents(d$trees, d$alleles, "O")
  expect_equal(r$parents$closest_diploids, c("A", "C"))
  expect_equal(r$parents$sets, c(6L, 2L))
  k <- d$alleles$species == "T"
  truth <- ifelse(grepl("^T_4", r$alleles$allele), "C", "A")
  expect_gte(mean(r$alleles$parent == truth), 0.9)
  expect_equal(nrow(r$alleles), sum(k))
  # one subgenome per parent for the MUL tree
  m <- assign_homoeologs(d$trees, d$alleles, "O", subgenomes = r)
  expect_equal(polyploid_origins(m)$n_subgenomes, c(1L, 1L))
  expect_equal(m$mul_tree, assign_homoeologs(d$trees, d$alleles, "O", subgenomes = c(T = 2))$mul_tree)
  s <- homoeolog_support(d$trees, d$alleles, "O", replicates = 2, subgenomes = r)
  expect_s3_class(s, "homoeolog_support")
})

test_that("triploids are analysed by chromosome sets", {
  d <- simulated_data("(O:7,(((A:1,T_1:1,T_2:1):1,B:2):2,((C:1,T_3:1):1,D:2):2):3);", 10, 3L, alleles = 1L)
  r <- infer_parents(d$trees, d$alleles, "O")
  expect_equal(r$parents$closest_diploids, c("A", "C"))
  expect_equal(r$parents$sets, c(2L, 1L))
})

test_that("sets of trees, collapsed trees and several polyploids can be used", {
  d <- simulated_data("(O:7,(((A:1,T_1:1):1,B:2):2,((C:1,T_2:1):1,D:2):2):3);", 6, 4L)
  one <- infer_parents(d$trees, d$alleles, "O")
  sets <- tree_sets(lapply(unclass(d$trees), function(t) structure(list(t, t), class = "multiPhylo")))
  two <- infer_parents(sets, d$alleles, "O")
  expect_equal(two$models$score, one$models$score, tolerance = 1e-4)
  expect_match(two$notes, "consensus .* several trees: 6", all = FALSE)
  three <- infer_parents(sets, d$alleles, "O", sets = "average")
  expect_equal(three$models$score, one$models$score, tolerance = 1e-4)
  expect_length(three$notes, 0L)
  # different trees at one locus: neither their consensus nor their average is one of them
  mix <- unclass(sets); mix[[1]][[2]] <- d$trees[[2]]; mix <- tree_sets(mix)
  con <- infer_parents(consensus_gene_trees(mix), d$alleles, "O")
  expect_equal(infer_parents(mix, d$alleles, "O")$models$score, con$models$score)
  expect_false(isTRUE(all.equal(infer_parents(mix, d$alleles, "O", sets = "average")$models$score, con$models$score, tolerance = 1e-3)))
  z <- d$trees
  z[] <- lapply(z, function(t) { i <- which(t$edge[, 2] > length(t$tip.label)); t$edge.length[i[length(i)]] <- 0; t })
  r <- infer_parents(z, d$alleles, "O")
  expect_match(r$notes, "internal branches of the gene trees with .* zero length were collapsed", all = FALSE)
  # a second polyploid does not change the result of the first
  a <- as.data.frame(d$alleles)
  more <- d$trees
  more[] <- lapply(more, function(t) ape::bind.tree(t, ape::read.tree(text = "(U1:0.1,U2:0.1);"), where = match("D_a1", t$tip.label), position = 0.1))
  b <- rbind(a, data.frame(locus = rep(names(more), each = 2), allele = c("U1", "U2"), accession = "U", species = "U", ploidy = 4L,
                           a[0, setdiff(names(a), c("locus", "allele", "accession", "species", "ploidy")), drop = FALSE][rep(NA_integer_, 12), , drop = FALSE]))
  r2 <- infer_parents(more, b, "O")
  expect_equal(names(r2$trees), c("T", "U"))
  expect_equal(r2$models$score[r2$models$polyploid == "T"], one$models$score, tolerance = 1e-3)
  expect_equal(r2$parents$closest_diploids[r2$parents$polyploid == "U"], "D")
  expect_equal(infer_parents(more, b, "O", polyploids = "U")$parents$closest_diploids, "D")
})

test_that("incomplete loci can be used", {
  d <- simulated_data("(O:7,(((A:1,T_1:1):1,B:2):2,((C:1,T_2:1):1,D:2):2):3);", 9, 4L)
  g <- d$trees
  drop <- function(t, what) ape::drop.tip(t, grep(what, t$tip.label, value = TRUE))
  g[[1]] <- drop(g[[1]], "^T_"); g[[2]] <- drop(g[[2]], "^O"); g[[3]] <- drop(g[[3]], "^A"); g[[4]] <- drop(g[[4]], "^T_1")
  g[[5]] <- drop(g[[5]], "^[ABC]")
  a <- as.data.frame(d$alleles)
  a <- a[paste(a$locus, a$allele) %in% unlist(lapply(names(g), function(l) paste(l, g[[l]]$tip.label))), ]
  r <- infer_parents(g, a, "O")
  expect_equal(r$parents$closest_diploids, c("A", "C"))
  expect_equal(nrow(r$alleles), sum(a$species == "T"))
  expect_false(names(g)[1] %in% r$alleles$locus)
  expect_error(infer_parents(g[1], a[a$locus == names(g)[1], ], "O"), "polyploid")
})

test_that("many alleles are analysed in parts and pooled accessions share the parents", {
  d <- simulated_data("(O:7,(((A:1,T_1:1):1,B:2):2,((C:1,T_2:1):1,D:2):2):3);", 6, 4L, alleles = c(A = 1, B = 1, C = 1, D = 1, O = 1, T_1 = 4, T_2 = 4))
  a <- as.data.frame(d$alleles)
  second <- grepl("^T.*_a[34]$", a$allele)
  a$accession[a$species == "T"] <- ifelse(second[a$species == "T"], "T2", "T1")
  r <- infer_parents(d$trees, a, "O", pool_accessions = TRUE, max_alleles = 5)
  expect_equal(r$parents$closest_diploids, c("A", "C"))
  expect_match(r$notes, "in 2 parts", all = FALSE)
  expect_equal(nrow(r$alleles), 48L)
  s <- infer_parents(d$trees, a, "O")
  expect_setequal(s$parents$polyploid, c("T1", "T2"))
})

test_that("the bootstrap test separates auto- and allopolyploids", {
  allo <- simulated_data("(O:6,(((A:1,T_1:1):1,(B:1,T_2:1):1):1,C:3):3);", 6, 4L)
  r <- infer_parents(allo$trees, allo$alleles, "O", bootstrap = 19)
  expect_equal(r$models$p_value, c(NA, 0.05))
  auto <- simulated_data("(O:6,(((A:1,T_1:1,T_2:1):1,B:2):1,C:3):3);", 6, 4L)
  s <- infer_parents(auto$trees, auto$alleles, "O", bootstrap = 19)
  expect_gt(s$models$p_value[2], 0.05)
})

test_that("the result does not depend on the seed, the order or the state of the generator", {
  ex <- example_data()
  set.seed(1); before <- .Random.seed
  a <- infer_parents(ex$trees, ex$alleles, "O")
  expect_identical(.Random.seed, before)
  b <- infer_parents(rev(ex$trees), ex$alleles[nrow(ex$alleles):1, ], "O", seed = 5)
  expect_equal(a$models$score, b$models$score, tolerance = 1e-3)
  expect_equal(a$parents$closest_diploids, b$parents$closest_diploids)
})

test_that("print, plot and wrong input", {
  ex <- example_data()
  r <- infer_parents(ex$trees, ex$alleles, "O")
  expect_output(print(r), "2 parents \\(allopolyploid\\), support 0.9")
  r$models$support <- c(0.4, 0.6)
  expect_output(print(r), "not decided: 2 parents .* or 1 parent")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_silent(plot(r)); expect_silent(plot(r, n_parents = 1, main = "x"))
  expect_error(plot(r, n_parents = 3), "from 1 to 2")
  expect_error(plot(r, "X"), "Not a polyploid")
  run <- function(...) infer_parents(ex$trees, ex$alleles, "O", ...)
  expect_error(run(max_parents = 0), "max_parents")
  expect_error(run(sequences = 3), "sequences")
  expect_error(run(sequences = 1), "more than 2 genomes")
  expect_error(run(polyploids = "X"), "Not a polyploid")
  expect_error(run(bootstrap = -1), "bootstrap")
  expect_error(run(max_alleles = 40), "max_alleles")
  u <- ex$trees; u[] <- lapply(u, ape::unroot)
  expect_warning(infer_parents(u, ex$alleles, "O"), "unrooted")
  local({
    real <- coal_control
    local_mocked_bindings(coal_control = function(...) replace(real(...), "max_states", 5))
    expect_error(run(), "T: the gene trees are too large.*max_alleles")
  })
  k <- ex$alleles; k$subgenome <- NA; k$subgenome[k$species == "T"][1] <- "A"
  expect_match(infer_parents(ex$trees, k, "O")$notes, "subgenome", all = FALSE)
})
