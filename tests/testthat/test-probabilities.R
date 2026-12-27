# Sampler of species trees (src/coal_mcmc.cpp) and parent_probabilities()

mcmc_species <- function(kind, genomes, ploidy) list(as.integer(kind), as.integer(genomes), as.integer(ploidy), rep(1L, length(kind)))
# outgroup 0, then a ladder of all others
mcmc_start <- function(n) {
  k <- seq_len(n - 1L)
  l <- r <- tip <- integer()
  last <- NA
  for (i in k) {
    l <- c(l, -1L); r <- c(r, -1L); tip <- c(tip, i)
    if (i > 1L) { l <- c(l, last); r <- c(r, length(l) - 2L); tip <- c(tip, -1L) }
    last <- length(l) - 1L
  }
  l <- c(l, -1L, last); r <- c(r, -1L, length(l) - 2L); tip <- c(tip, 0L, -1L)
  list(as.integer(l), as.integer(r), as.integer(tip), rep(1, length(l)))
}
mcmc_control <- function(cycles, prior, hybrid = 0.3, block = 5, every = 1, eps = 1e-6) {
  c(0, eps, 2e6, 8, hybrid, prior, cycles, every, 8, 10, 0, block)
}
# simulated gene trees and their allele table; polyploids: named ploidies
probability_data <- function(newick, polyploids, loci, alleles = 1L, more = 2L) {
  sp <- ape::read.tree(text = newick)
  name <- sub("_.*", "", sp$tip.label)
  n <- stats::setNames(ifelse(name %in% names(polyploids), alleles, more), sp$tip.label)
  g <- simulate_gene_trees(sp, loci, n)
  tab <- do.call(rbind, lapply(names(g), function(l) {
    tips <- g[[l]]$tip.label
    s <- sub("_.*", "", tips)
    data.frame(locus = l, allele = tips, species = s, accession = s, ploidy = as.integer(ifelse(s %in% names(polyploids), polyploids[s], 2L)))
  }))
  list(trees = g, alleles = tab)
}

test_that("without data, the sampler visits all trees equally often", {
  set.seed(1)
  n <- 30000
  x <- .Call(C_coal_mcmc, list(), mcmc_species(c(0, 0, 0, 0, 1), c(1, 1, 1, 1, 2), c(2, 2, 2, 2, 4)), mcmc_start(5L), mcmc_control(n, 1))
  k <- tabulate(x$sample, n)
  expect_equal(mean(k == 1), 0.5, tolerance = 0.03)
  # one lineage: 15 trees of the ingroup, whatever the number of the lineage
  shape <- vapply(gsub(":[0-9.e+-]+", "", x$tree[k == 1]), function(s) {
    t <- ape::read.tree(text = s)
    t$tip.label[t$tip.label == "5"] <- "4"
    paste(sort(vapply(ape::prop.part(t), function(i) paste(sort(t$tip.label[i]), collapse = ""), "")), collapse = " ")
  }, "")
  expect_length(unique(shape), 15L)
  expect_true(all(abs(table(shape) / length(shape) * 15 - 1) < 0.2))
  # branch lengths: exponential with mean 1
  len <- as.numeric(sub(":", "", unlist(regmatches(x$tree, gregexpr(":[0-9.e+-]+", x$tree)))))
  expect_equal(mean(len), 1, tolerance = 0.03)
  expect_equal(stats::median(len), log(2), tolerance = 0.04)
})

test_that("without data, hybrids and the numbers of genomes follow the prior", {
  set.seed(2)
  n <- 30000
  x <- .Call(C_coal_mcmc, list(), mcmc_species(c(0, 0, 0, 2, 1), c(1, 1, 1, 1, 3), c(2, 2, 2, 2, 6)), mcmc_start(5L), mcmc_control(n, 1))
  expect_equal(mean(tabulate(x$sample[x$species == 3], n) == 2), 0.3, tolerance = 0.06)
  sets <- vapply(split(x$amount[x$species == 4], x$sample[x$species == 4]), function(v) paste(sort(v), collapse = "+"), "")
  expect_equal(as.numeric(table(sets)[c("3", "1+2", "1+1+1")]) / n, rep(1 / 3, 3), tolerance = 0.06)
  share <- x$amount[x$species == 3 & x$amount < 1]
  expect_equal(mean(share < 0.25), 0.25, tolerance = 0.08)
})

# The posterior by a second way: trees from the prior, weighted by the likelihood
# that the engine gives for fixed trees with known origins of all alleles
weighted_prior <- function(loci, species, start, n, value) {
  p <- .Call(C_coal_mcmc, list(), species, start, mcmc_control(3 * n, 1, every = 3))
  kind <- species[[1L]]
  size <- ifelse(kind == 0L, 1L, ifelse(kind == 2L, 2L, species[[2L]]))
  slot <- cumsum(c(0L, size))[seq_along(size)]
  rows <- split(seq_along(p$sample), p$sample)
  tips <- as.character(seq_len(sum(size)) - 1L)
  l <- vapply(seq_len(n), function(i) {
    r <- rows[[i]]
    t <- phylo_to_coal(ape::read.tree(text = p$tree[i]), tips)
    t$length <- pmin(t$length, 8)
    z <- lapply(loci, function(x) {
      z <- slot[x[[1L]] + 1L]
      for (j in which(kind != 0L)) {
        w <- which(x[[1L]] == j - 1L)
        q <- r[p$species[r] == j - 1L]
        from <- if (kind[j] == 2L) p$source[q][sample.int(length(q), length(w), TRUE, p$amount[q])]
                else rep(p$source[q], p$amount[q])[sample.int(sum(p$amount[q]), length(w))]
        z[w] <- slot[j] + from
      }
      as.integer(z)
    })
    k <- length(loci)
    .Call(C_coal_tree, list(lapply(loci, function(x) x[[3L]][[1L]][[1L]]), z, seq_len(k) - 1L, rep(1, k), rep(1, k)), length(tips), t, FALSE,
          c(0, 1, 0.05, 8, 1, length(tips) - 1, 8, 3, 1, 2e6))$fit$loglik
  }, 0)
  w <- exp(l - max(l))
  list(estimate = colSums(w * value(p, n)) / sum(w), size = sum(w)^2 / sum(w^2))
}

test_that("the sampler agrees with weighted samples from the prior", {
  sp <- mcmc_species(c(0, 0, 0, 2, 1), c(1, 1, 1, 1, 2), c(2, 2, 2, 2, 4))
  owner <- c(0L, 1L, 2L, 3L, 3L, 4L, 4L)
  set.seed(4)
  g <- simulate_gene_trees(ape::read.tree(text = "((((1:.7,(3:.3,5:.3):.4):.3,(4:.4,6:.4):.6):.4,2:1.4):1,0:2);"), 1, 1)
  loci <- lapply(unclass(g), function(x) {
    t <- coal_tree(x)
    s <- owner[as.integer(sub("_a.*", "", t$tips)) + 1L]
    list(s, rep(0L, length(s)), list(list(t$parent, seq_along(s) - 1L)), 1)
  })
  value <- function(x, n) {
    has <- function(j, p) seq_len(n) %in% x$sample[x$species == j & x$diploids == p]
    cbind(hybrid = tabulate(x$sample[x$species == 3L], n) == 2, one = tabulate(x$sample[x$species == 4L], n) == 1,
          H1 = has(3L, "1"), H2 = has(3L, "2"), P1 = has(4L, "1"), P2 = has(4L, "2"), P3 = has(4L, "3"))
  }
  w <- weighted_prior(unname(loci), sp, mcmc_start(5L), 6000, value)
  expect_gt(w$size, 100)
  # (one allele at a time: the others keep their lineage, which must not matter)
  for (block in c(5, 1)) {
    m <- .Call(C_coal_mcmc, unname(loci), sp, mcmc_start(5L), mcmc_control(5000, 0, block = block))
    expect_lt(max(abs(colMeans(value(m, 5000)) - w$estimate)), 0.12)
  }
})

test_that("every allele has a lineage that is in the tree", {
  ex <- example_data()
  pre <- coal_prepare(ex$trees, ex$alleles, "O", run_options(list(pool_accessions = FALSE, cores = 1L)), "consensus", 1e-5)
  d <- joint_data(pre$ctx, NULL, NULL, TRUE, TRUE)
  set.seed(1)
  x <- joint_call(d, joint_control(d, 60, 0.3))
  sp <- unlist(lapply(d$loci, `[[`, 1L))
  sp <- sp[d$kind[sp + 1L] != 0L]
  z <- matrix(x$origin, ncol = 60)
  there <- paste(x$sample, x$species, x$source)
  expect_true(all(paste(col(z), sp, z) %in% there))
  expect_true(any(x$source[x$species == 0L] == 1L))
})

test_that("the published example has the parents A and B", {
  ex <- example_data()
  r <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 80, chains = 3)
  expect_s3_class(r, "parent_probabilities")
  expect_gt(r$origin$allo, 0.9)
  expect_equal(r$origin$auto + r$origin$allo, 1)
  expect_equal(r$scenarios$parents[1L], "A x B")
  expect_equal(r$scenarios$cross[1L], "2x crossed with 2x, and doubling or unreduced gametes")
  expect_equal(sum(r$scenarios$probability), 1)
  expect_true(all(diff(r$scenarios$probability) <= 0))
  expect_setequal(r$where$group, c("A", "B"))
  expect_equal(nrow(r$alleles), 40L)
  expect_true(all(r$alleles$probability > 0 & r$alleles$probability <= 1 + 1e-9))
  # the same result with the same seed, also on two cores; R's generator is left alone
  set.seed(9)
  before <- .Random.seed
  again <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 80, chains = 3, cores = if (.Platform$OS.type == "windows") 1L else 2L)
  expect_identical(.Random.seed, before)
  expect_identical(again$scenarios, r$scenarios)
  out <- paste(capture.output(print(r)), collapse = "\n")
  expect_match(out, "T (4x): allopolyploid", fixed = TRUE)
  expect_match(out, "A x B", fixed = TRUE)
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  expect_invisible(plot(r))
  expect_invisible(plot(r, "tree"))
  expect_error(plot(r, polyploid = "X"), "must be one of: T")
  grDevices::dev.off()
  unlink(f)
  l <- loci_needed(r, loci = c(2, 6), replicates = 2, cycles = 30)
  expect_equal(l$loci, c(2L, 6L))
  expect_true(all(l$type >= 0 & l$type <= 1 & l$parents <= 1))
})

test_that("a tetraploid is found as a parent of a hexaploid", {
  set.seed(11)
  x <- probability_data("(((A:2,(Q_1:.3,P_1:.3):1.7):1,((B:2,(Q_2:.3,P_2:.3):1.7):.5,(C:.5,P_3:.5):2):.5):2,O:5);", c(Q = 4L, P = 6L), 12)
  r <- parent_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 100, chains = 2)
  p <- r$polyploid_parents
  expect_gt(p$parent[p$polyploid == "P" & p$other == "Q"], 0.8)
  expect_true(is.na(p$parent[p$polyploid == "Q" & p$other == "P"]))
  s <- r$scenarios[r$scenarios$polyploid == "P", ]
  expect_equal(s$parents[1L], "C x Q")
  expect_equal(s$cross[1L], "4x crossed with 2x, and doubling or unreduced gametes")
})

test_that("related polyploids exchange their lineages together", {
  # Five loci show that P comes from Q, and Q from A and B. The last one does not show which
  # pair of alleles comes from A, so both answers are equally good and must be visited about
  # equally often. (One species at a time can hardly change from one to the other.)
  clear <- "(((A,(Q1,P1)),(B,(Q2,P2))),(O1,O2));"
  open <- "(((A,B),((Q1,P1),(Q2,P2))),(O1,O2));"
  g <- lapply(1:6, function(l) {
    t <- ape::read.tree(text = if (l < 6L) clear else open)
    t$tip.label <- paste0(t$tip.label, "_", l)
    t
  })
  names(g) <- paste0("l", 1:6)
  class(g) <- "multiPhylo"
  tab <- do.call(rbind, lapply(names(g), function(l) {
    tips <- g[[l]]$tip.label
    s <- substr(tips, 1L, 1L)
    data.frame(locus = l, allele = tips, species = s, accession = s, ploidy = c(A = 2L, B = 2L, O = 2L, Q = 4L, P = 8L)[s])
  }))
  r <- parent_probabilities(g, tab, outgroup = "O", cycles = 20, chains = 1)
  d <- r$model$data
  set.seed(1)
  x <- joint_call(d, joint_control(d, 400))
  expect_gt(x$accepted[x$move == "swap"], 50)
  s <- joint_samples(list(x))
  sp <- unlist(lapply(d$loci, function(l) l[[1L]][d$kind[l[[1L]] + 1L] != 0L])) + 1L
  id <- unlist(lapply(seq_along(d$loci), function(l) names(d$loci[[l]][[1L]])[d$kind[d$loci[[l]][[1L]] + 1L] != 0L]))
  expect_length(sp, nrow(s$origin))
  # how often an allele of Q has the same lineage as Q1 of the first locus
  q <- which(sp == match("Q", d$names))
  same <- rowMeans(s$origin[q, ] == rep(s$origin[q[1L], ], each = length(q)))
  same <- matrix(same, 2L)
  same <- pmin(same[1L, ], same[2L, ])                              # 0: always the same pairs
  expect_lt(max(same[1:5]), 0.25)
  expect_gt(same[6L], 0.3)
})

test_that("a parent that was not sampled is noticed", {
  set.seed(12)
  x <- probability_data("((((A:1,B:1):1.5,P_2:2.5):1.5,(C:.4,P_1:.4):3.6):1,O:5);", c(P = 4L), 12)
  r <- parent_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 100, chains = 2)
  expect_gt(r$origin$unsampled, 0.8)
  expect_equal(r$scenarios$parents[1L], "(A + B) x C")
  expect_false(r$parents$sampled[r$parents$closest_diploids == "A + B"])
})

test_that("a diploid hybrid is found, and others are not taken for one", {
  set.seed(13)
  sp <- ape::read.tree(text = "((((A:.5,H_1:.5):2,X:2.5):1.5,((C:.5,H_2:.5):2,Y:2.5):1.5):1,O:5);")
  g <- lapply(1:12, function(i) {
    n <- c(A = 2, H_1 = 0, X = 2, C = 2, H_2 = 0, Y = 2, O = 2)
    from <- table(factor(sample(c("H_1", "H_2"), 2, TRUE), c("H_1", "H_2")))
    n[names(from)] <- as.numeric(from)
    unclass(simulate_gene_trees(sp, 1, n))[[1L]]
  })
  names(g) <- paste0("L", 1:12)
  class(g) <- "multiPhylo"
  tab <- do.call(rbind, lapply(names(g), function(l) data.frame(locus = l, allele = g[[l]]$tip.label, species = sub("_.*", "", g[[l]]$tip.label))))
  tab$accession <- tab$species
  tab$ploidy <- 2L
  # (a data set without polyploids has nothing to ask for: X is called a tetraploid)
  tab$ploidy[tab$species == "X"] <- 4L
  r <- parent_probabilities(g, tab, outgroup = "O", cycles = 100, chains = 2, hybrids = TRUE)
  h <- r$hybrids
  expect_gt(h$hybrid[h$species == "H"], 0.9)
  expect_true(all(h$hybrid[h$species != "H"] < 0.5))
  expect_match(h$parents[h$species == "H"], "A x C")
  expect_match(paste(capture.output(print(r)), collapse = "\n"), "Diploids that may be hybrids")
})

test_that("the way from the ploidies of the parents to the polyploid", {
  d <- list(names = c("A", "B", "Q", "R", "S"), ploidy = c(2L, 2L, 4L, 4L, 6L), taxa = c("A", "B", "Q", "R", "S"), taxon = 1:5)
  f <- function(parts, ploidy) cross_text(parts, ploidy, d)
  expect_equal(f(c("Q", "R"), 4L), "4x crossed with 4x")
  expect_equal(f(c("Q", "R"), 8L), "4x crossed with 4x, and doubling or unreduced gametes")
  expect_equal(f(c("S", "A"), 8L), "6x crossed with 2x, and doubling or unreduced gametes")
  expect_equal(f(c("S", "A"), 4L), "6x crossed with 2x")
  expect_equal(f(c("Q", "A"), 3L), "4x crossed with 2x")
  expect_equal(f(c("S", "Q"), 5L), "6x crossed with 4x")
  expect_equal(f(c("S", "Q"), 8L), "6x crossed with 4x, one unreduced gamete")
  expect_equal(f("A", 4L), "2x doubled")
  expect_equal(f("Q", 6L), "4x, one unreduced gamete")
  expect_equal(f(c("A", "B", "Q"), 8L), "3 parents: at least one more polyploid in between")
})

test_that("several outgroups, several trees per locus and leaving out loci", {
  set.seed(14)
  x <- probability_data("((((A:.5,P_1:.5):1,(B:.5,P_2:.5):1):1,C:2.5):2,(O:2,U:2):2.5);", c(P = 4L), 4)
  sets <- tree_sets(stats::setNames(lapply(names(x$trees), function(l) structure(list(x$trees[[l]], x$trees[[l]]), class = "multiPhylo")), names(x$trees)))
  for (s in c("consensus", "average")) {
    r <- parent_probabilities(sets, x$alleles, outgroup = c("O", "U"), cycles = 30, chains = 2, sets = s, leave_out = s == "average")
    expect_false(any(grepl("(root)", r$tree$tip.label, fixed = TRUE)))
    expect_false(any(grepl("(root)", r$parents$closest_diploids, fixed = TRUE)))
  }
  l <- r$leave_out
  expect_true(all(l$lowest <= l$highest))
  expect_true(all(l$lowest <= l$probability + 0.5))
  expect_true(all(r$links$lowest <= r$links$highest))
  # a group is not less probable than a species that belongs to it
  a <- l[l$result == "a parent near A", ]
  g <- l[grepl("^a parent near A \\+", l$result), ]
  if (nrow(a) && nrow(g)) expect_true(all(g$lowest >= a$lowest))
  expect_true(all(l$without %in% names(x$trees)))
})

test_that("wrong settings are explained", {
  ex <- example_data()
  f <- function(...) parent_probabilities(ex$trees, ex$alleles, outgroup = "O", ...)
  expect_error(f(cycles = 5), "at least 20")
  expect_error(f(chains = 0), "at least 1")
  expect_error(f(hybrids = "Z"), "Not a diploid species of the ingroup: Z")
  expect_error(f(hybrids = "O"), "Not a diploid species of the ingroup: O")
  expect_error(f(polyploids = "Z"), "Not a polyploid")
  expect_error(f(hybrid_prior = 1), "between 0 and 1")
  expect_error(f(leave_out = NA), "TRUE or FALSE")
  expect_error(f(sequences = 3), "1, 2 or NULL")
  expect_error(loci_needed(1), "parent_probabilities")
})

# The same questions as in class Relations of coal_mcmc.cpp, answered in R from the text of a tree
relation_in_tree <- function(tree, d, r) {
  t <- ape::read.tree(text = tree)
  n <- length(t$tip.label)
  owner <- d$owner[as.integer(t$tip.label) + 1L]
  below <- lapply(seq_len(n + t$Nnode), function(v) if (v <= n) v else ape::prop.part(t)[[v - n]])
  climb <- function(v, wanted) {
    repeat {
      v <- t$edge[match(v, t$edge[, 2L]), 1L]
      if (is.na(v) || any(below[[v]] %in% wanted)) return(if (is.na(v)) integer() else below[[v]])
    }
  }
  child <- r$child
  other <- setdiff(which(d$kind == 1L), child)
  can <- function(a, b) may_descend(d$ploidy[a], d$ploidy[b])
  down <- r$what %in% c("parent", "any")
  matters <- if (down) other[can(other, child)] else other[!can(child, other)]
  same <- which(owner %in% if (r$what == "any") r$of[[1L]] else other[d$taxon[other] == r$taxon])
  among <- which(owner %in% c(which(d$kind != 1L), matters))
  mine <- which(owner == child)
  alone <- down || all(vapply(mine, function(v) all(intersect(climb(v, among), among) %in% same), TRUE))
  whole <- vapply(r$of[[1L]], function(q) {
    q <- which(owner == q)
    have <- lapply(mine, function(v) { x <- climb(v, q); if (all(intersect(x, among) %in% same)) intersect(x, q) })
    setequal(unlist(have), q)
  }, TRUE)
  c(alone && any(whole), min(vapply(r$of[[1L]], function(q) sum(owner == q), 1L)))
}
accession_data <- function(newick, loci) {
  x <- probability_data(newick, c(Ta = 4L, Tb = 4L, Tc = 4L, X = 6L, Y = 3L), loci)
  x$alleles$species <- sub("^T.$", "T", x$alleles$species)
  x
}

test_that("which polyploids can be parents of others", {
  expect_equal(may_descend(c(3L, 4L, 5L, 6L, 8L), 6L), c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(may_descend(c(3L, 4L, 5L, 6L, 8L), 5L), c(FALSE, TRUE, FALSE, TRUE, TRUE))
  expect_equal(may_descend(4L, c(3L, 4L, 5L, 6L)), c(TRUE, FALSE, TRUE, TRUE))
  # never in both directions
  p <- 3:22
  m <- outer(p, p, may_descend)
  expect_false(any(m & t(m)))
})

test_that("relations between polyploids, and the prior for them", {
  set.seed(15)
  x <- accession_data("(((A:1,(Ta:.5,(Tb:.3,Tc:.3):.2):.5):1,(B:1,(X:.5,Y:.5):.5):1):2,O:4);", 2)
  o <- run_options(list(pool_accessions = FALSE, cores = 1L))
  d <- joint_data(coal_prepare(x$trees, x$alleles, "O", o, "consensus", 1e-5)$ctx, NULL, NULL, FALSE, TRUE)
  expect_equal(d$taxa[d$taxon], c("O", "A", "B", "T", "T", "T", "X", "Y")[match(d$names, c("O", "A", "B", "Ta", "Tb", "Tc", "X", "Y"))])
  r <- d$relations
  # T (4x) can be a parent of X (6x) and Y (3x), and Y of X
  p <- r[r$what == "parent", ]
  expect_setequal(paste(d$taxa[p$taxon], d$names[p$child]), c("T X", "Y X", "T Y"))
  expect_equal(d$names[r$child[r$what == "any"]], "X")
  expect_equal(sum(r$what == "origin"), 2L)
  con <- joint_control(d, 100)
  s <- joint_samples(list(joint_prior(d, con, 1500)), 0)
  now <- lapply(seq_len(s$n), function(i) vapply(seq_len(nrow(r)), function(k) relation_in_tree(s$tree[i], d, r[k, ]), numeric(2)))
  whole <- do.call(rbind, lapply(now, function(m) m[1L, ]))
  expect_equal(whole, s$whole * 1)
  expect_equal(do.call(rbind, lapply(now, function(m) m[2L, ])), s$size * 1)
  expect_true(all(colSums(whole) > 0 & colSums(whole) < s$n))
  # the direct parents: a whole parent, or a relative of several exactly if "any" is true
  for (j in which(d$kind == 1L)) {
    x <- polyploid_draws(s, d, j)$table
    poly <- tapply(x$type %in% c("polyploid", "polyploids"), factor(x$sample, seq_len(s$n)), any)
    k <- which(r$child == j & r$what %in% c("any", "parent"))
    if (!length(k)) { expect_false(any(poly)); next }
    expect_equal(as.vector(poly), s$whole[, k[1L]] == 1L)
    for (q in k[r$what[k] == "parent"]) {
      expect_equal(seq_len(s$n) %in% x$sample[x$label == d$taxa[r$taxon[q]]], s$whole[, q] == 1L)
    }
  }
  # after tuning, the prior is what was asked for
  d$belief <- joint_belief(d, con, 0.5, 0.4)
  s <- joint_samples(list(joint_prior(d, con, 40000)), 0.02)
  for (j in which(d$kind == 1L)) {
    expect_true(all(abs(tabulate(different_parents(s, j), d$genomes[j]) / s$n - 1 / d$genomes[j]) < 0.07))
  }
  share <- function(what, child) unname(colMeans(s$whole[, r$what == what & d$names[r$child] == child, drop = FALSE]))
  expect_true(abs(share("any", "X") - 0.5) < 0.07)        # T, Y or a relative of both
  expect_true(all(abs(share("parent", "X") - (1 - 0.5^(1 / 3))) < 0.07))
  expect_true(abs(share("parent", "Y") - 0.5) < 0.07)     # only T
  expect_true(all(abs(colMeans(s$whole[, r$what == "origin"]) - 0.4) < 0.08))
})

test_that("accessions of a species with one and with two origins", {
  f <- function(newick) {
    set.seed(16)
    x <- accession_data(newick, 10)
    parent_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 80, chains = 2)
  }
  r <- f("((((A:.8,((Ta_1:.2,Tb_1:.2):.2,X_1:.4):.4):1.2,B:2):1,((C:.8,((Ta_2:.2,Tb_2:.2):.2,X_2:.4):.4):1.2,(D:.5,X_3:.5):1.5):1):1,O:5);")
  expect_equal(r$taxa$taxon, c("T", "X"))
  expect_gt(r$taxa$one_origin[1L], 0.8)
  expect_true(is.na(r$taxa$one_origin[2L]))
  l <- r$links[r$links$polyploid == "X", ]
  expect_equal(l$parent[1:2][order(l$parent[1:2])], c("D", "T"))
  expect_setequal(r$taxon_parents$parent[r$taxon_parents$taxon == "T" & r$taxon_parents$all > 0.5], c("A", "C"))
  expect_match(paste(capture.output(print(r)), collapse = "\n"), "T (4x, 2 accessions): common origin", fixed = TRUE)
  r2 <- f("((((A:.5,Ta_1:.5):1.5,(B:.5,Tc_1:.5):1.5):1,((C:.5,Ta_2:.5):1.5,(D:.5,Tc_2:.5):1.5):1):1,O:5);")
  expect_lt(r2$taxa$one_origin, 0.1)
  expect_lt(r2$taxa$same_parents, 0.1)
  t <- r2$taxon_parents
  expect_setequal(t$parent[t$any > 0.8], c("A", "B", "C", "D"))
  expect_true(all(t$from[1:4] < 0.2 & t$to[1:4] > 0.8))

  # the chart
  for (by in c("species", "accession")) {
    y <- layout_floors(r, by)
    expect_equal(y$ploidies, c(4L, 6L))
    n <- y$nodes[order(y$nodes$floor, y$nodes$x), ]
    apart <- diff(n$x) >= (n$width[-1L] + n$width[-nrow(n)]) / 2 - 1e-6
    expect_true(all(apart[diff(n$floor) == 0]))
    expect_equal(anyDuplicated(y$tree$x[seq_len(y$tree$n)]), 0L)
    expect_true(all(is.finite(c(y$links$x0, y$links$x1))))
    skip_floor <- y$links$floor1 - y$links$floor0 == 2L
    expect_equal(vapply(y$links$via, function(v) sum(!is.na(v)), 1L), as.integer(skip_floor))
    y$links$via[[1L]][1L] <- 50                          # (also far away lines are in the picture)
    expect_equal(floor_span(y)[2L], 50)
  }
  expect_equal(nrow(layout_floors(r, "species", polyploid = "X")$nodes), 2L)
  expect_equal(nrow(layout_floors(r, "species", polyploid = "T")$nodes), 1L)
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  expect_invisible(plot(r))
  expect_invisible(plot(r2, by = "accession", numbers = FALSE, main = "Two origins"))
  expect_invisible(plot(r, "network"))
  # the way to save the network that the help page describes
  file <- tempfile(fileext = ".nwk")
  write_network(mul_to_network(r$tree, r$origin$polyploid), file)
  expect_match(readLines(file), "#H1", fixed = TRUE)
  expect_error(plot(r, polyploid = "Ta"), "must be one of: T, X")
  expect_error(plot(r, min = 2), "between 0 and 1")
  grDevices::dev.off()
  unlink(f)
})

test_that("a triploid from a tetraploid and a diploid", {
  set.seed(17)
  x <- probability_data("((((A:.6,(Q_1:.3,P_1:.3):.3):1.4,B:2):1,((C:.6,(Q_2:.3,P_2:.3):.3):1.4,(D:.4,P_3:.4):1.6):1):1,O:5);", c(Q = 4L, P = 3L), 12)
  r <- parent_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 80, chains = 2)
  s <- r$scenarios[r$scenarios$polyploid == "P", ]
  expect_equal(s$parents[1L], "D x Q")
  expect_equal(s$cross[1L], "4x crossed with 2x")
  l <- r$links[r$links$polyploid == "P", ]
  expect_equal(l$sets[match(c("D", "Q"), l$parent)], c(1, 2), tolerance = 0.2)
  # the parent has the higher ploidy: its floor is below, and the line goes up
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  expect_invisible(plot(r))
  grDevices::dev.off()
  unlink(f)
})

test_that("two related tetraploids, and hexaploids that come from their relative", {
  set.seed(18)
  x <- probability_data("((((A:.8,((Q_1:.2,R_1:.2):.3,P_1:.5):.3):1.2,B:2):1,((C:.8,((Q_2:.2,R_2:.2):.3,P_2:.5):.3):1.2,(D:.4,P_3:.4):1.6):1):1,O:5);",
                        c(Q = 4L, R = 4L, P = 6L), 12)
  r <- parent_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 80, chains = 2)
  expect_gt(r$origin$from_polyploid[r$origin$polyploid == "P"], 0.8)
  expect_equal(r$origin$from_polyploid[r$origin$polyploid == "Q"], 0)
  l <- r$links[r$links$polyploid == "P", ]
  expect_true(all(c("Q + R", "D") %in% l$parent))
  expect_equal(l$type[l$parent == "Q + R"], "polyploids")
  expect_equal(r$groups_of[["Q + R"]], c("Q", "R"))
  s <- r$scenarios[r$scenarios$polyploid == "P", ]
  expect_match(s$cross[s$parents == "D x (Q + R)"], "4x crossed with 2x")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  expect_invisible(plot(r))
  grDevices::dev.off()
  unlink(f)
})

test_that("a relative of several polyploids: which of them, and which lineages", {
  # P (6x) and three tetraploids; the trees are given, only their description is tested
  set.seed(18)
  x <- probability_data("(((A:1,(P_1:.5,Q_1:.5,S_1:.5):.5):1,(B:1,P_2:1,R_1:1):1,(C:1,(P_3:.4,Q_2:.4,R_2:.4,S_2:.4):.6):1):2,O:4);", c(P = 6L, Q = 4L, R = 4L, S = 4L), 1)
  o <- run_options(list(pool_accessions = FALSE, cores = 1L))
  d <- joint_data(coal_prepare(x$trees, x$alleles, "O", o, "consensus", 1e-5)$ctx, NULL, NULL, FALSE, TRUE)
  s <- joint_samples(list(joint_prior(d, joint_control(d, 100), 4000)), 0)
  p <- match("P", d$names)
  t <- polyploid_draws(s, d, p)$table
  r <- d$relations
  some <- unique(t$sample[t$type == "polyploids"])
  expect_gt(length(some), 20L)
  for (i in utils::head(some, 150L)) {
    tree <- ape::read.tree(text = s$tree[i])
    own <- d$owner[as.integer(tree$tip.label) + 1L]
    up <- function(v) tree$edge[match(v, tree$edge[, 2L]), 1L]
    below <- function(v) { while (any(v > length(own))) v <- unlist(lapply(v, function(k) if (k <= length(own)) k else tree$edge[tree$edge[, 1L] == k, 2L])); v }
    row <- t[t$sample == i, ]
    leaf <- match(d$slot[p] + row$source - 1L, as.integer(tree$tip.label))
    free <- leaf[row$type != "polyploid"]
    # for each tetraploid q: the lineages of P with only tetraploids up to the first lineage of q
    found <- lapply(which(d$names %in% c("Q", "R", "S")), function(q) {
      group <- lapply(free, function(v) { repeat { v <- up(v); b <- below(v); if (any(own[b] == q)) return(setdiff(b, which(own == p))) } })
      ok <- vapply(group, function(b) all(d$kind[own[b]] == 1L), TRUE)
      have <- unlist(group[ok])
      if (all(which(own == q) %in% have)) list(taxa = sort(unique(d$names[own[have]])), leaf = free[ok])
    })
    found <- Filter(Negate(is.null), found)
    best <- found[[which.min(vapply(found, function(f) length(f$taxa), 1L))]]
    expect_equal(unique(row$label[row$type == "polyploids"]), paste(best$taxa, collapse = " + "))
    expect_setequal(leaf[row$type == "polyploids"], best$leaf)
  }
})

test_that("possible hybrids: number of parents in the prior, names in the chart", {
  set.seed(19)
  # 22x from three diploids: at most seven different groups, although there are eleven lineages
  x <- probability_data(paste0("((A:1,B:1,(C:.5,", paste0("P_", 1:11, ":.5", collapse = ","), "):.5):2,O:4);"), c(P = 22L), 1)
  o <- run_options(list(pool_accessions = FALSE, cores = 1L))
  d <- joint_data(coal_prepare(x$trees, x$alleles, "O", o, "consensus", 1e-5)$ctx, NULL, NULL, TRUE, TRUE)
  expect_equal(possible_parents(d), 7L)
  con <- joint_control(d, 100)
  d$belief <- joint_belief(d, con, 0.5, 0.5)
  s <- joint_samples(list(joint_prior(d, con, 40000)), 0.02)
  n <- tabulate(different_parents(s, match("P", d$names)), 11L) / s$n
  expect_true(all(abs(n[n > 0] - 1 / sum(n > 0)) < 0.1))
  # a diploid with a name like that of a second lineage
  x <- probability_data("((((A:.5,P_1:.5):1.5,D:2):1,((B:.5,P_2:.5):1.5,C:2):1):1,O:4);", c(P = 4L), 8)
  x$alleles$species <- x$alleles$accession <- sub("^A$", "al_1", sub("^B$", "al_2", x$alleles$species))
  r <- parent_probabilities(x$trees, x$alleles, outgroup = "O", hybrids = TRUE, cycles = 60, chains = 2)
  l <- layout_floors(r, min = 0.3)
  expect_setequal(l$tree$label, c("al_1", "al_2", "C", "D", "O"))
  expect_setequal(l$links$from, c("al_1", "al_2"))
  # errors that explain themselves
  y <- probability_data("((A:1,(B:.5,P_1:.5):.5,P_2:.7):2,O:4);", c(P = 4L), 2)
  expect_error(parent_probabilities(y$trees, y$alleles, "O", hybrids = TRUE), "at least three diploid species")
  y <- probability_data("((A:1,(X:.5,P_1:.5):.5,P_2:.7):2,O:4);", c(P = 4L), 2)
  y$alleles$species[y$alleles$species == "X"] <- "P_2"
  y$alleles$accession[y$alleles$accession == "X"] <- "P_2"
  expect_error(parent_probabilities(y$trees, y$alleles, "O"), "rename the accession or the species")
})

test_that("few diploids, names, and the tree that is shown", {
  expect_equal(possible_parents(list(kind = c(0L, 0L, 0L, 1L))), 3L)        # O and two others
  expect_equal(possible_parents(list(kind = c(0L, 0L, 2L, 1L))), 3L)        # A, H, and both
  expect_equal(possible_parents(list(kind = c(0L, 0L, 0L, 2L, 1L))), 7L)
  set.seed(19)
  x <- probability_data("(((A:1,P_1:1):1,(B:1,P_2:1):1):2,O:4);", c(P = 8L), 5)
  r <- parent_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 60, chains = 2)
  expect_equal(r$n_parents$prior[4L], 0)
  expect_true(all(abs(r$n_parents$prior[1:3] - 1 / 3) < 0.1))
  one <- x$alleles[x$alleles$species != "B", ]
  trees <- structure(lapply(x$trees, function(t) ape::keep.tip(t, intersect(t$tip.label, one$allele))), class = "multiPhylo")
  expect_error(parent_probabilities(trees, one, outgroup = "O", cycles = 20), "At least two diploid species")
  y <- probability_data("(((A:1,P_1:1):1,(B:1,P_2:1):1,C:2):2,O:4);", c(P = 4L), 2)
  y$alleles$species[y$alleles$species == "B"] <- y$alleles$accession[y$alleles$accession == "B"] <- "A_1"
  expect_error(parent_probabilities(y$trees, y$alleles, outgroup = "O", cycles = 20, hybrids = "A"), "rename it")
  # the tree has the most probable parents
  ex <- example_data()
  for (seed in 1:3) {
    r <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 60, chains = 2, seed = seed)
    t <- ape::drop.tip(r$tree, setdiff(r$tree$tip.label, c("A", "B", "T_1", "T_2")))
    expect_true(ape::is.monophyletic(t, c("A", "T_1")) != ape::is.monophyletic(t, c("A", "T_2")))
    expect_true(ape::is.monophyletic(t, c("B", "T_1")) != ape::is.monophyletic(t, c("B", "T_2")))
  }
})

test_that("changes that are too large to calculate are reported for each species", {
  # tried, waited, examined, refused: species X and Y, and the tree as a whole
  f <- function(x, y, tree = c(100, 0, 3000, 0)) list(limits = c(x, y, tree))
  note <- function(...) skipped_note(lost_changes(list(...), c("X", "Y")))
  fine <- f(c(50, 0, 500, 0), c(50, 1, 490, 10))
  expect_null(note(fine, fine))
  expect_null(note(f(c(0, 0, 0, 0), c(50, 0, 500, 0))))         # (a diploid has no moves of its own)
  # one species in one chain, though it is only 1% of all changes
  x <- note(fine, f(c(50, 0, 500, 40), c(50, 0, 500, 0)))
  expect_length(x, 1L)
  expect_match(x, "^X: 8% of the changes were too large")
  expect_match(note(f(c(50, 0, 500, 0), c(50, 10, 400, 100))), "^Y: 40% of")
  expect_match(note(f(c(50, 0, 500, 0), c(50, 0, 500, 0), c(100, 0, 3000, 300))), "^the tree as a whole: 10% of")
  expect_error(note(fine, f(c(50, 48, 20, 0), c(50, 0, 500, 0))), "too large for .*\\(X\\)")
})

test_that("the sampler counts the changes that are too large", {
  set.seed(5)
  x <- probability_data("(((A:1,T_1:1):1,(B:1,T_2:1):1):1,O:3);", c(T = 4), 4, alleles = 2, more = 3)
  pre <- coal_prepare(x$trees, x$alleles, "O", run_options(list()), "consensus", 1e-5)
  d <- joint_data(pre$ctx, NULL, 2L, FALSE, TRUE)
  run <- function(states) { set.seed(1); matrix(joint_call(d, joint_control(d, 40, max_states = states))$limits, 4L) }
  a <- run(1e6)
  i <- which(d$kind == 1L)
  expect_identical(dim(a), c(4L, length(d$names) + 1L))
  expect_identical(sum(a[c(2, 4), ]), 0)
  # without the first quarter: 30 cycles with 10 changes of the polyploid (some are impossible anyway)
  expect_identical(a[1, i], 30)
  expect_true(a[3, i] > 150 && a[3, i] <= 300)
  expect_true(all(a[, which(d$kind == 0L)] == 0))
  b <- run(60)
  expect_true(b[2, i] > 0 && b[4, i] > 0)
  expect_true(b[4, i] < b[3, i])
  expect_gt(b[4, length(d$names) + 1L], 0)
  expect_gte(joint_control(d, 100)[["max_states"]], 1e6)
})

test_that("the warm-up does not change the result, and is never part of it", {
  # two polyploids; two gene trees at every locus; at the last locus two accessions of one
  # polyploid (loci with many alleles are calculated last)
  owner <- c(0L, 1L, 2L, 3L, 4L, 4L, 5L, 5L)
  sp <- mcmc_species(c(0, 0, 0, 0, 1, 1), c(1, 1, 1, 1, 2, 2), c(2, 2, 2, 2, 4, 4))
  set.seed(4)
  sp_tree <- ape::read.tree(text = "((((1:.7,(6:.3,4:.3):.4):.3,((3:.2,7:.2):.2,5:.4):.6):.4,2:1.4):1,0:2);")
  g <- c(unclass(simulate_gene_trees(sp_tree, 4, 1)), unclass(simulate_gene_trees(sp_tree, 1, ifelse(sp_tree$tip.label %in% c("4", "5"), 2, 1))))
  loci <- unname(lapply(g, function(x) {
    t <- coal_tree(x)
    k <- owner[as.integer(sub("_a.*", "", t$tips)) + 1L]
    accession <- as.integer(sub(".*_a", "", t$tips)) - 1L
    other <- replace(seq_along(k), 1:2, 2:1) - 1L
    list(k, accession, list(list(t$parent, seq_along(k) - 1L), list(t$parent, other)), c(0.9, 0.1))
  }))
  run <- function(cycles, ..., seed = 7) { set.seed(seed); .Call(C_coal_mcmc, loci, sp, mcmc_start(6L), c(mcmc_control(cycles, 0), ...)) }
  a <- run(400)
  # a weight of 1 is no warm-up at all
  expect_identical(run(400, 50, 1), a)
  expect_identical(run(400, 0, 0.1), a)
  # never longer than the part that is thrown away
  expect_identical(run(400, 100, 0.1), run(400, 5000, 0.1))
  for (bad in list(5, c(5, 0), c(5, 2), c(-1, 0.5), c(NA, 0.5))) expect_error(run(400, bad), "wrong control values")

  value <- function(x, n) {
    len <- vapply(regmatches(x$tree, gregexpr(":[0-9.e+-]+", x$tree)), function(v) mean(as.numeric(sub(":", "", v))), 0)
    cbind(one = tabulate(x$sample[x$species == 4L], n) == 1, other = tabulate(x$sample[x$species == 5L], n) == 1, length = len, loglik = x$loglik)
  }
  n <- 3000
  x <- run(n, n / 4, 1e-30); y <- run(n, seed = 8)
  # changes of the gene trees and swaps are accepted more often with the warm-up
  accepted <- function(x, move) { i <- match(move, x$move); x$accepted[i] / x$proposed[i] }
  expect_gt(accepted(x, "swap"), accepted(y, "swap") + 0.03)
  expect_gt(accepted(x, "gene tree"), accepted(y, "gene tree") + 0.05)
  x <- value(x, n)
  # with (nearly) no weight, the trees are those of the prior ...
  early <- colMeans(x[seq_len(0.9 * n / 4), ])
  expect_equal(early[["one"]], 0.5, tolerance = 0.25)
  expect_equal(early[["other"]], 0.5, tolerance = 0.25)
  expect_equal(early[["length"]], 1, tolerance = 0.08)
  # ... and after the warm-up those of a chain without it
  late <- colMeans(x[-seq_len(n / 4), ]); y <- colMeans(value(y, n)[-seq_len(n / 4), ])
  expect_lt(max(abs(late[1:2] - y[1:2])), 0.1)
  expect_lt(abs(late[["length"]] - y[["length"]]), 0.08)
  expect_lt(abs(late[["loglik"]] - y[["loglik"]]), 0.9)
  expect_gt(late[["loglik"]], early[["loglik"]] + 3)
  con <- joint_control(list(outgroup = 1), 1000)
  expect_true(con[["warm"]] > 100 && con[["warm"]] <= 250 && con[["first"]] < 1)
})

test_that("the note about the agreement of the chains includes the hybrids", {
  ok <- data.frame(error = c(0.01, 0.02))
  h <- data.frame(species = c("A", "B"), error = c(0.02, 0.12))
  expect_length(agreement_note(ok, ok, NULL), 0L)
  expect_length(agreement_note(ok, ok, h[1L, ]), 0L)
  expect_match(agreement_note(ok, ok, h), "hybrids.*B.*up to 0.12")
  expect_match(agreement_note(ok, data.frame(error = 0.07), NULL), "up to 0.07")
  expect_length(agreement_note(ok, data.frame(error = 0.07), h), 2L)
  # and in a result: with few cycles, the note is there exactly if one of the errors is large
  set.seed(5)
  x <- probability_data("((((A:.5,B:.5):.3,(C:.6,P_1:.6):.2):1,(D:1,P_2:1):.8):1,O:4);", c(P = 4L), 3)
  for (seed in 1:3) {
    r <- parent_probabilities(x$trees, x$alleles, outgroup = "O", hybrids = TRUE, cycles = 20, chains = 2, seed = seed)
    expect_identical(any(grepl("^hybrids: ", r$notes)), any(r$hybrids$error > 0.05))
  }
})
