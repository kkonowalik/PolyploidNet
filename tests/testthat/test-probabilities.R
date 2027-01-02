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

# chains of a fixed length
fixed_probabilities <- function(...) parent_probabilities(..., precision = NULL)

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
  # with many exchanges of the roles of a hybrid and its relatives
  set.seed(11)
  x <- .Call(C_coal_mcmc, list(), mcmc_species(c(0, 0, 2, 2, 2), rep(1, 5), rep(2, 5)), mcmc_start(5L),
             c(mcmc_control(4 * n, 1, every = 4), 0, 1, 0, 1, 0.5, 50, 0, 0, 0, 0, 0, 1, 1, 0, 0, 12, 0, 0, 1, 0, 0, 10))
  expect_gt(x$accepted[x$move == "another hybrid"], 10000)
  h <- vapply(2:4, function(s) tabulate(x$sample[x$species == s], n) == 2, logical(n))
  expect_lt(max(abs(c(colMeans(h) - 0.3, mean(h[, 1] & h[, 2]) - 0.09, mean(rowSums(h) == 3) - 0.027))), 0.015)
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
  # (with helpers: their quick calculation is very inaccurate here, which must not matter either.
  # The first chain changes its tree by itself, or only by exchanging it with theirs.)
  for (extra in list(list(5), list(1), list(5, 0, 1, 1, 0, 0.8, 10, 0))) {
    m <- .Call(C_coal_mcmc, unname(loci), sp, mcmc_start(5L), c(mcmc_control(4000, 0, block = extra[[1L]]), unlist(extra[-1L])))
    expect_lt(max(abs(colMeans(value(m, 4000)) - w$estimate)), 0.12)
  }
})

test_that("changes of several polyploids at once keep the prior and the result", {
  # without data: numbers of parents, places, lengths
  sp <- mcmc_species(c(0, 0, 0, 1, 1, 1), c(1, 1, 1, 2, 3, 4), c(2, 2, 2, 4, 6, 8))
  value <- function(x, n) {
    k <- table(factor(x$species, 3:5), x$sample)
    c(rowSums(k) / n, near = vapply(3:5, function(s) length(unique(x$sample[x$species == s & x$any == "1"])) / n, 0),
      single = as.vector(tapply(x$amount, x$species, function(v) mean(v == 1))), together = mean(tapply(x$any, x$sample, anyDuplicated) > 0))
  }
  n <- 30000
  set.seed(1)
  a <- .Call(C_coal_mcmc, list(), sp, mcmc_start(6L), c(mcmc_control(n, 1), 0, 1, 0, 1, 0.5, 50, 6, 0, 0, 0, 0, 1, 1, 0, 0, 12, 0, 0, 1, 6, 0))
  b <- .Call(C_coal_mcmc, list(), sp, mcmc_start(6L), mcmc_control(n, 1))
  expect_true(all(a$accepted[match(c("copy", "merge", "move", "complete", "reduce"), a$move)] > 1000))
  expect_lt(max(abs(value(a, n)[-(1:3)] - value(b, n)[-(1:3)])), 0.02)
  expect_equal(unname(value(a, n)[1:3]), c(1.5, 2, 2.5), tolerance = 0.02)
  # with data: P comes from Q
  set.seed(6)
  x <- probability_data("((((A:.6,(Q_1:.3,P_1:.2):.3):.3,B:.9):.4,((C:.4,(Q_2:.2,P_2:.2):.2):.5,D:.9):.4):.6,O:2);", c(Q = 4, P = 6), 2, alleles = 2, more = 2)
  pre <- coal_prepare(x$trees, x$alleles, "O", run_options(list()), "consensus", 1e-5)
  d <- joint_data(pre$ctx, NULL, NULL, FALSE, TRUE)
  # (`local` = 2: the alleles are divided by the nearest relatives of the two lineages alone)
  p <- Map(function(k, local) {
    set.seed(2)
    s <- joint_samples(list(joint_call(d, joint_control(d, 1500, more = 0, joint = k, parents = k, groups = k, local = local))))
    c(allo = vapply(which(d$kind == 1L), function(j) mean(different_parents(s, j) > 1L), 0), loglik = mean(s$loglik) / 10)
  }, c(0, 8, 8), c(12, 12, 2))
  expect_lt(max(abs(p[[1L]] - p[[2L]])), 0.12)
  expect_lt(max(abs(p[[1L]] - p[[3L]])), 0.12)
})

test_that("a polyploid changes its parent with all its lineages, and the prior stays the same", {
  # Trees from the prior, before and after some of these steps. No relation may become more or less frequent, and
  # every change must be as frequent as the change in the opposite direction, so for all pairs of
  # statistics f, g: mean(f(before) g(after)) = mean(g(before) f(after)).
  few <- function(cycles, focal, free, parents) c(0, 1e-6, 2e6, 8, 0.3, 1, cycles, cycles, focal, free, 0, 5, 0, 1, 0, 1, 1e-6, 2e6, 0, 0, 0, 0, 0, 1, 1, 0, 0, 12, 0, parents)
  tried <- c("another parent", "to a parent", "from a parent")
  check <- function(ploidy, genomes, n, steps, tried, least = 1000) {
    k <- as.integer(ploidy > 2)
    r <- joint_relations(list(kind = k, ploidy = as.integer(ploidy), taxon = seq_along(k)))
    sp <- c(mcmc_species(k, genomes, ploidy), list(seq_along(k) - 1L, engine_relations(r)))
    go <- function(x, k) .Call(C_coal_mcmc, list(), sp, c(mcmc_start(length(ploidy)), if (!is.null(x)) list(x$step, x$state)), k)
    pol <- which(k == 1L) - 1L
    look <- function(x) c(x$whole, x$part, vapply(pol, function(s) c(sum(x$own[x$species == s]), sum(x$species == s), length(unique(x$diploids[x$species == s]))), numeric(3)))
    set.seed(1)
    x <- go(NULL, few(100, 8, 10, 0))
    taken <- numeric(length(tried))
    s <- vapply(seq_len(n), function(i) {
      x <<- go(x, few(4, 8, 10, 0))
      y <- go(x, few(1, 0, 0, steps))
      taken <<- taken + ifelse(is.na(m <- match(tried, y$move)), 0, y$accepted[m])
      as.numeric(c(look(x), look(y)))
    }, numeric(2L * (2L * nrow(r) + 3L * length(pol))))
    expect_true(all(taken > least))
    p <- nrow(s) / 2
    a <- s[seq_len(p), ]
    b <- s[p + seq_len(p), ]
    m <- rowMeans(cbind(a, b))
    a <- a - m
    b <- b - m
    z <- function(d) if (is.na(e <- stats::sd(d)) || e == 0) 0 else mean(d) / e * sqrt(length(d))
    each <- vapply(seq_len(p), function(i) z(a[i, ] - b[i, ]), 0)
    pairs <- utils::combn(p, 2L)
    both <- apply(pairs, 2L, function(i) z(a[i[1L], ] * b[i[2L], ] - a[i[2L], ] * b[i[1L], ]))
    c(means = max(abs(each)), pairs = max(abs(both)))
  }
  # two tetraploids, a hexaploid and a triploid; then a tetraploid and two hexaploids
  expect_lt(max(check(c(2, 2, 2, 4, 4, 6, 3), c(1, 1, 1, 2, 2, 3, 3), 6000, 30, tried)), 4.5)
  expect_lt(max(check(c(2, 2, 4, 6, 6), c(1, 1, 2, 3, 3), 6000, 30, tried)), 4.5)
  # an octoploid and a pentaploid can go to all parents of one cross at once
  cross <- c(tried, "to one cross", "from one cross")
  expect_lt(max(check(c(2, 2, 2, 4, 4, 8, 5), c(1, 1, 1, 2, 2, 4, 5), 6000, 60, cross, 200)), 4.5)
  expect_lt(max(check(c(2, 2, 4, 6, 8), c(1, 1, 2, 3, 4), 6000, 60, cross, 200)), 4.5)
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
  r <- fixed_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 80, chains = 3)
  expect_s3_class(r, "parent_probabilities")
  expect_gt(r$origin$allo, 0.9)
  expect_equal(r$origin$auto + r$origin$allo, 1)
  expect_equal(r$scenarios$parents[1L], "A x B")
  expect_equal(r$scenarios$cross[1L], "2x x 2x, and doubling")
  expect_equal(sum(r$scenarios$probability), 1)
  expect_equal(r$crosses$cross[1L], "2x x 2x, and doubling")
  expect_equal(sum(r$crosses$probability), 1)
  expect_equal(sum(r$crosses$prior), 1)
  expect_true(all(diff(r$scenarios$probability) <= 0))
  expect_setequal(r$where$group, c("A", "B"))
  expect_equal(nrow(r$alleles), 40L)
  expect_true(all(r$alleles$probability > 0 & r$alleles$probability <= 1 + 1e-9))
  # the same result with the same seed, also on two cores; R's generator is left alone
  set.seed(9)
  before <- .Random.seed
  again <- fixed_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 80, chains = 3, cores = if (.Platform$OS.type == "windows") 1L else 2L)
  expect_identical(.Random.seed, before)
  expect_identical(again$scenarios, r$scenarios)
  out <- paste(capture.output(print(r)), collapse = "\n")
  more <- r
  more$links <- rbind(r$links, transform(r$links[1L, ], parent = "X + Y", type = "polyploids", probability = 0.4))
  expect_match(paste(capture.output(print(more)), collapse = "\n"), "polyploids as a parent:\n    0.40  X + Y  (their ancestor", fixed = TRUE)
  expect_match(out, "T (4x): allopolyploid", fixed = TRUE)
  expect_match(out, "A x B", fixed = TRUE)
  expect_match(out, "how it could have come about:\n    >?[0-9.]+ +2x x 2x, and doubling")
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
  r <- fixed_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 100, chains = 2)
  p <- r$polyploid_parents
  expect_gt(p$parent[p$polyploid == "P" & p$other == "Q"], 0.8)
  expect_true(is.na(p$parent[p$polyploid == "Q" & p$other == "P"]))
  s <- r$scenarios[r$scenarios$polyploid == "P", ]
  expect_equal(s$parents[1L], "C x Q")
  expect_equal(s$cross[1L], "4x x 2x, and doubling")
  # the network: Q is next to the tree, and P comes from Q and C
  l <- layout_network(r)
  expect_equal(l$ploidies, c(4L, 6L))
  expect_equal(l$nodes$text, c("Q (4x)", "P (6x)")[order(match(c("Q", "P"), l$nodes$name))])
  k <- l$links[l$links$to == "P", ]
  expect_equal(vapply(k$source, function(i) if (anyNA(i)) "" else paste(l$nodes$name[i], collapse = "+"), ""), c("", "Q"))
  expect_equal(k$parent, c("C", "Q"))
  expect_equal(k$sets, c(2, 4))
  expect_equal(k$floor0, c(0L, 1L))
  expect_false(any(grepl("^P_", l$tips$label) & l$tips$label != k$tip[1L]))
  expect_setequal(l$tips$label[is.na(l$tips$unit)], c("A", "B", "C", "O"))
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
  r <- fixed_probabilities(g, tab, outgroup = "O", cycles = 20, chains = 1)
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
  r <- fixed_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 100, chains = 2)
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
  r <- fixed_probabilities(g, tab, outgroup = "O", cycles = 100, chains = 2, hybrids = TRUE)
  h <- r$hybrids
  expect_gt(h$hybrid[h$species == "H"], 0.9)
  expect_true(all(h$hybrid[h$species != "H"] < 0.5))
  expect_match(h$parents[h$species == "H"], "A x C")
  # (12 loci with two alleles each: about nine loci have alleles from each parent)
  at <- as.numeric(strsplit(h$loci[h$species == "H"], " : ", fixed = TRUE)[[1L]])
  expect_true(all(at >= 6 & at <= 12))
  expect_gte(sum(at), 12)
  expect_match(paste(capture.output(print(r)), collapse = "\n"), "Diploids that may be hybrids")
})

test_that("the way from the ploidies of the parents to the polyploid", {
  f <- cross_text
  expect_equal(f(c(4, 4), c(4, 4), 8), "4x x 4x, and doubling")
  expect_equal(f(c(2, 6), c(2, 6), 8), "6x x 2x, and doubling")
  expect_equal(f(c(4, 2), c(2, 1), 3), "4x x 2x")
  expect_equal(f(c(4, 6), c(2, 3), 5), "6x x 4x")
  expect_equal(f(c(6, 4), c(6, 2), 8), "6x x 4x, one unreduced gamete")
  expect_equal(f(c(3, 2), c(3, 1), 4), "3x x 2x, one unreduced gamete")
  expect_equal(f(c(3, 3), c(3, 3), 6), "3x x 3x, and doubling")
  expect_equal(f(2, 4, 4), "2x doubled")
  expect_equal(f(4, 6, 6), "4x x 4x, one unreduced gamete")
  expect_equal(f(4, 3, 3), "4x x 2x")
  expect_equal(f(2, 6, 6), "several steps from 2x")
  # the ploidies fit, but not the numbers of chromosome sets
  expect_equal(f(c(6, 4), c(4, 4), 8), "several steps from 6x and 4x")
  expect_equal(f(c(2, 4), c(4, 2), 6), "several steps from 4x and 2x")
  expect_equal(f(c(2, 2, 4), c(2, 2, 4), 8), "several steps: 3 parents")
})

test_that("all crosses are generated from the ploidy levels", {
  x <- possible_crosses(c(4, 6, 8), of = 8)
  has <- function(x, a, b, sa, sb) any(x$parent_1 == a & x$parent_2 == b & x$sets_1 == sa & x$sets_2 == sb)
  expect_true(has(x, 4, 4, 4, 4) && has(x, 6, 2, 6, 2) && has(x, 6, 4, 6, 2))
  expect_true(all(x$sets_1 + x$sets_2 == 8))
  expect_false(anyDuplicated(x) > 0)
  # the same by trying all gametes: reduced (even ploidies only) or not, and doubling after two reduced gametes
  for (levels in list(2:8, c(2, 4, 6, 8, 10, 12, 16, 22))) for (target in setdiff(levels, 2)) {
    gametes <- function(p) c(if (p %% 2 == 0) p / 2, p)
    all <- NULL
    for (a in levels) for (b in levels[levels <= a]) if (!(a == target && b == target)) for (ga in gametes(a)) for (gb in gametes(b)) if (ga + gb == target && (a != b || ga >= gb)) all <- c(all, paste(a, b, ga, gb))
    x <- possible_crosses(levels, of = target)
    key <- ifelse(x$parent_1 >= x$parent_2, paste(x$parent_1, x$parent_2, x$sets_1, x$sets_2), paste(x$parent_2, x$parent_1, x$sets_2, x$sets_1))
    expect_setequal(key, all)
    expect_true(all(x$sets_1 + x$sets_2 == target))
  }
  expect_true(nrow(possible_crosses(c(2, 4, 6, 8, 10, 12, 22), of = 22)) >= 1)
  expect_equal(nrow(possible_crosses(c(2, 4), of = 7)), 0L)
  expect_equal(possible_crosses(data.frame(ploidy = c(2, 4))), possible_crosses(4))
  expect_error(possible_crosses(c(2, NA)), "whole numbers")
  expect_error(possible_crosses(data.frame(a = 1)), "no column")
  # every cross in one step that is considered has the same description in the results
  x <- possible_crosses(2:8)
  x <- x[x$considered, ]
  text <- mapply(function(a, b, sa, sb, p) cross_text(c(a, b), c(sa, sb), p), x$parent_1, x$parent_2, x$sets_1, x$sets_2, x$ploidy)
  expect_false(any(grepl("several", text)))
})

test_that("crosses that cannot be recognised are listed, and a note names them", {
  x <- possible_crosses(c(3, 4, 6))
  not <- x[!x$considered, ]
  expect_setequal(paste(pmax(not$parent_1, not$parent_2), pmin(not$parent_1, not$parent_2), not$ploidy), c("6 2 4", "3 2 4", "4 2 4", "6 3 6"))
  expect_match(bridge_note(c(3L, 4L, 6L)), "3x x 2x for a 4x, 6x x 3x for a 6x")
  expect_null(bridge_note(c(4L, 6L, 8L)))
  expect_null(bridge_note(3L))
  # a triploid can be a parent of a hexaploid
  y <- possible_crosses(c(3, 6), of = 6)
  expect_true(all(y$considered[y$sets_1 == 3 & y$sets_2 == 3 & y$parent_1 == 3 & y$parent_2 == 3]))
  expect_null(bridge_note(integer()))
})

test_that("the tree that is shown has the probable hybrids", {
  x <- probability_data("((((A:.6,X_1:.6):.5,B:1.1):.4,((C:.4,X_2:.4):.8,D:1.2):.4):.6,O:2);", c(X = 4), 2)
  for (prior in c(0.01, 0.999)) {
    r <- fixed_probabilities(x$trees, x$alleles, outgroup = "O", hybrids = "D", hybrid_prior = prior, cycles = 30, chains = 1)
    s <- r$model$samples
    d <- r$model$data
    # (whatever is more probable, and also if it is the opposite)
    results <- list(list(best = rep(TRUE, s$n), best_sets = rep(TRUE, s$n), table = polyploid_draws(s, d, which(d$kind == 1L))$table))
    two <- different_parents(s, which(d$kind == 2L)) == 2L
    one <- tabulate(s$table$sample[s$table$species == which(d$kind == 2L)], s$n) == 1L
    for (keep in list(two, !two)) if (sum(keep) > 1) {
      # (one half and one sample more with the same state)
      i <- c(which(keep), utils::head(which(!keep), sum(keep) - 1L))
      y <- s
      y$n <- length(i)
      y$tree <- s$tree[i]
      y$table <- do.call(rbind, lapply(seq_along(i), function(k) { t <- s$table[s$table$sample == i[k], ]; t$sample <- rep(k, nrow(t)); t }))
      results[[1L]]$best <- results[[1L]]$best_sets <- rep(TRUE, y$n)
      results[[1L]]$table <- polyploid_draws(y, d, which(d$kind == 1L))$table
      tips <- summary_tree(y, d, results)$tip.label
      expect_equal(sum(grepl("^D_[12]$", tips)), if (mean(two[i]) > 0.5 || !any(one[i])) 2 else 0)
    }
  }
})

test_that("chains continue until the result is precise enough, also after an interruption", {
  # (two loci: the result is uncertain, so that 20 cycles are never enough)
  ex <- example_data()
  ex$trees <- ex$trees[1:2]
  ex$alleles <- ex$alleles[ex$alleles$locus %in% names(ex$trees), ]
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(c(f, paste0(f, ".part"))))
  run <- function(..., precision = 0.04) parent_probabilities(ex$trees, ex$alleles, outgroup = "O", precision = precision, cycles = 20, chains = 2, max_cycles = 60, ...)
  said <- character()
  a <- withCallingHandlers(run(file = f, progress = TRUE), message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_match(said[1L], "20 cycles.*standard error up to .*; aim: 0.040")
  expect_gt(a$settings$cycles, 20)
  expect_lte(a$settings$cycles, 60)
  expect_true(a$settings$cycles == 60 || max(a$origin$error, a$links$error[a$links$probability >= 0.05]) <= 0.04)
  expect_length(unlist(a$loglik), 2 * (a$settings$cycles - floor(a$settings$cycles / 4)))
  # the saved state is the end; from an earlier state, the result is the same
  same <- function(x, y) { x$call <- y$call <- NULL; expect_equal(x, y) }
  same(run(file = f), a)
  first <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O", precision = 1, cycles = 20, chains = 2, max_cycles = 60, file = f2 <- tempfile())
  expect_equal(first$settings$cycles, 20)
  same(run(file = f2), a)
  unlink(f2)
  same(run(), a)
  # the factors of the prior are not calculated again (that takes long with many polyploids), also not before another analysis is refused
  real <- joint_belief
  counted <- 0
  local_mocked_bindings(joint_belief = function(...) { counted <<- counted + 1; real(...) })
  same(run(file = f), a)
  expect_equal(counted, 0)
  expect_error(run(file = f, polyploid_prior = 0.3), "belongs to another analysis")
  expect_error(run(file = f, hybrids = TRUE), "belongs to another analysis")
  expect_equal(counted, 0)
  expect_error(run(precision = 0), "positive number")
  expect_error(run(file = file.path(tempfile(), "x")), "no folder")
  expect_error(parent_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 50, max_cycles = 20), "max_cycles")
})

test_that("long runs are saved in parts, and can be looked at before the end", {
  ex <- example_data()
  pre <- coal_prepare(ex$trees, ex$alleles, "O", run_options(list()), "consensus", 1e-5)
  d <- joint_data(pre$ctx, NULL, NULL, FALSE, TRUE)
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f))
  said <- character()
  run <- function(cycles, file = NULL, precision = NULL) {
    set.seed(5)
    said <<- character()
    joint_run(d, joint_control(d, cycles, more = 0), 2, 1, precision = precision, most = 60, file = file, say = function(x) said <<- c(said, x), part = 20)
  }
  a <- run(50)
  expect_match(said[1L], "^20 of 50 cycles$")
  expect_match(said[2L], "20 of 50 cycles after .* more")
  expect_length(said, 3L)
  expect_equal(a$cycles, 50)
  expect_equal(lengths(lapply(a$chains, `[[`, "loglik")), c(50L, 50L))
  # the result after 20 cycles, and then the rest
  expect_equal(run(20, f)$cycles, 20)
  expect_equal(run(20, f)$cycles, 20)
  # (a long search at the beginning does not count for the remaining time)
  saved <- readRDS(f)
  expect_equal(saved$pace[1L], 20)
  g <- tempfile(fileext = ".rds")
  on.exit(unlink(g), add = TRUE)
  saveRDS(replace(saved, c("seconds", "pace"), list(1e5, c(20, 20))), g)
  run(50, g)
  expect_match(said[2L], "20 of 50 cycles after 27.8 h, about 30 s more", fixed = TRUE)
  b <- run(50, f)
  time <- c("time", "seconds", "id")
  expect_equal(lapply(b$chains, function(x) x[setdiff(names(x), time)]), lapply(a$chains, function(x) x[setdiff(names(x), time)]))
  # a shorter length later: nothing is lost
  expect_equal(run(20, f)$cycles, 50)
  # (never precise enough: up to the end; an error of 0 is possible here, if every sample has the same parents)
  expect_equal(run(20, f, precision = -1)$cycles, 60)
})

test_that("the first tree is built step by step, and the result does not depend on it", {
  set.seed(21)
  x <- probability_data("((((A:.8,(Q_1:.4,(P_1:.2,R_1:.2):.2):.4):.6,B:1.4):.4,((C:.8,(Q_2:.4,R_2:.4):.4):.6,(D:.6,(P_2:.3,R_3:.3):.3):.8):.4):1.2,O:3);",
                        c(Q = 4L, P = 6L, R = 8L), 8, alleles = 1, more = 3)
  pre <- coal_prepare(x$trees, x$alleles, "O", run_options(list()), "consensus", 1e-5)
  d <- joint_data(pre$ctx, NULL, NULL, FALSE, TRUE)
  d$belief <- joint_belief(d, joint_control(d, 10), .5, .5, cycles = 4000)
  first <- function(grow, seed) { set.seed(seed); mean(joint_call(d, joint_control(d, 4, more = 0, warm = 0, grow = grow, attempts = 3))$loglik) }
  with <- vapply(1:3, function(i) first(1000, i), 0)
  expect_gt(min(with), first(0, 1) + 5)
  expect_lt(diff(range(with)), 15)
  expect_identical(first(1000, 2), with[2L])
  # few alleles of diploids: not possible, but no error
  a <- x$alleles
  tab <- a[a$ploidy > 2 | a$species %in% c("A", "O") & grepl("a1$", a$allele) | a$species == "B" & a$locus != a$locus[1L], ]
  tr <- structure(lapply(names(x$trees), function(l) ape::keep.tip(x$trees[[l]], tab$allele[tab$locus == l])), names = names(x$trees), class = "multiPhylo")
  r <- fixed_probabilities(tr, tab, outgroup = "O", cycles = 20, chains = 1)
  expect_equal(nrow(r$origin), 3L)
})

test_that("a possible hybrid and its closest relatives are also reported together", {
  # species (from 0): 0 and 1 diploids, 2 a possible hybrid, 3 the outgroup, 4 a polyploid, closest to 1, to 2, or to both
  d <- list(kind = c(0L, 0L, 2L, 0L, 1L), outgroup = 4L, root = FALSE)
  one <- function(i, species, diploids) data.frame(sample = i, species = species, diploids = diploids)
  s <- list(n = 20L, table = rbind(one(1:10, 3L, "0"), one(1:10, 3L, "1"), one(11:20, 3L, "1"), one(11:20, 3L, "1"),
                                   one(1:20, 5L, "0"), one(1:9, 5L, "2"), one(10:18, 5L, "1"), one(19:20, 5L, "1+2")))
  expect_setequal(hybrid_groups(s, d), c("0+2", "1+2"))
  # never a hybrid: no such groups
  s$table <- s$table[!(s$table$species == 3L & s$table$diploids == "0"), ]
  expect_length(hybrid_groups(s, d), 0L)
  # groups with the outgroup do not count
  s$table <- rbind(s$table, one(1:10, 3L, "3"))
  expect_setequal(hybrid_groups(s, d), "1+2")
  # with several outgroups, the last "species" is the root
  d <- list(kind = c(0L, 0L, 2L, 0L, 1L, 0L), outgroup = 6L, outgroups = c(2L, 4L), root = TRUE)
  expect_length(hybrid_groups(s, d), 0L)
})

test_that("the first tree also tries simple crosses", {
  # W = P x Q; without these attempts, this was found in 1 of 12 first trees. (With the first of these data, other trees fit as well.)
  d <- NULL
  found <- unlist(lapply(5:7, function(k) {
    set.seed(k)
    x <- probability_data("((((A:.8,(P_1:.25,W_1:.25):.55):.5,(B:.9,(Q_1:.3,W_2:.3):.6):.4):.4,((C:.8,(P_2:.25,W_3:.25):.55):.5,(D:.9,(Q_2:.3,W_4:.3):.6):.4):.4):1.2,O:3);",
                          c(P = 4L, Q = 4L, W = 8L), 4, alleles = 1, more = 3)
    pre <- coal_prepare(x$trees, x$alleles, "O", run_options(list()), "consensus", 1e-5)
    d <<- joint_data(pre$ctx, NULL, NULL, FALSE, TRUE)
    d$belief <<- joint_belief(d, joint_control(d, 10), .5, .5, cycles = 4000)
    vapply(1:4, function(i) {
      set.seed(i)
      y <- joint_call(d, joint_control(d, 1, more = 0, warm = 0, grow = 300))
      setequal(unique(polyploid_draws(joint_samples(list(y), 0), d, match("W", d$names))$table$label), c("P", "Q"))
    }, NA)
  }))
  expect_gte(sum(found), 6L)
  d$belief <- NULL                                                  # (without the factors of the prior: no crash)
  set.seed(1)
  expect_gt(joint_call(d, joint_control(d, 1, more = 0, warm = 0, grow = 300))$loglik[1L], -Inf)
})

test_that("the first tree takes neither another accession nor a descendant as a parent", {
  # two accessions of the 8x W, and a 7x V: the tree has to grow without errors, and W is never next to a parent of its own species
  set.seed(7)
  x <- probability_data("((((A:.8,(P_1:.25,W1_1:.25,W2_1:.25,V_1:.25):.55):.5,(B:.9,(Q_1:.3,W1_2:.3,W2_2:.3,V_2:.3):.6):.4):.4,((C:.8,(P_2:.25,W1_3:.25,W2_3:.25,V_3:.25):.55):.5,(D:.9,(Q_2:.3,W1_4:.3,W2_4:.3):.6):.4):.4):1.2,O:3);",
                        c(P = 4L, Q = 4L, W1 = 8L, W2 = 8L, V = 7L), 3, alleles = 1, more = 2)
  x$alleles$species <- sub("^(W)[12]$", "\\1", x$alleles$species)
  pre <- coal_prepare(x$trees, x$alleles, "O", run_options(list(pool_accessions = FALSE)), "consensus", 1e-5)
  d <- joint_data(pre$ctx, NULL, NULL, FALSE, TRUE)
  d$belief <- joint_belief(d, joint_control(d, 10), .5, .5, cycles = 1000)
  for (i in 1:3) {
    set.seed(i)
    y <- joint_call(d, joint_control(d, 1, more = 0, warm = 0, grow = 200))
    expect_true(is.finite(y$loglik[1L]))
    expect_false(any(polyploid_draws(joint_samples(list(y), 0), d, match("W1", d$names))$table$label %in% c("W", "W1", "W2", "V")))
  }
})

test_that("alleles can change their sources one by one, with the same result", {
  # more alleles at a locus than are divided at once (`block`)
  set.seed(2)
  x <- probability_data("((((A:.6,(T_1:.3,X_1:.2):.3):.3,B:.9):.4,((C:.4,X_2:.4):.5,D:.9):.4):.6,O:2);", c(T = 4, X = 6), 2, alleles = 2, more = 2)
  pre <- coal_prepare(x$trees, x$alleles, "O", run_options(list()), "consensus", 1e-5)
  d <- joint_data(pre$ctx, NULL, NULL, FALSE, TRUE)
  p <- lapply(c(1, 5), function(block) {
    set.seed(3)
    r <- joint_call(d, joint_control(d, 1000, more = 0, joint = 5, block = block))
    s <- joint_samples(list(r))
    if (block == 1) expect_gt(r$accepted[r$move == "alleles"], 100)
    if (block == 1) expect_true(all(c("copy", "merge", "move", "guided prune") %in% r$move[r$accepted > 0]))
    c(allo = vapply(which(d$kind == 1L), function(j) mean(different_parents(s, j) > 1L), 0), loglik = mean(s$loglik) / 10)
  })
  expect_lt(max(abs(p[[1L]] - p[[2L]])), 0.12)
})

test_that("the number of parents can change with many alleles, too", {
  # A chain that sums over a few alleles only cannot move all alleles of a lineage at once.
  # So two sources change together, with all their alleles (couples() in coal_mcmc.cpp).
  control <- function(cycles, prior, block, focal, pairs, outgroup = 0) {
    k <- replace(mcmc_control(cycles, prior, block = block, eps = 1e-3), c(1, 9), c(outgroup, focal))
    c(k, 0, 1, 0, 1, 0.01, 1e4, 0, 0, 0, 0, 1, 1, 1, pairs)
  }
  numbers <- function(x, n, genomes) tabulate(tabulate(x$sample, n), genomes) / n
  set.seed(1)
  n <- 20000
  # without data: every number of lineages has the same probability, and so has every division of the genomes
  x <- .Call(C_coal_mcmc, list(), mcmc_species(c(0, 0, 0, 0, 1), c(1, 1, 1, 1, 4), c(2, 2, 2, 2, 8)), mcmc_start(5L), control(n, 1, 1, 1, 6))
  expect_gt(x$accepted[x$move == "one source to two"], 1000)
  expect_equal(numbers(x, n, 4L), rep(0.25, 4), tolerance = 0.08)
  two <- tabulate(x$sample, n)[x$sample] == 2L
  expect_equal(as.vector(table(x$amount[two])) / sum(two), rep(1, 3) / 3, tolerance = 0.08)
  len <- as.numeric(sub(":", "", unlist(regmatches(x$tree, gregexpr(":[0-9.e+-]+", x$tree)))))
  expect_equal(mean(len), 1, tolerance = 0.03)
  # with data: the same result as with all alleles at once
  set.seed(104)
  r <- probability_data("(OUT:6,((A:0.7,(P_1:0.3,P_2:0.3):0.4):1,(B:0.9,(C:0.5,P_3:0.5):0.4):0.8):1);", c(P = 8L), 3, alleles = 2)
  r$alleles$accession[r$alleles$species == "P"] <- paste0("P", sub(".*_", "", r$alleles$allele[r$alleles$species == "P"]))
  d <- joint_data(coal_prepare(r$trees, r$alleles, "OUT", run_options(list(cores = 1L, pool_accessions = TRUE)), "consensus", 1e-5)$ctx, NULL, NULL, FALSE, TRUE)
  species <- unname(d[c("kind", "genomes", "ploidy", "per")])
  n <- 1200
  run <- function(block, pairs) { set.seed(3); numbers(.Call(C_coal_mcmc, d$loci, species, unname(d$start), control(n, 0, block, 8, pairs, d$outgroup - 1)), n, 4L) }
  all <- run(6, 0)
  expect_lt(max(abs(run(2, 4) - all)), 0.12)
})

test_that("alleles of related polyploids are dealt out again without changing the result", {
  # deal() in coal_mcmc.cpp: a step that finds the right division faster must not change the probabilities
  set.seed(7)
  r <- probability_data("(O:4,((A:0.8,(Q_1:0.2,P_1:0.2):0.6):0.6,(B:0.8,(Q_2:0.2,P_2:0.2):0.6):0.6):1);", c(Q = 4L, P = 6L), 2, more = 1L)
  d <- joint_data(coal_prepare(r$trees, r$alleles, "O", run_options(list(cores = 1L)), "consensus", 1e-5)$ctx, NULL, NULL, FALSE, TRUE)
  run <- function(deals, block, local = 12) {
    set.seed(5)
    joint_call(d, joint_control(d, 700, more = 0, grow = 0, deals = deals, block = block, local = local))
  }
  parents <- function(x) {
    s <- joint_samples(list(x))
    vapply(which(d$kind == 1L), function(j) mean(different_parents(s, j) > 1), 0)
  }
  without <- run(0, 5)
  with <- run(6, 5)
  expect_equal(without$proposed[without$move == "deal"], 0)
  expect_gt(with$accepted[with$move == "deal"], 200)
  expect_lt(max(abs(parents(with) - parents(without))), 0.12)
  expect_lt(max(abs(parents(run(6, 1)) - parents(without))), 0.12)          # (one allele at a time)
  near <- run(6, 5, 2)                                               # (only the nearest relatives of both lineages)
  expect_false(identical(near$loglik, with$loglik))
  expect_gt(near$accepted[near$move == "deal"], 200)
  expect_lt(max(abs(parents(near) - parents(without))), 0.12)
})

test_that("in the search for the first trees, a chain that stays behind continues from the best one", {
  # chain 1 is stuck at -100, chain 2 rises to 0
  quick <- function(i, round, from) {
    level <- if (is.null(from)) c(-100, -40)[i] else from$level
    if (level > -100) level <- min(0, level + 20)
    # (the log-likelihood alone would mislead: it is higher for more lineages)
    list(level = level, loglik = rep(-level, 8), density = rep(level, 8) + c(-0.5, 0.5))
  }
  said <- character()
  states <- list()
  run <- function(...) joint_search(quick, 2, 1L, 25, function(...) said <<- c(said, ...), save = function(s) states[[s$round]] <<- s, ...)
  x <- run()
  expect_true(x$done)
  expect_equal(x$level[, 1L], c(-100, -20))
  expect_equal(x$moved, 1L)                                         # once, and then it is as good as the other one
  expect_equal(vapply(x$chains, `[[`, 0, "level"), c(0, 0))
  expect_length(said, x$round)
  # after an interruption, the search goes on from the saved state and ends in the same way
  expect_equal(run(state = states[[2L]]), x)
  expect_equal(run(state = x), x)
  # with very many genomes, a round has several steps, and is continued within a round
  asked <- list()
  parts <- function(i, round, from, step, cycles) {
    asked[[length(asked) + 1L]] <<- c(i, round, step, cycles)
    done <- if (is.null(from)) 0 else from$done
    density <- rep(min(0, -100 + 10 * done), cycles)
    list(done = done + cycles, loglik = density, density = density, sample = seq_len(cycles), move = "a", proposed = 1, accepted = 1)
  }
  states <- list()
  run <- function(...) joint_search(parts, 1, 1L, 10, function(...) NULL, save = function(s) states[[length(states) + 1L]] <<- s, steps = 3L, ...)
  x <- run()
  ask <- do.call(rbind, asked)
  expect_equal(ask[1:4, ], rbind(c(1, 1, 4, 0), c(1, 1, 1, 3), c(1, 1, 2, 4), c(1, 1, 3, 3)))   # the first tree, and then the steps
  expect_true(x$done)
  expect_equal(x$chains[[1L]]$done, 10 * x$round)
  expect_length(x$chains[[1L]]$density, 10)                         # (one round)
  expect_null(x$part)
  for (k in c(1, 2, 3, 5)) expect_equal(run(state = states[[k]]), x)
  # a chain that is behind, but catches up quickly, is left alone; a slow one is not
  climb <- function(step) function(i, round, from) list(density = rep(if (i == 1L) 0 else min(0, -100 + step * (round - 1)), 4))
  expect_equal(joint_search(climb(30), 2, 1L, 25, function(...) NULL)$moved, 0L)
  expect_gt(joint_search(climb(15), 2, 1L, 25, function(...) NULL)$moved, 0L)
  # single rounds that are a little better by chance do not make it longer, but it goes on while the chains improve
  lucky <- function(step) function(i, round, from) list(density = rep(step * round + (if (i == 1L + round %% 2) 6 * round else -6 * round), 4))
  expect_equal(joint_search(lucky(0), 2, 1L, 25, function(...) NULL)$round, 6L)
  expect_equal(joint_search(lucky(5), 2, 1L, 25, function(...) NULL, rounds = 12L)$round, 12L)
  # it always ends
  expect_equal(joint_search(function(i, round, from) list(density = rep(100 * round, 4)), 2, 1L, 25, function(...) NULL, rounds = 5L)$round, 5L)
})

test_that("an analysis that is interrupted anywhere continues and gives the same result", {
  ex <- example_data()
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f))
  calls <- 0
  last <- Inf
  real <- joint_call
  preparation <- joint_belief
  prepared <- 0
  now <- FALSE
  local_mocked_bindings(
    many_genomes = function(d) TRUE, search_cycles = function(d) 5, search_steps = function(d) 3, part_cycles = function(d) 8,     # (as with very many genomes)
    joint_belief = function(...) { prepared <<- prepared + 1; now <<- TRUE; on.exit(now <<- FALSE); preparation(..., cycles = 200) },
    joint_call = function(d, control, from = NULL) {
      if (now) return(real(d, control, from))                     # (the preparation)
      calls <<- calls + 1
      if (calls > last) stop("interrupted")
      real(d, control, from)
    })
  run <- function(file = NULL, stop_after = Inf, ...) {
    calls <<- 0
    last <<- stop_after
    parent_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 20, precision = NULL, chains = 2, file = file, progress = FALSE, ...)
  }
  same <- function(x) x[setdiff(names(x), "call")]
  whole <- run()
  all <- calls
  expect_gt(all, 2 * (1 + 2 * 3) + 4 + 2 * 3)                     # two chains: first trees, two rounds or more in steps; four without data; cycles
  for (k in c(1, 6, all - 7, all - 5, all - 1)) {                # in the first trees, a round of the search, the chains without data, the cycles
    unlink(f)
    prepared <- 0
    expect_error(run(f, k), "interrupted")
    expect_equal(same(run(f)), same(whole))
    expect_equal(prepared, 1)                                     # the preparation was not repeated
    if (k > 1) expect_lt(calls, all) else expect_equal(calls, all)
    if (k == all - 5) expect_equal(calls, 6)                       # (finished chains without data were not calculated again)
  }
  # the file of another analysis is refused before the long preparation
  prepared <- 0
  expect_error(run(f, origin_prior = 0.3), "belongs to another analysis")
  expect_equal(prepared, 0)
})

test_that("the two parents of a polyploid are reported, also if both are relatives of the same hybrid", {
  # species 0 to 3: A, B, C, and H, a hybrid of A and B
  clades <- structure(list(0L, 1L, 2L, 3L, 0:3, c(0L, 3L), c(1L, 3L)), hybrid = rep(c(FALSE, TRUE), c(5, 2)))
  groups <- function(first, second) {
    n <- length(first)
    f <- parent_groups(data.frame(sample = rep(seq_len(n), 2), diploids = c(first, second)), n, clades, function(hit) length(hit) / n)
    vapply(f, function(x) paste(x$set, collapse = "+"), "")
  }
  set.seed(1)
  draw <- function(x, p) sample(rep(x, round(1000 * p)))
  # both next to H in a quarter of the samples: the second parent has only 0.75, and is not reported as found
  expect_equal(groups(rep(c("0", "3"), each = 500), rep(c("1", "3"), 500)), "0+3")
  expect_equal(sort(groups(draw(c("0", "3"), c(.7, .3)), draw(c("1", "3"), c(.8, .2)))), c("0+3", "1+3"))
  expect_equal(groups(draw(c("0", "0+1", "3"), c(.8, .12, .08)), draw(c("3", "2"), c(.6, .4))), c("0+3", "0+1+2+3"))
  one <- draw(c("0", "3", "1"), c(.05, .9, .05))                   # an autopolyploid: one parent, whatever group it is in
  expect_length(groups(one, one), 1)
  expect_equal(groups(rep("0", 1000), rep("2", 1000)), c("0", "2"))
})

test_that("without enough alleles of diploids, a round of the search is not divided", {
  d <- list(kind = c(0L, 0L, 0L, 1L), genomes = c(1L, 1L, 1L, 60L), loci = list(list(c(0L, 1L, 2L, 3L, 3L)), list(c(0L, 2L, 2L, 3L))))
  expect_gt(search_steps(d), 1)
  d$loci[[2L]][[1L]] <- c(0L, 2L, 3L, 3L)
  expect_equal(search_steps(d), 1)                                # (the warm-up needs the whole round)
})

test_that("the density of a sample contains the prior and the probability of the sources of the alleles", {
  set.seed(4)
  x <- probability_data("(((A:1,T_1:1):1,(B:1,T_2:1):1):1,O:3);", c(T = 4), 3, alleles = 1, more = 2)
  pre <- coal_prepare(x$trees, x$alleles, "O", run_options(list()), "consensus", 1e-5)
  d <- joint_data(pre$ctx, NULL, 1L, FALSE, TRUE)
  d$belief <- NULL
  a <- joint_call(d, joint_control(d, 50, more = 0))
  expect_length(a$density, 50)
  # two alleles at each of three loci: 2 ways to divide them between two genomes of one lineage, 1 between two lineages
  n <- tabulate(a$sample[a$species == which(d$names == "T") - 1L], 50)
  # the prior: 3 or 15 trees of the ingroup, exponential lengths, and two ways to number two lineages
  size <- vapply(a$tree, function(t) sum(ape::read.tree(text = t)$edge.length), 0, USE.NAMES = FALSE)
  expect_equal(a$density - a$loglik + size, ifelse(n == 1L, 3 * log(2) - log(3), log(2) - log(15)), tolerance = 1e-3)
  b <- join_chains(a, joint_call(d, joint_control(d, 10, more = 0), a))
  expect_length(b$density, 60)
  expect_length(thin_chain(b)$density, 30)
})

test_that("the density belongs to the sample, also after an exchange with a helper chain", {
  set.seed(4)
  x <- probability_data("((((A:1,T_1:.5):.3,(B:1,T_2:.5):.3):.3,C:1.5):1,O:3);", c(T = 6), 3, alleles = 1, more = 2)
  pre <- coal_prepare(x$trees, x$alleles, "O", run_options(list()), "consensus", 1e-5)
  d <- joint_data(pre$ctx, NULL, 1L, FALSE, TRUE)
  con <- joint_control(d, 40)
  d$belief <- joint_belief(d, con, 0.5, 0.5)
  a <- joint_call(d, con)
  changed <- 0
  for (i in 1:30) {
    a <- joint_call(d, replace(con, c("cycles", "focal", "free"), c(1, 10, 10)), a)
    changed <- changed + sum(a$exchanged > 0)
    b <- joint_call(d, replace(con, c("cycles", "focal", "free", "more", "parents"), c(1, 0, 0, 0, 0)), list(step = numeric(), state = a$state[1]))
    expect_identical(a$tree, b$tree)
    expect_equal(a$density, b$density, tolerance = 1e-8)
  }
  expect_gt(changed, 0)
})

test_that("leave_out and hybrids together", {
  set.seed(3)
  x <- probability_data("((((A:1,H_1:.3):.7,B:1.5):1,((C:.5,H_2:.3):.5,(D:.4,T_2:.4):.6):1):1,O:4);", c(T = 4L), 3, alleles = 1, more = 1)
  r <- parent_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 20, chains = 1, precision = NULL, seed = 1, hybrids = "H", leave_out = TRUE)
  expect_s3_class(r$leave_out, "data.frame")
  expect_true("T" %in% r$leave_out$polyploid)
})

test_that("standard errors come from the autocorrelation, within and between chains", {
  set.seed(3)
  chain <- rep(1:4, each = 1000)
  expect_equal(independent_draws(stats::rnorm(4000), chain), 4000, tolerance = 0.15)
  # autoregressive: the variance of the mean is (1 + a) / (1 - a) times larger
  x <- as.vector(replicate(4, stats::arima.sim(list(ar = 0.9), 1000)))
  expect_equal(independent_draws(x, chain), 4000 / 19, tolerance = 0.35)
  # chains that do not agree at all: not more draws than chains
  expect_lt(independent_draws(rep(c(0, 1, 0, 1), each = 1000) + stats::rnorm(4000, 0, 0.1), chain), 10)
  p <- share_of(which(rep(c(0, 1, 0, 1), each = 1000) == 1), chain)
  expect_equal(p[1L], 0.5)
  expect_gt(p[2L], 0.15)
  expect_equal(share_of(integer(), chain), c(0, 0))
})

test_that("several outgroups, several trees per locus and leaving out loci", {
  set.seed(14)
  x <- probability_data("((((A:.5,P_1:.5):1,(B:.5,P_2:.5):1):1,C:2.5):2,(O:2,U:2):2.5);", c(P = 4L), 4)
  sets <- tree_sets(stats::setNames(lapply(names(x$trees), function(l) structure(list(x$trees[[l]], x$trees[[l]]), class = "multiPhylo")), names(x$trees)))
  for (s in c("consensus", "average")) {
    r <- fixed_probabilities(sets, x$alleles, outgroup = c("O", "U"), cycles = 30, chains = 2, sets = s, leave_out = s == "average")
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
  f <- function(...) fixed_probabilities(ex$trees, ex$alleles, outgroup = "O", ...)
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
  part <- vapply(r$of[[1L]], function(q) {
    q <- which(owner == q)
    have <- lapply(mine, function(v) { x <- climb(v, q); if (all(intersect(x, among) %in% same)) intersect(x, q) })
    length(unique(unlist(have))) / length(q)
  }, 1)
  c(alone && any(part == 1), min(vapply(r$of[[1L]], function(q) sum(owner == q), 1L)), alone * max(part))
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
  now <- lapply(seq_len(s$n), function(i) vapply(seq_len(nrow(r)), function(k) relation_in_tree(s$tree[i], d, r[k, ]), numeric(3)))
  whole <- do.call(rbind, lapply(now, function(m) m[1L, ]))
  expect_equal(whole, s$whole * 1)
  expect_equal(do.call(rbind, lapply(now, function(m) m[2L, ])), s$size * 1)
  expect_equal(do.call(rbind, lapply(now, function(m) m[3L, ])), s$part)
  expect_true(any(s$part > 0 & s$part < 1))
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

test_that("one cross that explains all genomes: recognised, and as probable as wanted", {
  # the rules are the same as in possible_crosses()
  p <- 2:12
  key <- function(a, b) paste(pmax(a, b), pmin(a, b))
  for (child in 3:22) {
    x <- possible_crosses(p, child)
    listed <- outer(p, p, key)
    listed[] <- listed %in% key(x$parent_1, x$parent_2)
    mode(listed) <- "logical"
    expect_equal(outer(p, p, one_cross, child = child), listed)
  }
  set.seed(18)
  x <- probability_data("(((A:1,(T:.5,(X:.3,Z:.3):.2):.5):1,(B:1,(Y:.5,U:.5):.5):1):2,O:4);", c(T = 4L, U = 4L, X = 6L, Y = 8L, Z = 5L), 2)
  d <- joint_data(coal_prepare(x$trees, x$alleles, "O", run_options(list(cores = 1L)), "consensus", 1e-5)$ctx, NULL, NULL, FALSE, TRUE)
  r <- d$relations
  # (a tetraploid has no polyploid parent, and a hexaploid only three genomes)
  expect_setequal(d$names[r$child[r$what == "single"]], c("Y", "Z"))
  con <- joint_control(d, 100)
  # the same answers from the tables of the parents
  one <- function(s, j) {
    t <- polyploid_draws(s, d, j)$table
    poly <- t$type %in% c("polyploid", "polyploids")
    t$parent <- ifelse(poly, t$label, t$diploids)
    x <- possible_crosses(d$ploidy, d$ploidy[j])
    fits <- key(x$parent_1, x$parent_2)
    vapply(split(data.frame(parent = t$parent, poly = poly), factor(t$sample, seq_len(s$n))), function(y) {
      y <- unique(y)
      if (!any(y$poly) || nrow(y) > 2L) return(FALSE)
      level <- Map(function(q, poly) if (poly) unique(d$ploidy[d$names %in% strsplit(sub("^relative of ", "", q), " + ", fixed = TRUE)[[1L]]]) else 2L, y$parent, y$poly)
      # (a relative of several polyploids is only a parent here if all have the same ploidy)
      if (any(lengths(level) > 1L)) return(FALSE)
      level <- unlist(level)
      key(level[1L], level[length(level)]) %in% fits
    }, NA)
  }
  s <- joint_samples(list(joint_prior(d, con, 4000)), 0)
  for (j in match(c("Y", "Z"), d$names)) {
    now <- s$whole[, r$what == "single" & r$child == j] == 1L
    expect_equal(unname(one(s, j)), now)
    expect_true(any(now) && !all(now))
  }
  # after tuning, the prior is what was asked for: 0.5 for a polyploid parent, and in 3 of 4 of these cases one cross
  probability <- function(d, cross) {
    d$belief <- joint_belief(d, con, 0.5, 0.5, cross)
    s <- joint_samples(list(joint_prior(d, con, 40000)), 0.02)
    r <- d$relations
    t(vapply(unique(r$child[r$what == "single"]), function(j) {
      c(any = mean(rowSums(s$whole[, r$child == j & r$what %in% c("any", "parent"), drop = FALSE]) > 0),
        single = mean(s$whole[, r$child == j & r$what == "single"]))
    }, numeric(2)))
  }
  new <- probability(d, 0.75)
  expect_lt(max(abs(new[, "any"] - 0.5)), 0.05)
  expect_lt(max(abs(new[, "single"] - 0.375)), 0.05)
  # without the rule, it is rarer
  old <- probability(d, 0)
  expect_lt(max(abs(old[, "any"] - 0.5)), 0.05)
  expect_true(all(old[, "single"] < new[, "single"] - 0.05))
  # with a single candidate, and with high ploidies, where one cross is extremely rare among all trees
  only <- function(ploidy) {
    k <- as.integer(ploidy > 2)
    d <- list(names = seq_along(k), taxa = seq_along(k), taxon = seq_along(k), kind = k, ploidy = as.integer(ploidy), genomes = genomes_of(as.integer(ploidy)),
              per = rep(1L, length(k)), outgroup = 1L, loci = list(), start = mcmc_start(length(k)))
    d$relations <- joint_relations(d)
    d
  }
  one <- probability(only(c(2, 2, 2, 2, 4, 8)), 0.75)
  expect_lt(max(abs(one[, "any"] - 0.5)), 0.05)
  expect_lt(max(abs(one[, "single"] - 0.375)), 0.05)
  high <- probability(only(c(2, 2, 2, 2, 2, 2, 10, 12, 22)), 0.75)
  expect_lt(max(abs(high[, "any"] - 0.5)), 0.12)
  expect_lt(max(abs(high[, "single"] - 0.375)), 0.15)
})

test_that("accessions of a species with one and with two origins", {
  f <- function(newick) {
    set.seed(16)
    x <- accession_data(newick, 10)
    fixed_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 80, chains = 2)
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
  r <- fixed_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 80, chains = 2)
  s <- r$scenarios[r$scenarios$polyploid == "P", ]
  expect_equal(s$parents[1L], "D x Q")
  expect_equal(s$cross[1L], "4x x 2x")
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
  r <- fixed_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 80, chains = 2)
  expect_gt(r$origin$from_polyploid[r$origin$polyploid == "P"], 0.8)
  expect_equal(r$origin$from_polyploid[r$origin$polyploid == "Q"], 0)
  l <- r$links[r$links$polyploid == "P", ]
  expect_true(all(c("Q + R", "D") %in% l$parent))
  expect_equal(l$type[l$parent == "Q + R"], "polyploids")
  expect_equal(r$groups_of[["Q + R"]], c("Q", "R"))
  s <- r$scenarios[r$scenarios$polyploid == "P", ]
  expect_match(s$cross[s$parents == "D x (Q + R)"], "4x x 2x")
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
  single <- 0L
  for (i in utils::head(some, 700L)) {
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
    # those without a genome that the parent had (no lineage with one of the same closest diploids) cannot descend from it
    near <- function(v) repeat { v <- up(v); b <- own[below(v)]; if (any(d$kind[b] != 1L)) return(unique(b[d$kind[b] != 1L])) }
    need <- lapply(best$leaf, near)
    can <- Filter(function(q) { own_near <- lapply(which(own == match(q, d$names)), near); all(vapply(need, function(n) any(vapply(own_near, function(z) any(z %in% n), TRUE)), TRUE)) }, best$taxa)
    if (!length(can)) can <- best$taxa
    single <- single + (length(can) == 1L)
    expect_equal(unique(row$label[row$type == "polyploids"]), if (length(can) == 1L) paste("relative of", can) else paste(can, collapse = " + "))
    expect_setequal(leaf[row$type == "polyploids"], best$leaf)
  }
  expect_gt(single, 5L)
})

test_that("a polyploid without one of the genomes of the parent is not named as its descendant", {
  # Q = A x B, R = B x C; P = D x a relative of Q: next to Q in A, but older than the split of Q and R in B
  set.seed(23)
  x <- probability_data("((((A:1,(Q_1:.2,P_1:.2):.8):1,(B:1,((Q_2:.2,R_1:.2):.4,P_2:.6):.4):1):1,((C:.5,R_2:.5):1.5,(D:.5,P_3:.5):1.5):1):1,O:5);", c(Q = 4L, R = 4L, P = 6L), 12)
  r <- fixed_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 80, chains = 2)
  l <- r$links[r$links$polyploid == "P", ]
  expect_false("Q + R" %in% l$parent[l$probability > 0.05])
  expect_gt(l$probability[l$parent == "relative of Q"], 0.5)
  expect_equal(l$type[l$parent == "relative of Q"], "polyploids")
  expect_identical(r$groups_of[["relative of Q"]], "Q")
  s <- r$scenarios[r$scenarios$polyploid == "P", ]
  expect_equal(s$parents[1L], "D x (relative of Q)")
  expect_match(s$cross[1L], "4x x 2x", fixed = TRUE)
  # with Q itself, it is one group
  g <- r$polyploid_groups[r$polyploid_groups$polyploid == "P", ]
  expect_identical(g$group, "Q")
  expect_gte(g$probability, l$probability[l$parent == "relative of Q"])
  expect_output(print(r), "relative of Q +[(]not sampled[)]")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  for (what in c("floors", "parents", "network", "tree")) expect_invisible(plot(r, what))
  grDevices::dev.off()
  unlink(f)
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
  r <- fixed_probabilities(x$trees, x$alleles, outgroup = "O", hybrids = TRUE, cycles = 60, chains = 2)
  l <- layout_floors(r, min = 0.3)
  expect_setequal(l$tree$label, c("al_1", "al_2", "C", "D", "O"))
  expect_setequal(l$links$from, c("al_1", "al_2"))
  # errors that explain themselves
  y <- probability_data("((A:1,(B:.5,P_1:.5):.5,P_2:.7):2,O:4);", c(P = 4L), 2)
  expect_error(fixed_probabilities(y$trees, y$alleles, "O", hybrids = TRUE), "at least three diploid species")
  y <- probability_data("((A:1,(X:.5,P_1:.5):.5,P_2:.7):2,O:4);", c(P = 4L), 2)
  y$alleles$species[y$alleles$species == "X"] <- "P_2"
  y$alleles$accession[y$alleles$accession == "X"] <- "P_2"
  expect_error(fixed_probabilities(y$trees, y$alleles, "O"), "rename the accession or the species")
})

test_that("few diploids, names, and the tree that is shown", {
  expect_equal(possible_parents(list(kind = c(0L, 0L, 0L, 1L))), 3L)        # O and two others
  expect_equal(possible_parents(list(kind = c(0L, 0L, 2L, 1L))), 3L)        # A, H, and both
  expect_equal(possible_parents(list(kind = c(0L, 0L, 0L, 2L, 1L))), 7L)
  set.seed(19)
  x <- probability_data("(((A:1,P_1:1):1,(B:1,P_2:1):1):2,O:4);", c(P = 8L), 5)
  r <- fixed_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 60, chains = 2)
  expect_equal(r$n_parents$prior[4L], 0)
  expect_true(all(abs(r$n_parents$prior[1:3] - 1 / 3) < 0.1))
  one <- x$alleles[x$alleles$species != "B", ]
  trees <- structure(lapply(x$trees, function(t) ape::keep.tip(t, intersect(t$tip.label, one$allele))), class = "multiPhylo")
  expect_error(fixed_probabilities(trees, one, outgroup = "O", cycles = 20), "At least two diploid species")
  y <- probability_data("(((A:1,P_1:1):1,(B:1,P_2:1):1,C:2):2,O:4);", c(P = 4L), 2)
  y$alleles$species[y$alleles$species == "B"] <- y$alleles$accession[y$alleles$accession == "B"] <- "A_1"
  expect_error(fixed_probabilities(y$trees, y$alleles, outgroup = "O", cycles = 20, hybrids = "A"), "rename it")
  # the tree has the most probable parents
  ex <- example_data()
  for (seed in 1:3) {
    r <- fixed_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 60, chains = 2, seed = seed)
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

test_that("no tree is refused for its size, and few states are nearly enough", {
  set.seed(5)
  x <- probability_data("(((A:1,T_1:1):1,(B:1,T_2:1):1):1,O:3);", c(T = 4), 4, alleles = 2, more = 3)
  pre <- coal_prepare(x$trees, x$alleles, "O", run_options(list()), "consensus", 1e-5)
  d <- joint_data(pre$ctx, NULL, 2L, FALSE, TRUE)
  i <- which(d$kind == 1L)
  first <- joint_call(d, joint_control(d, 40))
  for (states in c(20, 1000)) {
    set.seed(1)
    a <- matrix(joint_call(d, joint_control(d, 40, max_states = states))$limits, 4L)
    expect_identical(dim(a), c(4L, length(d$names) + 1L))
    expect_identical(sum(a[c(2, 4), ]), 0)
    # without the first quarter: 30 cycles, in each of them twice 10 changes of the polyploid (focus() for all its
    # lineages, and for two of them in couples(); some changes are impossible anyway)
    expect_identical(a[1, i], 60)
    expect_true(a[3, i] > 300 && a[3, i] <= 600)
    expect_true(all(a[, which(d$kind == 0L)] == 0))
  }
  # likelihoods of the last trees: nearly exact, few states, very few
  species <- c(unname(d[c("kind", "genomes", "ploidy", "per")]), list(d$taxon - 1L, engine_relations(d$relations)), list(d$belief))
  value <- function(eps, states) colSums(.Call(C_coal_values, d$loci, species, unname(d$start), joint_control(d, 1, rough_eps = eps, rough_states = states), first$state)[1:4, ])
  exact <- value(1e-6, 1e6)
  expect_lt(max(abs(value(0.1, 2000) - exact)), 0.5)
  expect_lt(max(abs(value(0.3, 300) - exact)), 1.5)
  expect_true(all(is.finite(value(0.9, 1)) & value(0.9, 1) <= exact + 1e-6))
})

test_that("a gene tree can be as unresolved as it wants", {
  # (a node with 36 branches, 16 of them with more than one allele)
  star <- ape::read.tree(text = paste0("((", paste0("A_", 1:20, collapse = ","), ",", paste0("(T_", 1:16, ",B_", 1:16, ")", collapse = ","), "),O_1);"))
  al <- star$tip.label
  sp <- sub("_.*", "", al)
  tab <- data.frame(locus = "a", allele = al, species = sp, accession = sp, ploidy = ifelse(sp == "T", 32L, 2L))
  g <- structure(list(a = star), class = "multiPhylo")
  d <- joint_data(coal_prepare(g, tab, "O", run_options(list(cores = 1L)), "consensus", 1e-5)$ctx, NULL, NULL, FALSE, TRUE)
  local_seed(1)
  x <- joint_call(d, joint_control(d, 2, grow = 0, more = 0, warm = 0))
  expect_true(all(is.finite(x$loglik)))
  expect_null(skipped_note(lost_changes(list(x), d$names)))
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
    r <- fixed_probabilities(x$trees, x$alleles, outgroup = "O", hybrids = TRUE, cycles = 20, chains = 2, seed = seed)
    expect_identical(any(grepl("^hybrids: ", r$notes)), any(r$hybrids$error > 0.05))
  }
})

test_that("a locus that has only alleles of one polyploid is no obstacle", {
  set.seed(1)
  sp <- ape::read.tree(text = "((((A:.6,X_1:.6):.3,B:.9):.4,((C:.4,X_2:.4):.5,D:.9):.4):.6,O:2);")
  g <- simulate_gene_trees(sp, 3, c(A = 2, X_1 = 3, B = 2, C = 2, X_2 = 3, D = 2, O = 1)[sp$tip.label])
  tab <- do.call(rbind, lapply(names(g), function(l) {
    t <- g[[l]]$tip.label
    s <- sub("_.*", "", t)
    data.frame(locus = l, allele = t, species = s, accession = ifelse(s == "X", paste0("X", sub(".*a", "", t)), s), ploidy = ifelse(s == "X", 4L, 2L))
  }))
  tab <- tab[tab$locus != "g3" | tab$species == "X", ]
  g <- structure(lapply(names(g), function(l) ape::keep.tip(g[[l]], tab$allele[tab$locus == l])), names = names(g), class = "multiPhylo")
  r <- fixed_probabilities(g, tab, outgroup = "O", pool_accessions = TRUE, cycles = 20, chains = 1)
  expect_equal(r$origin$auto + r$origin$allo, 1)
  # (the same for the alleles of a possible hybrid)
  tab$ploidy <- 2L
  tab$accession <- tab$species
  y <- probability_data("((((A:.6,X_1:.6):.3,B:.9):.4,((C:.4,X_2:.4):.5,D:.9):.4):.6,O:2);", c(X = 4), 1)
  y$alleles$locus <- "g4"
  y$alleles$species[y$alleles$species == "X"] <- y$alleles$accession[y$alleles$accession == "X"] <- "P"
  r <- fixed_probabilities(structure(c(unclass(g), list(g4 = y$trees[[1L]])), class = "multiPhylo"), rbind(tab, y$alleles), outgroup = "O", hybrids = "X", cycles = 20, chains = 1)
  expect_true(r$hybrids$hybrid >= 0 && r$hybrids$hybrid <= 1)
})

test_that("a possible hybrid gets, loses and moves its second lineage with all its alleles", {
  # without data: still the prior, almost only by these changes
  few <- function(prior, cycles, blend, pairs, block = 1) c(0, 1e-6, 2e6, 8, 0.3, prior, cycles, 1, 1, 10, 0, block, 0, 1, 0, 1, 1e-6, 2e6, 0, 0, 0, 0, 1, 1, 1, pairs, 1, 12, blend)
  sp <- mcmc_species(c(0, 0, 0, 2, 1), c(1, 1, 1, 1, 2), c(2, 2, 2, 2, 4))
  n <- 20000
  set.seed(1)
  for (k in list(c(6, 0), c(0, 4))) {
    x <- .Call(C_coal_mcmc, list(), sp, mcmc_start(5L), few(1, n, k[1L], k[2L]))
    two <- tabulate(x$sample[x$species == 3L], n) == 2
    expect_equal(mean(two), 0.3, tolerance = 0.06)
    expect_equal(mean(x$amount[x$species == 3L & x$amount < 1] < 0.25), 0.25, tolerance = 0.08)
    expect_gte(sum(x$accepted[grepl(if (k[1L]) "all alleles" else "advice$|lineages? of a hybrid to|places of a hybrid$|shares", x$move)] > 500), 5)
  }
})

test_that("data that come from the prior lead back to the prior, with all changes of a hybrid", {
  # A history from the prior, gene trees on it, and some changes with these data: the result must
  # follow the prior again. (Several alleles per locus; also loci with one or none of the hybrid.)
  few <- function(prior, cycles, blend, pairs, focal, local = 12)
    c(0, 1e-6, 2e6, 8, 0.3, prior, cycles, 1, focal, 10, 0, 2, 0, 1, 0, 1, 1e-6, 2e6, 0, 0, 0, 0, 1, 1, 1, pairs, 1, 12, blend, 0, 1, 0, 0, 0, local)
  sp <- mcmc_species(c(0, 0, 0, 0, 2), rep(1, 5), rep(2, 5))
  numbers <- list(c(1, 1, 1, 1, 3), c(0, 1, 1, 1, 2), c(1, 1, 0, 1, 1), c(1, 1, 1, 0, 0))
  start <- mcmc_start(5L)
  set.seed(1)
  for (moves in list(c(6, 0, 12), c(0, 3, 12), c(6, 0, 2))) {
    n <- 700
    state <- list()
    before <- after <- numeric(n)
    for (i in seq_len(n)) {
      p <- .Call(C_coal_mcmc, list(), sp, c(start, if (i > 1) list(numeric(), state)), few(1, 15, 0, 0, 10))
      h <- p$sample == 15 & p$species == 4L
      share <- replace(c(0, 0), p$source[h] + 1L, p$amount[h])
      tree <- ape::read.tree(text = p$tree[15L])
      z <- list()
      loci <- lapply(numbers, function(k) {
        s <- rep(0:4, k)
        y <- ifelse(s == 4L, as.integer(stats::runif(length(s)) < share[2L]), 0L)
        slot <- s + y
        t <- coal_tree(unclass(simulate_gene_trees(tree, 1L, stats::setNames(vapply(tree$tip.label, function(k) sum(slot == k), 1L), tree$tip.label)))[[1L]])
        z <<- c(z, list(y))
        list(s, rep(0L, length(s)), list(list(t$parent, match(t$tips, paste0(slot, "_a", stats::ave(slot, slot, FUN = seq_along))) - 1L)), 1)
      })
      state <- p$state
      state[[1L]][7:8] <- list(integer(length(loci)), as.integer(unlist(z)))
      y <- .Call(C_coal_mcmc, loci, sp, c(start, list(numeric(), state)), few(0, 2, moves[1L], moves[2L], 1, moves[3L]))
      before[i] <- sum(h) == 2
      after[i] <- sum(y$sample == 2 & y$species == 4L) == 2
      state <- y$state
      state[[1L]][7:8] <- list(integer(), integer())
    }
    change <- after - before
    expect_gt(mean(change != 0), 0.1)
    expect_lt(abs(mean(change)) / (stats::sd(change) / sqrt(n)), 3.5)
    expect_lt(abs(mean(after) - 0.3) / sqrt(0.21 / n), 3.5)
  }
})

test_that("with many genomes, loci_needed() has two chains that search for good trees first", {
  ex <- example_data()
  r <- fixed_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 20, chains = 1)
  local_mocked_bindings(many_genomes = function(d) TRUE)
  run <- joint_run
  used <- NULL
  local_mocked_bindings(joint_run = function(...) { x <- run(...); used <<- c(used, length(x$chains), nrow(x$search$level)); x })
  l <- loci_needed(r, loci = 3, replicates = 1, cycles = 20)
  expect_equal(used, c(2L, 2L))
  expect_true(l$type >= 0 && l$type <= 1)
})

test_that("the prior does not depend on the seed", {
  ex <- example_data()
  r <- lapply(1:2, function(seed) fixed_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 20, chains = 1, seed = seed))
  expect_identical(r[[1L]]$model$data$belief, r[[2L]]$model$data$belief)
  expect_false(identical(r[[1L]]$loglik, r[[2L]]$loglik))
})

test_that("related polyploids that cannot be told apart as parents have a common probability", {
  # Q and R are sister species, and the 6x comes from their ancestor and C
  set.seed(4)
  x <- probability_data("((((A:1,((Q_1:.2,R_1:.2):.1,P_1:.3):.7):.5,B:1.5):.5,((C:.5,P_2:.5):.5,D:1):1):1,O:4);", c(Q = 4L, R = 4L, P = 6L), 6)
  r <- fixed_probabilities(x$trees, x$alleles, outgroup = "O", cycles = 60, chains = 2)
  g <- r$polyploid_groups[r$polyploid_groups$polyploid == "P", ]
  expect_identical(g$group, "Q + R")
  l <- r$links[r$links$polyploid == "P" & r$links$parent %in% c("Q", "R", "Q + R", "relative of Q", "relative of R"), ]
  expect_gte(g$probability, max(l$probability))
  expect_lte(g$probability, sum(l$probability) + 1e-9)
  # the same from the samples: P has a direct parent among these
  s <- r$model$samples
  d <- r$model$data
  t <- s$table[s$table$species == match("P", d$names), ]
  q <- match(c("Q", "R"), d$taxa) - 1L
  hit <- vapply(split_ids(t$direct), function(i) length(i) > 0 && all(i %in% q), TRUE)
  expect_equal(g$probability, length(unique(t$sample[hit])) / s$n)
  expect_output(print(r), "in total: one of Q, R, or their ancestor")
  # groups with a common member are one group; rare ones do not count
  l <- data.frame(parent = c("a + b", "b + c", "e + f", "a"), type = c(rep("polyploids", 3), "polyploid"), probability = c(0.3, 0.2, 0.04, 0.5))
  expect_identical(polyploid_families(l, list("a + b" = 1:2, "b + c" = 2:3, "e + f" = 5:6), list(taxa = letters)), list(1:3))
})

test_that("the way of a chain to good trees is not used", {
  set.seed(1)
  noise <- function(n) as.numeric(stats::arima.sim(list(ar = 0.5), n))
  # chains that were good from the start: only the first quarter
  expect_identical(chain_start(list(noise(400), noise(400))), 0.25)
  # one of two arrives after 55%, or both change until then
  expect_equal(chain_start(list(noise(400), noise(400) - 50 * (1:400 <= 220))), 0.55)
  expect_equal(chain_start(list(noise(400) - pmax(0, 220 - 1:400), noise(400) - pmax(0, 220 - 1:400))), 0.55)
  # chains that never agree do not become better if less is used
  expect_identical(chain_start(list(noise(400), noise(400) - 50)), 0.25)
  # without likelihoods (prior only), and in very short chains
  expect_identical(chain_start(list(rep(0, 400))), 0.25)
  expect_identical(chain_start(list(noise(20))), 0.25)
  # judged by the complete density: the log-likelihood also changes with the number of lineages
  x <- list(loglik = noise(400) - 50 * (1:400 <= 220), density = noise(400), sample = 1:400, species = rep(0L, 400), source = rep(0L, 400))
  x[c("amount", "own", "other", "diploids", "direct", "any", "tree", "backbone", "origin", "whole", "size", "part")] <- list(rep(1L, 400))
  expect_identical(joint_samples(list(x, x))$n, 600)
  # every sample is used once, with the right numbers
  d <- list(sample = rep(1:40, each = 2), species = rep(3:4, 40), source = rep(0L, 80), amount = rep(1, 80), own = rep(1, 80), other = rep(NA_real_, 80),
            diploids = rep("0", 80), direct = rep("", 80), any = rep("", 80), tree = as.character(1:40), backbone = rep("", 40), loglik = c(rep(-500, 24), noise(16)),
            origin = rep(1L, 40), whole = 1:40, size = 1:40, part = 1:40)
  s <- joint_samples(list(d), 0.6)
  expect_identical(s$tree, as.character(25:40))
  expect_equal(s$table$sample, rep(1:16, each = 2))
  expect_identical(as.integer(s$whole[, 1]), 25:40)
})

test_that("a note says for which direct parents the chains do not agree", {
  o <- data.frame(error = 0.01)
  p <- data.frame(error = 0.02)
  l <- data.frame(polyploid = c("P", "P", "Q", "R"), parent = c("A", "S", "S", "B"), probability = c(0.5, 0.4, 0.3, 0.01), error = c(0.1, 0.2, 0.15, 0.3))
  n <- agreement_note(o, p, NULL, 0.02, l)
  expect_length(n, 1)
  expect_match(n, "direct parents of P, Q (standard error up to 0.20, for S as a parent of P)", fixed = TRUE)
  expect_match(n, "max_cycles", fixed = TRUE)
  expect_null(agreement_note(o, p, NULL, 0.02, l[4, ]))
  expect_null(agreement_note(o, p, NULL, 0.02, l[0, ]))
  expect_null(agreement_note(o, p, NULL, 0.02, transform(l[1:2, ], error = NA_real_)))
  expect_match(agreement_note(data.frame(error = 0.2), p, NULL, NULL, l), "the chains do not agree well yet (standard error up to 0.20)", fixed = TRUE)
  # (if both are uncertain, the larger error of the direct parents is not left out)
  expect_match(agreement_note(data.frame(error = 0.1), p, NULL, NULL, l), "up to 0.10, and up to 0.20 for the direct parents, here S as a parent of P)", fixed = TRUE)
})

test_that("notes name doubtful hybrids: few alleles from one parent, or parents of each other", {
  h <- data.frame(species = c("A", "B", "C", "D"), hybrid = c(1, 0.9, 0.2, 0), share = c("0.89 : 0.11", "0.40 : 0.60", "0.05 : 0.95", ""),
                  loci = c("9 : 3", "7 : 2", "2 : 9", ""),
                  parents = c("B x E", "A x C + E", "B x D", ""))
  expect_match(doubtful_hybrids_note(h, loci = 9L), "second parent of A (11%, at 3 of 9 loci), B (40%, at 2 of 9 loci). Errors", fixed = TRUE)
  # (with few loci, two of them are not a small number)
  expect_match(doubtful_hybrids_note(h, loci = 4L), "second parent of A (11%, at 3 of 4 loci). Errors", fixed = TRUE)
  expect_null(doubtful_hybrids_note(h[2:4, ]))
  expect_null(doubtful_hybrids_note(NULL))
  l <- data.frame(species = c("A", "B", "B", "C"), parent = c("B", "A", "C", "B"), type = "species", probability = c(1, 0.9, 0.9, 0.2))
  n <- doubtful_hybrids_note(h[2:1, ], l)
  expect_length(n, 2)
  expect_match(n[2], "(A and B). Perhaps", fixed = TRUE)
  expect_null(doubtful_hybrids_note(h[2:4, ], l[2:4, ]))
  # a parent that is an ancestor of most species
  h$parents[2:3] <- "A x A + C + D + E"
  expect_match(doubtful_hybrids_note(h, diploids = 6), "one parent of B is no particular species", fixed = TRUE, all = FALSE)
  expect_length(doubtful_hybrids_note(h, diploids = 6), 2)
  expect_null(doubtful_hybrids_note(h[2:4, ], diploids = 8))
})
