# assign_homoeologs() with the built-in engine
ex <- example_data()
sg <- function(v) paste(sort(unlist(strsplit(v, ","))), collapse = ",")
subgenome_sets <- function(r) unname(sort(as.vector(tapply(r$pairings$alleles, r$pairings$subgenome, sg))))
published <- local({
  t1 <- "T4g1,T3g1,T4g2,T3g2,T4g3,T3g3,T3g4,T4g4,T3g5,T4g5,T2g6,T1g6,T3g7,T4g7,T3g8,T4g8,T3g9,T4g9,T3g10,T4g10"
  all_T <- paste0("T", rep(1:4, 10), "g", rep(1:10, each = 4))
  sort(c(sg(t1), sg(paste(setdiff(all_T, strsplit(t1, ",")[[1]]), collapse = ","))))
})

test_that("the example gives the published result", {
  r <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "O")
  expect_s3_class(r, "polyploid_mdc")
  expect_equal(r$settings$method, "permutation")
  expect_equal(r$settings$engine, "native")
  expect_equal(r$extra_lineages, 33)
  expect_equal(sum(r$mul_tree$edge.length), 33)
  expect_equal(subgenome_sets(r), published)
  expect_equal(nrow(r$step1), 30)
  expect_equal(nrow(r$step2), 512)
  expect_equal(r$ties$n_tied, 2)
  expect_equal(r$ties$step, "step2")
  expect_equal(tree_key(r$mul_tree), tree_key(ape::read.tree(text = "(O,(C,((B,T_1),(A,T_2))));")))
  expect_true(ape::is.rooted(r$mul_tree))
  expect_identical(r$notes, character(0))
})

test_that("both engines score the example's candidates alike", {
  # step 1 and 2 of PhyloNet 3.8.2 from the stored output, same candidate order
  r <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "O")
  s1 <- parse_phylonet_output(readLines(fixture("pn382", "T_step1.txt")), 30)$extra_lineages
  s2 <- parse_phylonet_output(readLines(fixture("pn382", "T_step2.txt")), 512)$extra_lineages
  # step 1 differs at two loci, but not in the choice: at g3 PhyloNet's tree is
  # not rooted on the outgroup (one extra lineage more if it is), at g8
  # PhyloNet misses the best tree of two candidates
  differ <- r$step1$extra_lineages != s1
  expect_equal(unique(r$step1$locus[differ]), c("g3", "g8"))
  expect_equal(r$step1$extra_lineages[r$step1$locus == "g3"], s1[r$step1$locus == "g3"] + 1)
  expect_true(all(r$step1$extra_lineages[r$step1$locus == "g8"] <= s1[r$step1$locus == "g8"]))
  first <- function(x) tapply(x, r$step1$locus, which.min)
  expect_equal(first(r$step1$extra_lineages), first(s1))
  expect_equal(r$step2$extra_lineages, s2)
})

test_that("the search method finds the same solution", {
  r <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "O", method = "search")
  expect_equal(r$extra_lineages, 33)
  expect_equal(nrow(r$step1), 0)
  expect_equal(r$search$accession, "T")
  expect_equal(r$search$best_score, 33)
  expect_gte(r$search$starts_at_best, 5)          # of 10
  expect_true(all(polyploid_origins(r)$origin == "allo"))
})

test_that("the search equals trying everything", {
  # all assignments of a tetraploid at three loci (3 pairings x 2 orders each)
  for (seed in 1:3) {
    d <- simulated_data("(O:3,((A:0.5,T_1:0.5):0.3,(B:0.6,(C:0.5,T_2:0.5):0.1):0.2):2.2);", 3, 4L, seed = seed)
    r <- assign_homoeologs(d$trees, d$alleles, "O", method = "search")
    tab <- d$alleles
    al <- lapply(names(d$trees), function(l) tab$allele[tab$locus == l & tab$accession == "T"])
    pairs <- utils::combn(4, 2)
    dip <- c("A", "B", "C", "O")
    # allele names are the same at all loci here: one row per locus and allele
    trees <- Map(function(t, l) { t$tip.label <- paste(l, t$tip.label); t }, unclass(d$trees), names(d$trees))
    enc <- encode_trees(trees, paste(tab$locus, tab$allele))
    g <- expand.grid(1:6, 1:6, 1:6)
    g <- g[g[[1]] <= 3, ]                                    # labels are symmetric
    best <- min(apply(g, 1, function(k) {
      sp <- match(tab$accession, dip)
      for (l in 1:3) {
        w <- tab$locus == names(d$trees)[l] & tab$accession == "T"
        sp[w] <- ifelse(tab$allele[w] %in% al[[l]][pairs[, k[l]]], 5L, 6L)
      }
      engine_mdc(enc, sp, c(dip, "T_1", "T_2"), outgroup = 4L)$score
    }))
    expect_equal(r$extra_lineages, best)
  }
})

test_that("results are reproducible, on any number of cores, and leave R's generator alone", {
  d <- simulated_data("(O:3,((A:0.5,T_1:0.5):0.3,(B:0.6,(C:0.5,T_2:0.5):0.1):0.2):2.2);", 4, 4L)
  set.seed(11); a <- stats::runif(1)
  set.seed(11)
  r1 <- assign_homoeologs(d$trees, d$alleles, "O", method = "search")
  expect_equal(stats::runif(1), a)
  r2 <- assign_homoeologs(d$trees, d$alleles, "O", method = "search", cores = 2)
  r1$settings$call <- r2$settings$call <- NULL
  expect_equal(r1, r2)
})

test_that("an odd ploidy leaves one allele of a pair missing", {
  d <- simulated_data("(O:9,((A:1,T_1:1):3,(B:1,T_2:1):3):5);", 6, 3L,
                      alleles = c(O = 2, A = 2, B = 2, T_1 = 2, T_2 = 1))
  r <- assign_homoeologs(d$trees, d$alleles, "O")
  n <- table(lengths(strsplit(r$pairings$alleles, ",")))
  expect_equal(as.vector(n[c("1", "2")]), c(6, 6))
  expect_setequal(polyploid_origins(r)$closest_diploids, c("A", "B"))
})

test_that("a dodecaploid is assigned by the search", {
  st <- "(O:16,((((A:1,(T_1:0.5,T_2:0.5):0.5):3,(B:1,T_3:1):3):4,((C:1,T_4:1):3,(D:1,T_5:1):3):4):4,(E:1,T_6:1):11):4);"
  d <- simulated_data(st, 6, 12L)
  r <- assign_homoeologs(d$trees, d$alleles, "O", starts = 5, iterations = 5)
  expect_equal(r$settings$method, "search")
  o <- polyploid_origins(r)
  expect_setequal(o$closest_diploids, LETTERS[1:5])
  expect_equal(o$n_subgenomes[o$closest_diploids == "A"], 2L)
  # every allele next to its true parent
  truth <- c(T_1 = "A", T_2 = "A", T_3 = "B", T_4 = "C", T_5 = "D", T_6 = "E")
  par <- stats::setNames(rep(o$closest_diploids, o$n_subgenomes), unlist(strsplit(o$subgenomes, ", ")))
  al <- strsplit(r$pairings$alleles, ",")
  got <- par[paste0("T_", rep(r$pairings$subgenome, lengths(al)))]
  expect_equal(mean(got == truth[sub("_a[0-9]+$", "", unlist(al))]), 1)
})

test_that("22x with four different parents runs with fewer subgenomes", {
  st <- "(O:16,(((A:1,T_1:1):3,(B:1,T_2:1):3):4,((C:1,T_3:1):3,(D:1,T_4:1):3):4):8);"
  d <- simulated_data(st, 4, 22L, alleles = c(O = 2, A = 2, B = 2, C = 2, D = 2, T_1 = 10, T_2 = 6, T_3 = 4, T_4 = 2))
  r <- assign_homoeologs(d$trees, d$alleles, "O", subgenomes = c(T = 4), starts = 4, iterations = 5)
  expect_setequal(polyploid_origins(r)$closest_diploids, LETTERS[1:4])
  expect_setequal(lengths(strsplit(r$pairings$alleles[r$pairings$locus == "g1"], ",")), c(10, 6, 4, 2))
})

test_that("accessions of one species can be pooled", {
  d <- simulated_data("(O:9,((A:1,T_1:1):3,(B:1,T_2:1):3):5);", 5, 4L,
                      alleles = c(O = 2, A = 2, B = 2, T_1 = 4, T_2 = 4))
  tab <- d$alleles
  w <- tab$accession == "T"
  tab$accession[w] <- ifelse(grepl("a[12]$", tab$allele[w]), "x1", "x2")
  r <- assign_homoeologs(d$trees, tab, "O", pool_accessions = TRUE)
  expect_setequal(r$mul_tree$tip.label, c("O", "A", "B", "T_1", "T_2"))
  expect_equal(unique(r$pairings$polyploid), "T")
  expect_setequal(r$pairings$accession, c("x1", "x2"))
  # each accession has two alleles in each subgenome at every locus
  expect_true(all(lengths(strsplit(r$pairings$alleles, ",")) == 2))
  expect_setequal(polyploid_origins(r)$closest_diploids, c("A", "B"))
  # separately, every accession has its own subgenomes
  s <- assign_homoeologs(d$trees, tab, "O")
  expect_setequal(s$mul_tree$tip.label, c("O", "A", "B", "x1_1", "x1_2", "x2_1", "x2_2"))
})

test_that("unrooted gene trees give the same answer wherever they are rooted", {
  tr <- ex$trees
  set.seed(1)
  for (i in seq_along(tr)) tr[[i]] <- ape::root(tr[[i]], sample(tr[[i]]$tip.label, 1), resolve.root = TRUE)
  a <- assign_homoeologs(ex$trees, ex$alleles, "O", gene_trees = "unrooted")
  b <- assign_homoeologs(tr, ex$alleles, "O", gene_trees = "unrooted")
  expect_equal(a$step2, b$step2)
  expect_equal(a$extra_lineages, b$extra_lineages)
  expect_lte(a$extra_lineages, 33)
  expect_equal(tree_key(a$mul_tree), tree_key(b$mul_tree))
})

test_that("ties = \"all\" never gives a worse tree and keeps every best one", {
  a <- assign_homoeologs(ex$trees, ex$alleles, "O")
  b <- assign_homoeologs(ex$trees, ex$alleles, "O", ties = "all")
  expect_lte(b$extra_lineages, a$extra_lineages)
  expect_gte(length(b$equal_trees), length(a$equal_trees))
})

test_that("several outgroup species stay together", {
  r <- assign_homoeologs(ex$trees, ex$alleles, outgroup = c("O", "C"))
  expect_true(ape::is.monophyletic(r$mul_tree, c("O", "C")))
  expect_gte(r$extra_lineages, 33)
})

test_that("max_runs, options that do not fit together and wrong values are errors", {
  f <- function(...) assign_homoeologs(ex$trees, ex$alleles, "O", ...)
  expect_error(f(method = "permutation", max_runs = 10), "542 candidate assignments")
  expect_equal(f(max_runs = 10)$settings$method, "search")
  expect_error(f(engine = "phylonet", method = "search"), "does not support method")
  expect_error(f(engine = "phylonet", gene_trees = "unrooted"), "unrooted")
  expect_error(f(method = "permutation", subgenomes = c(T = 1)), "subgenomes")
  expect_error(f(branch_lengths = TRUE), "needs engine")
  expect_error(f(starts = 0), "starts")
  expect_error(f(cores = NA), "cores")
  expect_error(f(refine = "yes"), "refine")
  expect_error(f(subgenomes = 2), "named vector")
  expect_error(f(subgenomes = c(X = 1)), "X")
  expect_error(assign_homoeologs(ex$trees, ex$alleles, "Z"), "outgroup")
  dip <- ex$alleles[ex$alleles$ploidy == 2, ]
  t2 <- ex$trees
  for (i in seq_along(t2)) t2[[i]] <- ape::drop.tip(t2[[i]], grep("^T", t2[[i]]$tip.label, value = TRUE))
  expect_error(assign_homoeologs(t2, dip, "O"), "polyploid")
})

test_that("a polyploid missing at a locus, and odd labels, are handled", {
  tr <- ex$trees
  tr[[10]] <- ape::drop.tip(tr[[10]], grep("^T", tr[[10]]$tip.label, value = TRUE))
  tr[[1]]$tip.label[tr[[1]]$tip.label == "A1"] <- "A 1'x"
  tab <- ex$alleles[!(ex$alleles$locus == "g10" & ex$alleles$accession == "T"), ]
  tab$allele[tab$locus == "g1" & tab$allele == "A1"] <- "A 1'x"
  tab$species[tab$species == "A"] <- "L. alpina"
  for (m in c("permutation", "search")) {
    r <- assign_homoeologs(tr, tab, "O", method = m)
    expect_setequal(r$mul_tree$tip.label, c("L. alpina", "B", "C", "O", "T_1", "T_2"))
    expect_false("g10" %in% r$pairings$locus)
    expect_equal(length(unique(r$pairings$locus)), 9)
  }
})

test_that("step 2 puts loci with one allele after loci with two or more (MATLAB order)", {
  drop <- c("T2g2", "T3g2", "T4g2")
  tr <- ex$trees
  tr[[2]] <- ape::drop.tip(tr[[2]], drop)
  tab <- ex$alleles[!(ex$alleles$locus == "g2" & ex$alleles$allele %in% drop), ]
  r <- assign_homoeologs(tr, tab, "O")
  expect_equal(nrow(r$step2), 2^9)
  loci <- sub("=.*", "", strsplit(r$step2$assignment[1], ";")[[1]])
  expect_equal(loci, c(paste0("g", 3:10), "g2"))
})

test_that("step 2 counts and tries distinct assignments only", {
  # T as a hexaploid; one allele left at g2: 3 distinct assignments, not 6
  drop <- c("T2g2", "T3g2", "T4g2")
  tr <- ex$trees[1:2]
  tr[[2]] <- ape::drop.tip(tr[[2]], drop)
  tab <- ex$alleles[ex$alleles$locus %in% c("g1", "g2") & !ex$alleles$allele %in% drop, ]
  tab$ploidy[tab$accession == "T"] <- 6L
  r <- assign_homoeologs(tr, tab, "O")
  expect_equal(r$step2$assignment, c("g2=123", "g2=213", "g2=231"))
})

test_that("a locus left with fewer than 2 tips after pruning is dropped with a note", {
  tr <- structure(list(g1 = ex$trees[[1]], g2 = ex$trees[[2]],
                       g3 = ape::read.tree(text = "((U1g3,U2g3),(T1g3,U3g3));")), class = "multiPhylo")
  tab <- rbind(ex$alleles[ex$alleles$locus %in% c("g1", "g2"), ],
               allele_table(rep("g3", 4), c("U1g3", "U2g3", "U3g3", "T1g3"), c("U", "U", "U", "T"),
                            c("U", "U", "U", "T"), 4L))
  r <- assign_homoeologs(tr, tab, "O")
  expect_match(r$notes, "T: locus g3", all = FALSE)
  expect_false("g3" %in% r$step1$locus[r$step1$accession == "T"])
  expect_true(all(c("T_1", "T_2", "U_1", "U_2") %in% r$mul_tree$tip.label))
})

test_that("run counts are formatted without Inf", {
  expect_equal(format_run_count(542), "542")
  expect_equal(format_run_count(1234567), "1,234,567")
  expect_match(format_run_count(6^30), "e\\+23$")
  expect_equal(format_run_count(Inf), "far too many")
})

test_that("known subgenomes are respected", {
  ref <- assign_homoeologs(ex$trees, ex$alleles, "O", method = "search")
  side <- function(r) {                       # subgenome of every allele of T
    x <- long_pairings(r$pairings)
    stats::setNames(x$subgenome, paste(x$locus, x$allele))
  }
  s <- side(ref)
  a <- ex$alleles
  key <- paste(a$locus, a$allele)
  # part of the true subgenomes, under other names: nothing changes
  a$subgenome <- NA
  w <- which(a$accession == "T" & a$locus %in% c("g1", "g2"))
  a$subgenome[w] <- c("south", "north")[s[key[w]]]
  r <- assign_homoeologs(ex$trees, a, "O")
  expect_equal(r$settings$method, "search")
  expect_equal(r$extra_lineages, 33)
  expect_equal(side(r)[key[w]] == side(r)[key[w[1]]], s[key[w]] == s[key[w[1]]])
  # a wrong claim is respected too, and costs extra lineages
  b <- a; g1 <- which(a$accession == "T" & a$locus == "g1")
  b$subgenome <- NA
  b$subgenome[g1[c(match(1, s[key[g1]]), match(2, s[key[g1]]))]] <- "same"
  for (cores in 1:2) {
    r <- assign_homoeologs(ex$trees, b, "O", cores = cores)
    k <- which(!is.na(b$subgenome))
    expect_equal(unname(side(r)[key[k]]), c(1L, 1L))
    expect_gt(r$extra_lineages, 33)
  }
  # errors
  expect_error(assign_homoeologs(ex$trees, b, "O", method = "permutation"), "known subgenomes")
  b$subgenome[g1] <- "same"
  expect_error(assign_homoeologs(ex$trees, b, "O"), "too many alleles in one subgenome")
  b$subgenome[g1] <- c("a", "b", "c", "c")
  expect_error(assign_homoeologs(ex$trees, b, "O"), "only 2 subgenomes")
  # other functions
  expect_equal(compare_subgenomes(ex$trees, a, "O", starts = 2, iterations = 2)$subgenomes, 2L)
  sup <- homoeolog_support(ex$trees, a, "O", replicates = 3, starts = 2, iterations = 2)
  expect_equal(sup$replicates, 3)
  # the column survives a CSV file
  f <- tempfile(fileext = ".csv"); utils::write.csv(a, f, row.names = FALSE, na = "")
  expect_equal(read_allele_table(f)$subgenome, a$subgenome)
})

test_that("known subgenomes are respected at high ploidy", {
  d <- simulated_data("(O:9,((A:1,(T_1:0.5,T_2:0.5):0.5):3,(B:1,(T_3:0.5,(T_4:0.2,T_5:0.2):0.3):0.5):3):4);", 4, 10L)
  a <- d$alleles
  t3 <- grepl("^T_3_", a$allele); t1 <- grepl("^T_1_", a$allele)
  a$subgenome <- ifelse(t3, "x", ifelse(t1, "y", NA))
  r <- assign_homoeologs(d$trees, a, "O", starts = 3, iterations = 3)
  p <- long_pairings(r$pairings)
  of <- function(w) unique(p$subgenome[p$allele %in% a$allele[w]])
  expect_length(of(t3), 1L); expect_length(of(t1), 1L)
  expect_false(of(t3) == of(t1))
  expect_true(all(table(p$locus, p$subgenome) <= 2))
})

# Two octoploids on random gene trees. With this seed the search ran forever
# when it accepted moves that did not lower the score.
test_that("the search ends on conflicting data", {
  set.seed(17); g <- list(); d <- NULL
  for (l in paste0("L", 1:4)) {
    al <- c("O", "A", "B", "C", paste0("P1_", 1:sample(4:8, 1)), paste0("P2_", 1:sample(4:8, 1)))
    t <- ape::rtree(length(al)); t$tip.label <- sample(al)
    t$edge.length[t$edge[, 2] > length(al) & stats::runif(nrow(t$edge)) < .2] <- 0
    t <- ape::di2multi(t, 1e-8); t$edge.length <- NULL; g[[l]] <- t
    a <- sub("_.*", "", al)
    d <- rbind(d, allele_table(l, al, a, a, ifelse(grepl("P", a), 8L, 2L)))
  }
  class(g) <- "multiPhylo"
  r <- suppressWarnings(assign_homoeologs(g, d, "O", method = "search"))
  expect_lte(r$extra_lineages, 40)
})

test_that("ties = \"all\" works if the solutions use different numbers of subgenomes", {
  t <- ape::read.tree(text = "(O,(B,(A,(T_1,T_2))));")
  g <- structure(list(L1 = t, L2 = t), class = "multiPhylo")
  tab <- table_for(g, 4L)
  for (m in c("permutation", "search")) {
    r <- assign_homoeologs(g, tab, "O", ties = "all", method = m)
    expect_equal(r$extra_lineages, 0)
    expect_setequal(r$consensus_tree$tip.label, r$mul_tree$tip.label)
  }
})

test_that("few alleles of a high polyploid do not take long", {
  t <- ape::read.tree(text = "(O,((B,T_2),(A,T_1)));")
  g <- structure(list(L1 = t, L2 = t, L3 = t), class = "multiPhylo")
  time <- system.time(r <- assign_homoeologs(g, table_for(g, 22L), "O"))[["elapsed"]]
  expect_equal(r$extra_lineages, 0)
  expect_equal(r$settings$method, "permutation")
  expect_lt(time, 20)
})

test_that("many ties of several polyploids do not fill the memory", {
  tips <- c("O", "A", "B", paste0(rep(paste0("P", 1:5), each = 4), "_", 1:4))
  t <- ape::read.tree(text = paste0("(O,(", paste(tips[-1], collapse = ","), "));"))
  g <- structure(stats::setNames(rep(list(t), 4), paste0("L", 1:4)), class = "multiPhylo")
  a <- sub("_.*", "", tips)
  tab <- do.call(rbind, lapply(names(g), function(l) allele_table(l, tips, a, a, ifelse(grepl("P", a), 4L, 2L))))
  r <- assign_homoeologs(g, tab, "O", ties = "all", max_ties = 5, method = "permutation")
  expect_match(r$notes, "Only 5 of the .* combinations", all = FALSE)
})

test_that("the result does not depend on the random number generator in use", {
  old <- RNGkind(); on.exit(suppressWarnings(do.call(RNGkind, as.list(old))))
  a <- assign_homoeologs(ex$trees, ex$alleles, "O", method = "search", starts = 2, iterations = 2)
  RNGkind("L'Ecuyer-CMRG")
  b <- assign_homoeologs(ex$trees, ex$alleles, "O", method = "search", starts = 2, iterations = 2)
  expect_equal(RNGkind()[1], "L'Ecuyer-CMRG")
  expect_equal(a$pairings, b$pairings)
})
