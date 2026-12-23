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
