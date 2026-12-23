test_that("example trees are all rooted on the outgroup", {
  x <- read_matlab_input(system.file("extdata", "example.txt", package = "PolyploidNet"), c(T = 4L))
  expect_message(r <- root_gene_trees(x$trees, x$alleles, "O"), "g3 \\(first outgroup allele\\)")
  expect_s3_class(r, "multiPhylo")
  expect_equal(names(r), names(x$trees))
  expect_true(all(vapply(r, ape::is.rooted, TRUE)))
  rt <- attr(r, "rooting")
  expect_equal(names(rt), c("locus", "method", "tips"))
  expect_equal(rt$locus, names(x$trees))
  # O's alleles are split in g3 of the published example; all others are a clade
  expect_equal(rt$method[rt$locus == "g3"], "first outgroup allele")
  expect_true(all(rt$method[rt$locus != "g3"] == "outgroup clade"))
  expect_true(all(rt$tips[rt$locus != "g3"] %in% c("O1, O2", "O2, O1")))
  # an unrooted tree gets rooted
  u <- read_gene_trees(c(L1 = "(A1,B1,(O1,O2));"))
  tb <- allele_table("L1", c("A1", "B1", "O1", "O2"), c("A", "B", "O", "O"), ploidy = 2L)
  expect_false(ape::is.rooted(u$L1))
  expect_silent(ru <- root_gene_trees(u, tb, "O"))
  expect_true(ape::is.rooted(ru$L1))
})
test_that("split outgroup uses the first allele, absent outgroup is left alone", {
  tr <- read_gene_trees(c(L1 = "((O1,A1),(O2,B1));", L2 = "((A1,B1),C1);",
                          L3 = "((O1,O2),(A1,B1));"))
  tab <- allele_table(c(rep("L1", 4), rep("L2", 3), rep("L3", 4)),
                      c("O1", "A1", "O2", "B1", "A1", "B1", "C1", "O1", "O2", "A1", "B1"),
                      c("O", "A", "O", "B", "A", "B", "C", "O", "O", "A", "B"), ploidy = 2L)
  expect_message(r <- root_gene_trees(tr, tab, "O"), "L1.*L2|L2.*L1")
  rt <- attr(r, "rooting")
  expect_equal(rt$method, c("first outgroup allele", "not rooted", "outgroup clade"))
  expect_equal(rt$tips[1], "O1")
  expect_true(ape::is.rooted(r$L1)); expect_true(ape::is.rooted(r$L3))
  expect_identical(unclass(r$L2), unclass(tr$L2))
  expect_equal(names(r), names(tr))
})
test_that("branch lengths are kept and bad outgroup errors plainly", {
  tr <- read_gene_trees(c(L1 = "((O1:1,O2:1):2,(A1:1,B1:1):1,C1:3);"))
  tab <- allele_table("L1", c("O1", "O2", "A1", "B1", "C1"), c("O", "O", "A", "B", "C"), ploidy = 2L)
  r <- root_gene_trees(tr, tab, "O")
  expect_false(is.null(r$L1$edge.length))
  expect_equal(sum(r$L1$edge.length), sum(tr$L1$edge.length))
  expect_error(root_gene_trees(tr, tab, "NOPE"), "not a species")
  expect_error(root_gene_trees(tr, tab, 1), "name of a species")
})
test_that("rooting the Mainz trees reduces notes about unrooted trees", {
  mz <- system.file("extdata", "Input_Mainz.txt", package = "PolyploidNet")
  x <- suppressMessages(read_matlab_input(mz, c(LPS119_7 = 4L, LPS150_1 = 4L, LPS168_9 = 6L, LPS189 = 6L)))
  r <- suppressMessages(root_gene_trees(x$trees, x$alleles, "IA2170"))
  expect_true(all(vapply(r, ape::is.rooted, TRUE)))
  unrooted <- function(t) sum(grepl("is unrooted", check_alleles(t, x$alleles)$problems$message))
  expect_equal(c(unrooted(x$trees), unrooted(r)), c(5L, 0L))
  expect_equal(nrow(attr(r, "rooting")), 5L)
})
test_that("DESCRIPTION has a single author and CITATION points to the paper", {
  # system.file() finds both in the source tree (load_all) and when installed
  d <- read.dcf(system.file("DESCRIPTION", package = "PolyploidNet"), "Authors@R")
  p <- eval(parse(text = d[1, 1]))
  expect_length(p, 1L)
  expect_equal(p$family, "Konowalik")
  expect_setequal(p$role, c("aut", "cre"))
  cit <- utils::readCitationFile(system.file("CITATION", package = "PolyploidNet"),
                                 list(Encoding = "UTF-8"))
  expect_match(format(cit, style = "text"), "10.1111/2041-210X.12694", fixed = TRUE)
  expect_match(format(cit, style = "text"), "deep coalescences")
})
test_that("already-rooted trees are tested for an outgroup clade under any root", {
  tr <- read_gene_trees(c(L1 = "(O1,(O2,(A1,B1)));"))
  expect_true(ape::is.rooted(tr$L1))
  tab <- allele_table("L1", c("O1", "O2", "A1", "B1"), c("O", "O", "A", "B"), ploidy = 2L)
  r <- root_gene_trees(tr, tab, "O")
  expect_equal(attr(r, "rooting")$method, "outgroup clade")
  expect_true(ape::is.monophyletic(r$L1, c("O1", "O2")))
  x <- read_matlab_input(system.file("extdata", "example.txt", package = "PolyploidNet"), c(T = 4L))
  r3 <- suppressMessages(root_gene_trees(x$trees, x$alleles, "O"))
  rt <- attr(r3, "rooting")
  expect_equal(rt$method[rt$locus == "g3"], "first outgroup allele")
})
test_that("node labels (support) stay on the right split after rooting", {
  # support 0.9 is on the split {O1,A1,B1} | {C1,D1,E1}
  tr <- read_gene_trees(c(L1 = "((((O1,A1)0.2,B1)0.9,(C1,D1)0.4)0.8,E1);"))
  tab <- allele_table("L1", c("O1", "A1", "B1", "C1", "D1", "E1"),
                      c("O", "A", "B", "C", "D", "E"), ploidy = 2L)
  r <- root_gene_trees(tr, tab, "O")$L1
  expect_true(ape::is.rooted(r))
  tips_of <- function(lab) {
    nd <- ape::Ntip(r) + which(r$node.label == lab)
    expect_length(nd, 1L)
    r$tip.label[ape::prop.part(r)[[nd - ape::Ntip(r)]]]
  }
  expect_setequal(tips_of("0.4"), c("C1", "D1"))
  expect_setequal(tips_of("0.9"), c("C1", "D1", "E1"))
  expect_setequal(tips_of("0.2"), c("B1", "C1", "D1", "E1"))
})
test_that("a tree of outgroup alleles only is not rooted", {
  tr <- read_gene_trees(c(L1 = "(O1,O2,O3);"))
  tab <- allele_table("L1", c("O1", "O2", "O3"), c("O", "O", "O"), ploidy = 2L)
  expect_message(r <- root_gene_trees(tr, tab, "O"), "not rooted")
  expect_equal(attr(r, "rooting")$method, "not rooted")
})

test_that("several outgroup species are used, polyploids never", {
  tr <- read_gene_trees(c(L = "((A_1,T_9),((O_1,P_1),(B_1,T_1)),C_1);"))
  tab <- allele_table("L", c("A_1", "B_1", "C_1", "O_1", "P_1", "T_1", "T_9"),
                      c("A", "B", "C", "O", "P", "T", "T"), c("A", "B", "C", "O", "P", "O", "O"),
                      c(2, 2, 2, 2, 2, 4, 4))
  r <- root_gene_trees(tr, tab, c("O", "P"))
  expect_equal(attr(r, "rooting")$method, "outgroup clade")
  expect_equal(attr(r, "rooting")$tips, "O_1, P_1")
  expect_equal(attr(root_gene_trees(tr, tab, "O"), "rooting")$tips, "O_1")
})

test_that("a label at the old root does not move to a branch", {
  t <- read_gene_trees(c(g1 = "(A:1,(B:1,C:1)60:1,((O1:1,O2:1)100:2,D:1)90:0.5)77;"))
  a <- allele_table("g1", c("A", "B", "C", "D", "O1", "O2"), c("A", "B", "C", "D", "O", "O"), ploidy = 2L)
  expect_setequal(root_gene_trees(t, a, "O")$g1$node.label, c("Root", "60", "90", "100", ""))
})

# support of every split of a tree, computed from the tips below each node; the
# side without the first tip (in alphabetical order) names the split
split_support <- function(t) {
  tips <- sort(t$tip.label); nt <- length(tips)
  pp <- ape::prop.part(t); lab <- attr(pp, "labels")
  key <- vapply(pp, function(i) {
    s <- lab[i]; if (tips[1L] %in% s) s <- setdiff(tips, s)
    paste(sort(s), collapse = " ")
  }, "")
  n <- lengths(strsplit(key, " ")); x <- suppressWarnings(as.numeric(t$node.label))
  x <- x[n > 1L & n < nt - 1L]; key <- key[n > 1L & n < nt - 1L]
  v <- tapply(x, key, function(y) if (all(is.na(y))) NA else max(y, na.rm = TRUE))
  v[order(names(v), method = "radix")]
}

test_that("support values stay with their splits, whatever the old root", {
  set.seed(7)
  for (i in 1:150) {
    n <- sample(4:9, 1)
    t <- ape::rtree(n, rooted = i %% 3 != 0, tip.label = paste0("x", seq_len(n)))
    t$node.label <- c(sample(c("", "77", "Root"), 1), sample(10:99, t$Nnode - 1L, TRUE))
    if (i %% 5 == 0) t$node.label[sample(t$Nnode, 1)] <- ""
    cl <- ape::prop.part(t)
    og <- if (i %% 2) sample(t$tip.label, 1) else attr(cl, "labels")[cl[[length(cl)]]]
    if (length(og) == n) next
    a <- allele_table("g", t$tip.label, t$tip.label, ifelse(t$tip.label %in% og, "O", t$tip.label), ploidy = 2L)
    before <- split_support(t)
    r <- root_gene_trees(structure(list(g = t), class = "multiPhylo"), a, "O")
    expect_true(ape::is.rooted(r$g))
    expect_equal(split_support(r$g), before)
    expect_equal(split_support(root_gene_trees(r, a, "O")$g), before)       # a second time
    expect_equal(sum(r$g$edge.length), sum(t$edge.length))
  }
})

test_that("a tree that is already rooted on the outgroup is not changed", {
  t <- read_gene_trees(c(g = "(O:1,((A:1,B:1)45:0.1,(C:1,D:1)98:0.4)90:0.3);"))
  a <- allele_table("g", c("O", "A", "B", "C", "D"), c("O", "A", "B", "C", "D"), ploidy = 2L)
  r <- root_gene_trees(t, a, "O")
  expect_equal(ape::write.tree(r$g), ape::write.tree(t$g))
  expect_equal(attr(r, "rooting")$method, "outgroup clade")
  k <- collapse_branches(r, support = 70)$g
  expect_true(ape::all.equal.phylo(k, ape::read.tree(text = "(O,(A,B,(C,D)));"), use.edge.length = FALSE))
})

test_that("the labels of the two branches at an old root are joined", {
  expect_equal(join_labels(c("nan", "90")), "90")
  expect_equal(join_labels(c("NA", "90")), "90")
  expect_equal(join_labels(c("", "90")), "90")
  expect_equal(join_labels(c("9", "32")), "32")
  expect_equal(join_labels(c("/97", "85/97")), "85/97")
  expect_equal(join_labels(c("40/60", "85/55")), "85/60")
  expect_equal(join_labels(c(NA, "")), "")
  expect_equal(join_labels(c("", "Root")), "Root")
  t <- read_gene_trees(c(g = "((A:1,B:1)nan:1,((C:1,D:1)80:1,E:1)90:1);"))
  a <- allele_table("g", LETTERS[1:5], LETTERS[1:5], c("A", "B", "O", "O", "E"), ploidy = 2L)
  expect_equal(split_support(root_gene_trees(t, a, "O")$g), c("C D" = 80, "C D E" = 90)[c(1, 2)], ignore_attr = TRUE)
})

test_that("trees with superfluous nodes can be rooted", {
  a <- allele_table("g", c("O", "A", "B", "C"), c("O", "A", "B", "C"), ploidy = 2L)
  t <- structure(list(g = ape::read.tree(text = "((O:1,((A:1,B:1):1)60:1,C:1)90:1);")), class = "multiPhylo")
  r <- root_gene_trees(t, a, "O")$g
  expect_setequal(r$tip.label, c("O", "A", "B", "C"))
  expect_false(ape::has.singles(r))
  expect_equal(max(split_support(r), na.rm = TRUE), 60)
  expect_equal(ape::cophenetic.phylo(r)["O", "A"], 4)
})
