nwk <- function(t) ape::write.tree(t)
same <- function(a, b) isTRUE(ape::all.equal.phylo(a, b, use.edge.length = FALSE)) && ape::is.rooted(a) == ape::is.rooted(b)
rd <- function(...) read_gene_trees(c(...))

test_that("branches with low support are removed", {
  t <- rd(g1 = "(O:1,((A:1,B:1)45:0.1,(C:1,D:1)98:0.4)90:0.3);")
  r <- collapse_branches(t, support = 70)
  expect_true(same(r$g1, ape::read.tree(text = "(O,(A,B,(C,D)));")))
  expect_equal(names(r), "g1")
  expect_s3_class(r, "multiPhylo")
  expect_equal(attr(r, "collapsed"),
               data.frame(locus = "g1", branches = 3L, collapsed = 1L, no_support = 0L))
  # labels and lengths of the others are kept
  expect_equal(sort(r$g1$node.label[-1]), c("90", "98"))
  expect_equal(sum(r$g1$edge.length), sum(t$g1$edge.length) - 0.1)
  # the threshold itself is enough
  expect_equal(attr(collapse_branches(t, support = 45), "collapsed")$collapsed, 0L)
})

test_that("proportions and percentages are not mixed up", {
  p <- rd(g1 = "(O,((A,B)0.45,(C,D)0.98)1.00);")
  q <- rd(g1 = "(O,((A,B)45,(C,D)98)100);")
  expect_error(collapse_branches(p, support = 70), "as a proportion, e.g. 0.7")
  expect_error(collapse_branches(q, support = 0.7), "in percent, e.g. 70")
  expect_true(same(collapse_branches(p, 0.7)[[1]], collapse_branches(q, 70)[[1]]))
  expect_error(collapse_branches(rd(g1 = "(O,((A,B),(C,D)));"), 70), "no support values")
  expect_error(collapse_branches(p), "threshold")
  expect_error(collapse_branches(p, support = NA), "must be a number")
  expect_error(collapse_branches(p, length = 1e-5), "branch lengths")
})

test_that("two support values per branch need two thresholds", {
  t <- rd(g1 = "(O:1,((A:1,B:1)85.3/60:0.1,(C:1,D:1)70/99:0.4)99/100:0.3);")
  expect_error(collapse_branches(t, 80), "2 value")
  k <- function(s) attr(collapse_branches(t, s), "collapsed")$collapsed
  expect_equal(k(c(80, 95)), 2L)
  expect_equal(k(c(80, NA)), 1L)
  expect_equal(k(c(NA, 95)), 1L)
})

test_that("branches without length are removed, but not those of a new root", {
  t <- rd(g1 = "(A:1,(B:1,C:1)60:0.000001,((O1:1,O2:1)100:2,D:1)90:0.5);")
  a <- allele_table("g1", c("A", "B", "C", "D", "O1", "O2"), c("A", "B", "C", "D", "O", "O"), ploidy = 2L)
  r <- root_gene_trees(t, a, "O")
  expect_equal(min(r$g1$edge.length), 0)                      # ape's new branch at the root
  k <- collapse_branches(r, length = 1e-5)
  expect_true(same(k$g1, ape::read.tree(text = "((O1,O2),(D,(A,B,C)));")))
  expect_equal(attr(k, "collapsed")[, 2:3], data.frame(branches = 3L, collapsed = 1L))
  expect_equal(attr(k, "rooting"), attr(r, "rooting"))
  # one tip on one side of the root
  r <- root_gene_trees(rd(g1 = "(A:1,(B:1,C:1)60:0.000001,(O1:1,D:1)90:0.5);"), a[a$allele != "O2", ], "O")
  k <- collapse_branches(r, length = 1e-5, support = 50)
  expect_true(same(k$g1, ape::read.tree(text = "(O1,(D,(A,B,C)));")))
  expect_equal(attr(k, "collapsed")$no_support, 0L)
})

test_that("both sides of the root are one branch", {
  u <- rd(g1 = "(A:1,(B:1,C:1)80:0.4,((O1:1,O2:1)30:0.2,D:1)90:0.5);")
  a <- allele_table("g1", c("A", "B", "C", "D", "O1", "O2"), c("A", "B", "C", "D", "O", "O"), ploidy = 2L)
  r <- root_gene_trees(u, a, "O")
  k <- collapse_branches(r, support = 50)
  expect_equal(length(ape::prop.part(k$g1)), 3L)              # all, (A,B,C), (B,C)
  expect_true(ape::is.rooted(k$g1))
  expect_equal(attr(k, "collapsed")$collapsed, 1L)
  # the same tree as when the unrooted one is collapsed
  v <- collapse_branches(u, support = 50)
  x <- k$g1; x$root.edge <- NULL
  expect_false(ape::is.rooted(x))
  expect_equal(ape::dist.topo(x, v$g1)[1], 0)
})

test_that("collapsed trees can be analysed, rooted and unrooted", {
  ex <- example_data()
  t <- ex$trees
  set.seed(1)
  t[] <- lapply(unclass(t), function(x) { x$node.label <- c("", sample(c(30, 99), x$Nnode - 1, TRUE)); x })
  k <- collapse_branches(t, support = 50)
  expect_true(all(vapply(unclass(k), ape::is.rooted, TRUE)))
  full <- assign_homoeologs(ex$trees, ex$alleles, "O")
  r <- assign_homoeologs(k, ex$alleles, "O")
  expect_lte(r$extra_lineages, full$extra_lineages)           # polytomies never cost more
  u <- assign_homoeologs(k, ex$alleles, "O", gene_trees = "unrooted")
  expect_lte(u$extra_lineages, r$extra_lineages)
  # everything collapsed: nothing is known, nothing costs
  s <- assign_homoeologs(collapse_branches(t, support = 100), ex$alleles, "O", method = "search", starts = 2, iterations = 1)
  expect_equal(s$extra_lineages, 0)
})

test_that("tree sets are collapsed tree by tree", {
  s <- tree_sets(list(g1 = ape::read.tree(text = c("(O:1,((A:1,B:1):0,C:1):1);", "(O:1,((A:1,C:1):0.5,B:1):1);")),
                      g2 = ape::read.tree(text = "(O:1,((A:1,B:1):0.5,C:1):1);")))
  k <- collapse_branches(s, length = 0)
  expect_s3_class(k, "tree_sets")
  expect_equal(lengths(k), lengths(s))
  expect_equal(attr(k, "collapsed")$collapsed, c(1L, 0L))
  expect_error(collapse_branches(s, support = 0.5), "consensus_gene_trees")
})

test_that("consensus trees", {
  s <- tree_sets(list(g1 = ape::read.tree(text = c("(O,((A,B),(C,D)));", "(O,((A,B),(C,D)));", "(O,(((A,B),C),D));")),
                      g2 = ape::read.tree(text = c("(O,(A,(B,C)));", "(O,(B,(A,C)));"))))
  m <- consensus_gene_trees(s)
  expect_true(same(m$g1, ape::read.tree(text = "(O,((A,B),(C,D)));")))
  expect_equal(sort(m$g1$node.label[-1]), c("0.666667", "1", "1"))
  expect_true(same(m$g2, ape::read.tree(text = "(O,(A,B,C));")))   # half is not a majority
  expect_true(same(consensus_gene_trees(s, 1)$g1, ape::read.tree(text = "(O,((A,B),C,D));")))
  expect_error(collapse_branches(m, support = 70), "proportion")
  expect_equal(attr(collapse_branches(m, support = 0.7), "collapsed")$collapsed, c(1L, 0L))
  expect_error(consensus_gene_trees(m$g1), "tree_sets")
  expect_error(consensus_gene_trees(s, 0.2), "0.5 to 1")
  # unrooted trees with the same splits, written differently
  u <- tree_sets(list(g1 = ape::read.tree(text = c("(A,B,(C,(D,E)));", "((A,B),C,(D,E));", "(D,E,((A,B),C));"))))
  cu <- consensus_gene_trees(u)$g1
  expect_false(ape::is.rooted(cu))
  expect_equal(cu$node.label, c("", "1", "1"))
  expect_equal(ape::dist.topo(cu, u$g1[[1]])[1], 0)
  # nothing in common
  n <- tree_sets(list(g1 = ape::read.tree(text = c("((A,B),(C,D));", "((A,C),(B,D));", "((A,D),(B,C));"))))
  cn <- consensus_gene_trees(n)$g1
  expect_equal(cn$Nnode, 1L)
  expect_true(ape::is.rooted(cn))
})

test_that("probabilities in comments become node labels", {
  f <- tempfile(fileext = ".tre")
  writeLines(c("#NEXUS", "begin trees;", "translate 1 O, 2 'A one', 3 B, 4 C;",
    paste0("tree con_50_majrule = [&U] (1[&prob=1.0e+00,prob(percent)=\"100\"]:1.0e-03[&length_mean=1.0e-03],",
           "2[&prob=1.0e+00]:2.0e-03,(3[&prob=1.0e+00]:1,4[&prob=1.0e+00]:1)",
           "[&prob=8.52549889e-01,prob_stddev=4.7e-03,prob_range={8.49e-01,8.55e-01},prob(percent)=\"85\"]:3.0e-03[&length_mean=3.7e-03]);"),
    "end;"), f)
  t <- read_gene_trees(c(g1 = f))$g1
  expect_equal(t$node.label, c("", "0.85255"))
  expect_equal(t$tip.label, c("O", "A one", "B", "C"))
  b <- "(O[&rate=1]:1,(A:1,B:1)[&height=0.5,height_95%_HPD={0.1,0.9},posterior=0.61]:2)[&posterior=1.0];"
  expect_equal(read_gene_trees(c(g1 = b))$g1$node.label, c("1", "0.61"))
  # comments without probabilities stay out
  expect_null(read_gene_trees(c(g1 = "(O[&rate=1]:1,(A:1,B:1)[&rate=0.5]:2);"))$g1$node.label)
})

test_that("check_alleles() points to branches of zero length", {
  tab <- allele_table(rep(c("g1", "g2", "g3"), each = 5), c("O", "A", "B", "C", "D"), c("O", "A", "B", "C", "D"),
                      c("O", "A", "B", "C", "D"), 2L)
  t <- read_gene_trees(c(g1 = "(O:1,((A:1,B:1):0.000001,(C:1,D:1):0.4):0.3);",
                         g2 = "(O:1,((A:1,B:1):0.1,(C:1,D:1):0.4):0.3);",
                         g3 = "(O:0,((A:0,B:0):0,(C:0,D:0):0):0);"))       # no real lengths
  m <- grep("zero length", check_alleles(t, tab)$problems$message, value = TRUE)
  expect_length(m, 1L)
  expect_match(m, "gene tree g1 has 1 internal branch of")
  expect_false(any(grepl("zero length", check_alleles(collapse_branches(t, length = 1e-5), tab)$problems$message)))
  # not for a new root
  r <- root_gene_trees(read_gene_trees(c(g1 = "(A:1,B:1,((C:1,D:1):0.4,O:1):0.3);")), tab, "O")
  expect_false(any(grepl("zero length", check_alleles(r, tab[tab$locus == "g1", ])$problems$message)))
})

test_that("proportions in some loci and percentages in others stop", {
  g <- rd(raxml = "(O,((A,B)95,(C,D)98)100);", mb = "(O,((A,B)0.99,(C,D)1.00)1.00);")
  expect_error(collapse_branches(g, 70), "proportions in some loci \\(mb\\) and percentages in others \\(raxml\\)")
  expect_error(collapse_branches(g, 0.7), "separately")
  expect_equal(sum(attr(collapse_branches(g["mb"], 0.7), "collapsed")$collapsed), 0L)
  expect_error(collapse_branches(g["raxml"], 1), "in percent, e.g. 100")
  expect_error(collapse_branches(g, 700), "must be a number")
  g <- rd(g1 = "(O,((A,B)95,(C,D)60)100);", g2 = "(O,((A,B),(C,D)));")
  expect_message(k <- collapse_branches(g, 70), "No support values in: g2")
  expect_equal(attr(k, "collapsed")[, -1], data.frame(branches = 3:2, collapsed = 1:0, no_support = c(0L, 2L)))
})

test_that("branch lengths stay right in trees of any internal order", {
  t <- ape::read.tree(text = "(O:1,((A:2,B:3)45:0.1,(C:4,D:5)98:0.4)90:0.3);")
  want <- collapse_branches(t, 70)$g1
  expect_equal(ape::cophenetic.phylo(collapse_branches(stats::reorder(t, "postorder"), 70)$g1)[want$tip.label, want$tip.label],
               ape::cophenetic.phylo(want))
  expect_equal(ape::cophenetic.phylo(want)["A", "D"], 2 + 0.4 + 5)
})

test_that("different support on the two sides of the root", {
  n <- function(x) unlist(attr(collapse_branches(rd(g1 = x), 0.7), "collapsed")[, -1], use.names = FALSE)
  expect_equal(n("((C,D)0.9,(A,B)0.5)1;"), c(1, 1, 0))
  expect_equal(n("((A,B)0.5,(C,D)0.9)1;"), c(1, 1, 0))
  expect_equal(n("((A,B)0.9,(C,D))1;"), c(1, 0, 0))
  # the branch opposite a single tip counts only if it has a value
  expect_equal(n("(O,((A,B)0.5,(C,D)0.9));"), c(2, 1, 0))
  expect_equal(n("(O,((A,B)0.5,(C,D)0.9)0.8);"), c(3, 1, 0))
})

test_that("labels with a missing value, and trees with superfluous nodes", {
  t <- rd(g1 = "(O,((A,B)/12,(C,D)nan/99)90/);")
  k <- function(s) unlist(attr(collapse_branches(t, s), "collapsed")[, -1], use.names = FALSE)
  expect_equal(k(c(NA, 95)), c(2, 1, 0))
  expect_equal(k(c(80, 95)), c(3, 1, 0))
  s <- ape::read.tree(text = "((A:1,(B:1,C:1)20:1,D:1)30:0);")
  expect_equal(ape::is.rooted(collapse_branches(s, 25)$g1), ape::is.rooted(s))
  expect_equal(collapse_branches(s, 25)$g1$Nnode, 1L)
})

test_that("support in branch comments of RAxML and FigTree", {
  lab <- function(x) read_gene_trees(c(g1 = x))$g1$node.label
  expect_equal(lab("(O:1,(A:1,B:1):0.5[95],C:2);"), c("", "95"))
  expect_equal(lab("(O:1,(A:1,B:1)[&label=95]:0.5,C:2);"), c("", "95"))
  expect_equal(lab("(O:1,(A:1,B:1)[&!name=\"x\",label=\"95\"]:0.5,C:2);"), c("", "95"))
  t <- read_gene_trees(c(g1 = "(O:1,(A:1,B:1):0.5[95],C:2);"))$g1
  expect_equal(sort(t$edge.length), c(0.5, 1, 1, 1, 2))
  # both sides of the root of a tree marked as unrooted
  for (x in c("[&U]((A:1,B:1)90:1,(D:1,E:1):0.5);", "[&U]((A:1,B:1):1,(D:1,E:1)90:0.5);")) expect_equal(lab(x), c("", "90"))
})

test_that("the consensus of a single tree is this tree", {
  t <- ape::read.tree(text = "(O:1,((A:1,B:1)45:1,C:1)90:1);")
  expect_equal(consensus_gene_trees(tree_sets(list(g1 = t)))$g1, t)
})

test_that("support 0 is neither a proportion nor a percentage", {
  g <- rd(g1 = "(O:1,(A:1,B:1)95/99:1,(C:1,D:1)40/88:1);", g2 = "(O:1,C:1,(A:1,B:1)0/45:0.000001);")
  expect_equal(attr(collapse_branches(g, c(80, 95)), "collapsed")$collapsed, c(1L, 1L))
  g <- rd(g1 = "(O,(A,B)0,(C,D)0);")
  expect_equal(attr(collapse_branches(g, 70), "collapsed")$collapsed, 2L)
  expect_equal(attr(collapse_branches(g, 0.7), "collapsed")$collapsed, 2L)
  # one message for two thresholds
  g <- rd(g1 = "(O,(A,B)95/99,(C,D)40/88);", g2 = "(O,C,(A,B));")
  n <- 0L
  withCallingHandlers(collapse_branches(g, c(80, 95)), message = function(m) { n <<- n + 1L; invokeRestart("muffleMessage") })
  expect_equal(n, 1L)
})

test_that("support in comments: quoted names, several values, decimal commas", {
  lab <- function(x) read_gene_trees(c(g1 = x))$g1$node.label
  t <- read_gene_trees(c(g1 = "('C (x):1[2] y':1,'C (x)[&label=5]':1,(A:1,'B':1)[&posterior=0.7]:1);"))$g1
  expect_equal(t$tip.label, c("C (x):1[2] y", "C (x)[&label=5]", "A", "B"))
  expect_equal(t$node.label, c("", "0.7"))
  expect_equal(lab("(O:1,(A:1,B:1)[&posterior=.5]:1,C:1);"), c("", "0.5"))
  expect_equal(lab("(O:1,(A:1,B:1)[&label=\"85.3/97\"]:1,C:1);"), c("", "85.3/97"))
  expect_equal(lab("(O:1,(A:1,B:1):0.1[95/80],C:1);"), c("", "95/80"))
  expect_equal(lab("(O:1,(A:1,B:1)[&posterior=0.9,label=5]:1,C:1);"), c("", "0.9"))
  expect_silent(x <- lab("(O:1,(A:1,B:1)[&label=\"1-2\"]:1,C:1);"))
  expect_true(all(x %in% "") || is.null(x))
  old <- options(OutDec = ",")
  on.exit(options(old))
  t <- read_gene_trees(c(g = "(O:1,((A:1,B:1)[&posterior=0.45]:0.1,(C:1,D:1)[&posterior=0.98]:0.4)[&posterior=1.0]:0.3);"))$g
  expect_equal(t$tip.label, c("O", "A", "B", "C", "D"))
  expect_equal(t$node.label, c("", "1", "0.45", "0.98"))
  s <- tree_sets(list(g1 = ape::read.tree(text = c("(O,((A,B),(C,D)));", "(O,((A,B),(C,D)));", "(O,(((A,B),C),D));"))))
  expect_setequal(consensus_gene_trees(s)$g1$node.label, c("", "1", "0.666667"))
})

test_that("the analysis points to branches of zero length once", {
  tab <- allele_table("g1", c("O", "A", "B", "T1", "T2"), c("O", "A", "B", "T", "T"), ploidy = c(2L, 2L, 2L, 4L, 4L))
  t <- rd(g1 = "(O:1,((A:1,T1:1):0.000001,(B:1,T2:1):0.4):0.3);")
  n <- function(expr) {
    m <- character()
    withCallingHandlers(expr, message = function(e) { m <<- c(m, conditionMessage(e)); invokeRestart("muffleMessage") })
    grep("zero length", gsub("\\s+", " ", m), value = TRUE)
  }
  m <- n(assign_homoeologs(t, tab, "O"))
  expect_length(m, 1L)
  expect_match(m, "^1 of 2 internal branches")
  expect_length(n(assign_homoeologs(collapse_branches(t, length = 1e-5), tab, "O")), 0L)
  t3 <- structure(rep(unclass(t), 3), names = c("g1", "g2", "g3"), class = "multiPhylo")
  tab3 <- allele_table(rep(names(t3), each = 5), rep(tab$allele, 3), rep(tab$accession, 3), ploidy = rep(tab$ploidy, 3))
  expect_length(n(homoeolog_support(t3, tab3, "O", type = "bootstrap", replicates = 2)), 1L)
  expect_length(n(compare_subgenomes(t, tab, "O")), 1L)
  # sets of trees: bootstrap trees have many, a posterior sample one by chance
  one <- "(O:1,((A:1,T1:1):0.000001,(B:1,T2:1):0.4):0.3);"
  good <- "(O:1,((A:1,T1:1):0.1,(B:1,T2:1):0.4):0.3);"
  s <- function(k) tree_sets(list(g1 = ape::read.tree(text = c(rep(one, k), rep(good, 100 - k)))))
  expect_match(n(assign_homoeologs(s(50), tab, "O")), "^50 of 200")
  expect_length(n(assign_homoeologs(s(1), tab, "O")), 0L)
  expect_match(grep("zero length", check_alleles(s(50), tab)$problems$message, value = TRUE),
               "locus g1: 50 of 200 internal branches of its gene trees are of")
})
