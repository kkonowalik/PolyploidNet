test_that("read_gene_trees names loci and reads NEXUS", {
  tr <- read_gene_trees(c(nex = fixture("pn350", "T_step1.nex")))
  expect_s3_class(tr, "multiPhylo")
  expect_equal(names(tr), paste0("g", 1:10))
  nt <- read_gene_trees(c(a = "(A,B);", b = "((A,B),C);"))
  expect_equal(names(nt), c("a", "b"))
  ut <- read_gene_trees(c("(A,B);", "((A,B),C);"))
  expect_equal(names(ut), c("g1", "g2"))
  expect_s3_class(read_gene_trees(ape::read.tree(text = "(A,B);")), "multiPhylo")
  expect_error(read_gene_trees("nope.tre"), "file not found")
  expect_error(read_gene_trees(c(a = "(A,B);", a = "(A,C);")), "duplicate")
})

tree_file <- function(...) {
  f <- tempfile(fileext = ".tre")
  writeLines(c(...), f)
  f
}
nwk <- function(x) vapply(unclass(x), function(t) { t$node.label <- NULL; ape::write.tree(t) }, "", USE.NAMES = FALSE)

test_that("NEXUS translate tables are used by name, whatever their order", {
  f <- tree_file("#NEXUS", "Begin trees;  [Treefile saved: O'Neil; 2016]", "[!", ">Heuristic search;", "]",
                 "\tTranslate", "\t\t7 O_1,", "\t\t3 'C c',", "\t\t2 B-1,", "\t\t0 'A''s'", "\t\t;",
                 "utree PAUP_1 = [&U] ((0,2),3,7);", "tree 'my tree' = [&R] ((0,2),3,7);",
                 "tree x = [&R] (7,(3,", "  (0,2)));", "End;")
  x <- read_gene_trees(f)
  expect_equal(names(x), c("PAUP_1", "my tree", "x"))
  expect_equal(x[[1]]$tip.label, c("A's", "B-1", "C c", "O_1"))
  expect_equal(vapply(unclass(x), ape::is.rooted, TRUE, USE.NAMES = FALSE), c(FALSE, TRUE, TRUE))
  expect_equal(x[[3]]$tip.label, c("O_1", "C c", "A's", "B-1"))
  # numbers without a table refer to TAXLABELS
  g <- tree_file("#NEXUS", "begin taxa; dimensions ntax=4; taxlabels A B 'C d' D; end;",
                 "begin trees;", "tree a = ((1,2),(3,4));", "end;")
  expect_equal(read_gene_trees(c(L = g))$L$tip.label, c("A", "B", "C d", "D"))
})

test_that("BEAST and MrBayes comments are ignored", {
  f <- tree_file("#NEXUS", "Begin trees;", "Translate", "1 A,", "2 B,", "3 C", ";",
                 "tree STATE_0 [&lnP=-1.5,posterior=-1.5] = [&R] ((1[&rate=0.1]:1.0,2:1.0)[&h={0.1,0.2}]:1.0,3:2.0);", "End;")
  expect_equal(nwk(read_gene_trees(f)), "((A:1,B:1):1,C:2);")
})

test_that("TNT files are read", {
  f <- tree_file("tread 'tree(s) from TNT, for data in x.tnt'", "(O_1 (B_1 (A_1 A_2 )))*", "(O_1 (A_1 (B_1 A_2 )));", "proc-;")
  want <- c("(O_1,(B_1,(A_1,A_2)));", "(O_1,(A_1,(B_1,A_2)));")
  expect_equal(nwk(read_gene_trees(f)), want)
  expect_equal(nwk(read_tree_sets(c(L = f), burnin = 0)$L), want)
  expect_equal(nwk(read_gene_trees(tree_file("(O_1 (B_1 (A_1 A_2 )))*"))), want[1])
})

test_that("Newick files may have names, comments and several lines", {
  x <- read_gene_trees(tree_file(" 2", "t1(A,", "(B,C)95);", "t2=[&U](B:1,(A:1,'C c':1e-3):1);"))
  expect_equal(names(x), c("t1", "t2"))
  expect_equal(nwk(x), c("(A,(B,C));", "(B:2,A:1,C_c:0.001);"))
  expect_false(ape::is.rooted(x[[2]]))
  expect_true(ape::is.rooted(read_gene_trees(tree_file("[&R](A,B,C);"))[[1]]))
})

test_that("unreadable trees are errors, not wrong trees", {
  expect_error(read_gene_trees(tree_file("(A,(B,C);")), "brackets")
  expect_error(read_gene_trees(tree_file("(A);")), "fewer than two tips")
  expect_error(suppressWarnings(read_gene_trees(tree_file("nothing here;"))), "no trees")
  expect_error(read_gene_trees(tree_file("#NEXUS", "begin trees;", "end;")), "no trees")
  expect_warning(read_gene_trees(tree_file("(A,B);", "something else;")), "ignored")
  expect_error(read_gene_trees(list(1, 2)), "tree_sets")
})

test_that("apostrophes inside names and comments are not quotes", {
  tips <- function(x) {
    f <- tempfile(fileext = ".tre"); on.exit(unlink(f))
    writeLines(x, f)
    read_gene_trees(c(g = f))[[1]]$tip.label
  }
  expect_equal(tips("(O:2,(B's:1,A:1):1);"), c("O", "B's", "A"))
  expect_equal(tips("(O:2,(B's:1,C's:1):1);"), c("O", "B's", "C's"))
  expect_equal(tips("(O:2,(B[&note=\"d'Arcy\"]:1,A:1):1);"), c("O", "B", "A"))
  expect_equal(tips("(O:2,('B''s x':1,A:1):1);"), c("O", "B's x", "A"))
  nexus <- function(...) c("#NEXUS", ..., "end;")
  expect_equal(tips(nexus("begin trees;", "translate 1 O, 2 A's, 3 B's, 4 'C, ''d'' e';", "tree a = (1,(2,(3,4)));")),
               c("O", "A's", "B's", "C, 'd' e"))
  expect_equal(tips(nexus("begin taxa;", "dimensions ntax=4;", "taxlabels O A's 'B''s x' C;", "end;",
                          "begin trees;", "tree a = (1,(2,(3,4)));")), c("O", "A's", "B's x", "C"))
})
