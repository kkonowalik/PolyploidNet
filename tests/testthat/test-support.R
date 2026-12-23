ex <- example_data()

test_that("bootstrap and jackknife results have the right structure", {
  b <- homoeolog_support(ex$trees, ex$alleles, "O", replicates = 10)
  expect_equal(b$type, "bootstrap")
  expect_equal(b$replicates, 10)
  expect_length(b$scores, 10)
  # frequencies add up to 1 for every allele, polyploid and subgenome
  m <- b$membership
  s <- tapply(m$frequency, paste(m$locus, m$allele), sum)
  expect_equal(as.vector(s[!is.na(s)]), rep(1, sum(!is.na(s))))
  expect_equal(sum(m$reference), 40)
  expect_equal(sum(b$origins$frequency), 1)
  expect_equal(as.vector(tapply(b$closest$frequency, b$closest$subgenome, sum)), c(1, 1))
  expect_output(print(b), "Support from 10 replicates \\(bootstrap")
  j <- homoeolog_support(ex$trees, ex$alleles, "O", type = "jackknife")
  expect_equal(j$replicates, 10)
  expect_equal(j$reference$extra_lineages, 33)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_no_error(plot(b)); expect_no_error(plot(b, "consensus")); expect_no_error(plot(b, "alleles"))
  expect_error(plot(b, "alleles", polyploid = "Q"), "no such")
})

test_that("support does not depend on the number of cores or on R's generator", {
  set.seed(5); a <- homoeolog_support(ex$trees, ex$alleles, "O", replicates = 6)
  set.seed(6); b <- homoeolog_support(ex$trees, ex$alleles, "O", replicates = 6, cores = 2)
  expect_equal(a$membership, b$membership)
  expect_equal(a$scores, b$scores)
})

test_that("identical trees per locus give full support, wrong ones lower it", {
  same <- tree_sets(lapply(unclass(ex$trees), function(t) structure(list(t, t), class = "multiPhylo")))
  s <- homoeolog_support(same, ex$alleles, "O", replicates = 5)
  expect_equal(s$type, "trees")
  # two assignments of g7 are equally good, all other alleles are certain
  m <- s$membership
  expect_true(all(m$frequency[m$locus != "g7"] == 1))
  expect_true(any(m$frequency[m$locus == "g7"] < 1))
  expect_true(all(s$mul_tree$node.label[-1] == "1.00"))
  expect_equal(s$scores, rep(33, 5))
  set.seed(1)
  mixed <- tree_sets(lapply(unclass(ex$trees), function(t) {
    u <- t; u$tip.label <- sample(u$tip.label)
    structure(list(t, u), class = "multiPhylo")
  }))
  m <- homoeolog_support(mixed, ex$alleles, "O", replicates = 10)
  expect_lt(mean(m$membership$frequency[m$membership$reference]), 1)
  b <- homoeolog_support(mixed, ex$alleles, "O", type = "both", replicates = 4)
  expect_equal(b$type, "both")
})

test_that("subgenome numbers are matched before counting", {
  # replicates whose subgenomes are numbered the other way round
  r <- assign_homoeologs(ex$trees, ex$alleles, "O")
  sw <- r
  sw$pairings$subgenome <- 3L - sw$pairings$subgenome
  sw$mul_tree$tip.label <- chartr("12", "21", sw$mul_tree$tip.label)
  r$trees <- list(r$mul_tree); sw$trees <- list(sw$mul_tree)
  s <- summarise_support(list(r, sw, sw), r, "bootstrap")
  expect_true(all(s$membership$frequency == 1))
  expect_true(all(s$mul_tree$node.label[-1] == "1.00"))
})

test_that("unusable requests are errors", {
  f <- function(...) homoeolog_support(ex$trees, ex$alleles, "O", ...)
  expect_error(f(type = "trees"), "several gene trees")
  expect_error(f(replicates = 1), "replicates")
  expect_error(f(engine = "phylonet"), "built-in engine")
  expect_error(f(nonsense = 1), "nonsense")
  expect_error(homoeolog_support(ex$trees[1:2], ex$alleles[ex$alleles$locus %in% c("g1", "g2"), ], "O"),
               "at least 3 loci")
})

# Alleles of A-D, O (diploid) and T (tetraploid) from Newick trees.
support_table <- function(trees, ploidy = c(T = 4L)) {
  tips <- lapply(trees, `[[`, "tip.label")
  sp <- sub("_[^_]*$", "", unlist(tips))
  allele_table(rep(names(trees), lengths(tips)), unlist(tips), sp, sp,
               ifelse(sp %in% names(ploidy), ploidy[sp], 2L))
}
same_trees <- function(newick, k = 6) read_gene_trees(stats::setNames(rep(newick, k), paste0("g", seq_len(k))))

test_that("what the gene trees do not resolve gets low support", {
  # the relationships of A, B, C and D are unknown
  g <- same_trees("((O_a1,O_a2),((A_a1,A_a2,T_1,T_2),(B_a1,B_a2,T_3,T_4),(C_a1,C_a2),(D_a1,D_a2)));")
  s <- homoeolog_support(g, support_table(g), "O", replicates = 40)
  lab <- s$mul_tree$node.label[-1]
  cl <- lengths(clades(s$mul_tree))
  expect_equal(lab[cl == 2], c("1.00", "1.00"))              # (A,T) and (B,T)
  expect_equal(lab[cl == 6], "1.00")                         # ingroup
  expect_true(all(as.numeric(lab[cl %in% 3:5]) < 0.6))
  expect_equal(s$origins$parents, 2L)
  # nothing is known about the alleles of T
  g <- same_trees("((O_a1,O_a2),(((A_a1,A_a2),(B_a1,B_a2)),(T_1,T_2,T_3,T_4)));")
  for (method in c("permutation", "search")) {
    s <- homoeolog_support(g, support_table(g), "O", replicates = 40, method = method)
    m <- s$membership
    expect_lt(mean(m$frequency[m$reference]), 0.8)
  }
})

test_that("replicates without the closest diploids say nothing about the origin", {
  ab <- "((O_a1,O_a2),(((A_a1,A_a2),(T_1,T_2)),((B_a1,B_a2),(T_3,T_4))));"
  a <- "((O_a1,O_a2),(((A_a1,A_a2),(T_1,T_2)),(T_3,T_4)));"
  g <- read_gene_trees(c(g1 = ab, g2 = a, g3 = a, g4 = a, g5 = a))
  s <- homoeolog_support(g, support_table(g), "O", replicates = 30)
  expect_lt(s$origins$replicates[1], 30)
  expect_equal(s$origins$parents, 2L)
  expect_equal(s$origins$frequency, 1)
  expect_output(print(s), "replicates that have its closest diploids")
})

test_that("a polyploid may be missing from some replicates", {
  t2 <- "((O_a1,O_a2),(((A_a1,A_a2),(T_1,T_2)),((B_a1,B_a2),(T_3,T_4),(U_1,U_2))));"
  t1 <- "((O_a1,O_a2),(((A_a1,A_a2),(T_1,T_2)),((B_a1,B_a2),(T_3,T_4))));"
  g <- read_gene_trees(c(g1 = t2, g2 = t1, g3 = t1, g4 = t1))
  tab <- support_table(g, c(T = 4L, U = 4L))
  expect_no_warning(s <- homoeolog_support(g, tab, "O", type = "jackknife", subgenomes = c(U = 1)))
  expect_equal(s$replicates, 4)
  expect_equal(unique(s$membership$frequency[s$membership$polyploid == "U"]), 1)
})

test_that("the settings of the reference are used and checked", {
  r <- assign_homoeologs(ex$trees, ex$alleles, "O", subgenomes = c(T = 1))
  s <- homoeolog_support(ex$trees, ex$alleles, "O", replicates = 4, reference = r)
  expect_true(all(s$membership$frequency == 1))
  expect_equal(s$origins$parents, 1L)
  f <- function(...) homoeolog_support(ex$trees, ex$alleles, "O", replicates = 4, reference = r, ...)
  expect_error(f(subgenomes = c(T = 2)), "different `subgenomes`")
  expect_error(f(gene_trees = "unrooted"), "different `gene_trees`")
  expect_error(homoeolog_support(ex$trees[1:5], ex$alleles, "O", reference = r), "other loci")
  expect_error(homoeolog_support(ex$trees, ex$alleles, "C", reference = r), "outgroup")
  # the replicates may search less than the reference did
  r <- assign_homoeologs(ex$trees, ex$alleles, "O", method = "search", starts = 6, iterations = 6)
  s <- f(starts = 2, iterations = 1)
  expect_equal(s$replicates, 4)
  expect_equal(s$reference$settings$options$starts, 6)
})

test_that("pooled accessions get support values", {
  a <- ex$alleles
  a$accession[a$accession == "T" & a$allele %in% grep("^T[12]", a$allele, value = TRUE)] <- "T.b"
  s <- homoeolog_support(ex$trees, a, "O", replicates = 4, pool_accessions = TRUE, starts = 3, iterations = 3)
  expect_equal(unique(s$membership$polyploid), "T")
  expect_setequal(s$membership$accession, c("T", "T.b"))
})

test_that("a consensus is built from weighted clades", {
  t <- tree_from_clades(c("a", "b", "c d", "e", "f"), list(c("a", "b", "c d"), c("a", "b"), c("e", "f")),
                        c("0.90", "0.80", "0.70"))
  expect_equal(ape::write.tree(t), "(((a,b)0.80,c_d)0.90,(e,f)0.70);")
  expect_equal(tree_from_clades(c("a", "b"), list(), character())$Nnode, 1L)
})
