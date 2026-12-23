test_that("check flags too many polyploid alleles and odd ploidy", {
  tr <- read_gene_trees(c(L1 = "((T1,T2),(T3,(T4,(T5,(A1,A2)))));"))
  tab <- allele_table("L1", c(paste0("T",1:5),"A1","A2"), c(rep("T",5),"A","A"), ploidy = c(rep(4L,5),2L,2L))
  chk <- check_alleles(tr, tab)
  expect_false(chk$ok); expect_match(paste(chk$problems$message, collapse=" "), "more alleles than ploidy")
  tab$ploidy[1:5] <- 3L
  # an odd ploidy is fine, but not more alleles than it
  expect_match(paste(check_alleles(tr, tab)$problems$message, collapse=" "), "more alleles than ploidy.*5 > 3")
  tab$ploidy[1:5] <- 5L
  expect_true(check_alleles(tr, tab)$ok)
})
test_that("check flags table/tree mismatches, NA ploidy, outgroup, warnings, notes", {
  tr <- read_gene_trees(c(L1 = "((T1,A1),(A2,(A3,Z)));"))
  tab <- allele_table("L1", c("T1","A1","A2","A3","Q"), c("T","A","A","A","A"),
                      species = c("T","A","A","A","A"), ploidy = c(4L,2L,2L,2L,2L))
  chk <- check_alleles(tr, tab, outgroup = "NOPE")
  m <- paste(chk$problems$message, collapse = " | ")
  expect_match(m, "not in the allele table"); expect_match(m, "not in any tree")
  expect_match(m, "outgroup"); expect_match(m, "polyploid accession T has 1")
  tab2 <- allele_table("L1", c("T1","A1","A2","A3","Z"), c("T","A","A","A","A"), ploidy = c(NA,2,2,2,2))
  expect_match(paste(check_alleles(tr, tab2)$problems$message, collapse = " "), "missing ploidy")
  tab3 <- allele_table("L1", c("T1","A1","A2","A3","Z"), "A", ploidy = 2L)
  chk3 <- check_alleles(tr, tab3)
  expect_true(chk3$ok); expect_true("warning" %in% chk3$problems$level)
  expect_equal(names(chk3$problems), c("level", "message"))
  ok <- allele_table("L1", c("T1","A1","A2","A3","Z"), c("A","B","C","D","E"), ploidy = 2L)
  expect_equal(nrow(check_alleles(tr, ok)$problems), 0)
  expect_output(print(chk), "Allele check")
})
test_that("label assigned to two accessions is an error", {
  tr <- read_gene_trees(c(L1 = "(A,B);"))
  tab <- allele_table("L1", c("A","A","B"), c("X","Y","Y"), ploidy = 2L)
  expect_match(paste(check_alleles(tr, tab)$problems$message, collapse = " "), "two accessions")
})
test_that("plot_alleles runs", {
  x <- read_matlab_input(ex <- system.file("extdata", "example.txt", package = "PolyploidNet"), c(T = 4L))
  pdf(NULL); on.exit(dev.off())
  expect_no_error(plot_alleles(x$trees, x$alleles, "g1"))
  expect_null(plot_alleles(x$trees, x$alleles, 2))
})
test_that("template output with an unmatched tip checks cleanly (no R error)", {
  tr <- read_gene_trees(c(L1 = "((A1,B1),X);"))
  tab <- allele_table_template(tr, accessions = c("A", "B"))
  tab$ploidy <- 2L
  chk <- expect_no_warning(check_alleles(tr, tab))
  expect_false(chk$ok)
  expect_match(paste(chk$problems$message, collapse = " "), "allele X at locus L1 has no accession")
  tab$ploidy[tab$allele == "A1"] <- NA
  chk2 <- expect_no_warning(check_alleles(tr, tab))
  expect_match(paste(chk2$problems$message, collapse = " "), "missing ploidy")
})
test_that("diploid rows without a species are an error", {
  tr <- read_gene_trees(c(L1 = "((A1,B1),(C1,T1));"))
  tab <- allele_table("L1", c("A1", "B1", "C1", "T1"), c("A", "B", "C", "T"),
                      species = c("A", NA, "", "T"), ploidy = c(2L, 2L, 2L, 4L))
  chk <- check_alleles(tr, tab)
  expect_false(chk$ok)
  m <- chk$problems$message[chk$problems$level == "error"]
  expect_length(grep("no species", m), 2L)
  expect_match(paste(m, collapse = " "), "B1")
  expect_match(paste(m, collapse = " "), "C1")
})
test_that("pseudo-diploid labels that clash with species labels are an error", {
  tr <- read_gene_trees(c(L1 = "((A1,B1),(T1,T2));"))
  tab <- allele_table("L1", c("A1", "B1", "T1", "T2"), c("A", "B", "T", "T"),
                      species = c("A", "T_2", "T", "T"), ploidy = c(2L, 2L, 4L, 4L))
  chk <- check_alleles(tr, tab)
  expect_false(chk$ok)
  expect_match(paste(chk$problems$message, collapse = " "), "T_2")
  ex <- read_matlab_input(system.file("extdata", "example.txt", package = "PolyploidNet"), c(T = 4L))
  ex$alleles$species[ex$alleles$species == "A"] <- "T_1"
  expect_error(assign_homoeologs(ex$trees, ex$alleles, "O", jar = "/nonexistent"), "T_1")
})
test_that("check survives a table where no row has an accession", {
  tr <- read_gene_trees(c(L1 = "((A1,B1),X);"))
  tab <- allele_table_template(tr, accessions = "ZZ")
  tab$ploidy <- 2L
  chk <- expect_no_warning(check_alleles(tr, tab))
  expect_false(chk$ok)
  expect_match(paste(chk$problems$message, collapse = " "), "has no accession")
  expect_equal(dim(chk$counts), c(0L, 1L))
})
test_that("duplicate tip labels within a tree are an error", {
  tr <- read_gene_trees(c(L1 = "((A1,B1),(A1,T1));", L2 = "((A1,B1),T1);"))
  tab <- allele_table(rep(c("L1", "L2"), each = 3), rep(c("A1", "B1", "T1"), 2),
                      rep(c("A", "B", "T"), 2), ploidy = 2L)
  chk <- check_alleles(tr, tab)
  expect_false(chk$ok)
  m <- chk$problems$message[chk$problems$level == "error"]
  expect_length(m, 1L)
  expect_match(m, "L1"); expect_match(m, "A1")
})
test_that("unrooted gene trees get a note", {
  tr <- read_gene_trees(c(L1 = "(A1,B1,(C1,D1));", L2 = "((A1,B1),(C1,D1));"))
  tab <- allele_table(rep(c("L1", "L2"), each = 4), rep(c("A1", "B1", "C1", "D1"), 2),
                      rep(c("A", "B", "C", "D"), 2), ploidy = 2L)
  chk <- check_alleles(tr, tab)
  expect_true(chk$ok)
  expect_equal(chk$problems$level, "note")
  expect_match(chk$problems$message, "gene tree L1 is unrooted")
})
test_that("polytomies get a note and are kept", {
  mz <- system.file("extdata", "Input_Mainz.txt", package = "PolyploidNet")
  x <- suppressMessages(read_matlab_input(mz, c(LPS119_7 = 4L, LPS150_1 = 4L, LPS168_9 = 6L, LPS189 = 6L)))
  chk <- check_alleles(x$trees, x$alleles, outgroup = "IA2170")
  m <- chk$problems$message[chk$problems$level == "note"]
  expect_match(m, "gene tree g1 has 4 polytomies; they are kept as they are \\(not resolved\\)", all = FALSE)
  expect_match(m, "gene tree g5 has 2 polytomies", all = FALSE)
  expect_match(m, "root_gene_trees", all = FALSE)
  expect_equal(sum(grepl("has [0-9]+ polytom", m)), 5L)
  # unrooted basal trichotomy alone is not a polytomy; a 4-way root is
  tr <- read_gene_trees(c(L1 = "(A1,B1,(C1,D1));", L2 = "(A1,B1,C1,D1);", L3 = "((A1,B1,C1),D1);"))
  tab <- allele_table(rep(c("L1", "L2", "L3"), each = 4), rep(c("A1", "B1", "C1", "D1"), 3),
                      rep(c("A", "B", "C", "D"), 3), ploidy = 2L)
  m <- check_alleles(tr, tab)$problems$message
  expect_false(any(grepl("gene tree L1 has", m)))
  expect_match(m, "gene tree L2 has 1 polytomy;", all = FALSE)
  expect_match(m, "gene tree L3 has 1 polytomy;", all = FALSE)
})
test_that("plot_alleles marks polyploids with unknown ploidy", {
  tr <- read_gene_trees(c(L1 = "((A1,B1),(C1,T1));"))
  tab <- allele_table("L1", c("A1", "B1", "C1", "T1"), c("A", "B", "C", "T"), ploidy = c(2L, 2L, NA, 4L))
  pdf(NULL); on.exit(dev.off())
  expect_no_error(plot_alleles(tr, tab, "L1"))
  expect_equal(plot_alleles_legend(tr[["L1"]], tab[tab$locus == "L1", ])$legend,
               c("T", "C (ploidy unknown)", "diploid"))
})

test_that("loci without a gene tree are noted and left out", {
  ex <- example_data()
  chk <- check_alleles(ex$trees[1:3], ex$alleles, "O")
  expect_true(chk$ok)
  expect_match(chk$problems$message, "locus g4 of the allele table has no gene tree; its 12 row", all = FALSE)
  r <- assign_homoeologs(ex$trees[1:3], ex$alleles, "O")
  expect_setequal(r$pairings$locus, c("g1", "g2", "g3"))
})

test_that("factors, tibble-like tables and ploidies as text are accepted", {
  ex <- example_data()
  a <- as.data.frame(lapply(as.data.frame(ex$alleles), factor), stringsAsFactors = TRUE)
  expect_true(check_alleles(ex$trees, a, "O")$ok)
  expect_equal(assign_homoeologs(ex$trees, a, "O")$extra_lineages, 33)
  b <- as.data.frame(ex$alleles); b$ploidy <- b$ploidy + 0.5
  expect_error(check_alleles(ex$trees, b), "whole number")
  expect_error(check_alleles(ex$trees, b[1:3]), "no column species, ploidy")
})

test_that("an accession given as outgroup is explained", {
  ex <- example_data()
  a <- ex$alleles; a$species[a$species == "O"] <- "Outgroupia"
  chk <- check_alleles(ex$trees, a, "O")
  expect_match(chk$problems$message, "this is an accession; its species is Outgroupia", all = FALSE)
})

test_that("unrooted gene trees give a warning when used as rooted", {
  ex <- example_data()
  u <- ex$trees; for (i in seq_along(u)) u[[i]] <- ape::unroot(u[[i]])
  expect_warning(assign_homoeologs(u, ex$alleles, "O"), "10 of 10 gene trees are unrooted")
  expect_no_warning(assign_homoeologs(u, ex$alleles, "O", gene_trees = "unrooted"))
  expect_warning(compare_subgenomes(u, ex$alleles, "O", starts = 1, iterations = 0), "unrooted")
})
