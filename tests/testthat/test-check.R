test_that("check flags too many polyploid alleles and odd ploidy", {
  tr <- read_gene_trees(c(L1 = "((T1,T2),(T3,(T4,(T5,(A1,A2)))));"))
  tab <- allele_table("L1", c(paste0("T",1:5),"A1","A2"), c(rep("T",5),"A","A"), ploidy = c(rep(4L,5),2L,2L))
  chk <- check_alleles(tr, tab)
  expect_false(chk$ok); expect_match(paste(chk$problems$message, collapse=" "), "more alleles than ploidy")
  tab$ploidy[1:5] <- 3L
  expect_match(paste(check_alleles(tr, tab)$problems$message, collapse=" "), "even")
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
