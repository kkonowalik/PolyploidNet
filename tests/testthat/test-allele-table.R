test_that("allele_table recycles and sets class", {
  t <- allele_table("L1", c("a", "b"), "X", ploidy = 4)
  expect_s3_class(t, "allele_table"); expect_equal(nrow(t), 2)
  expect_type(t$ploidy, "integer"); expect_equal(t$species, c("X", "X"))
})
test_that("template uses longest accession prefix", {
  tr <- read_gene_trees(c(L1 = "((LPS168_9_1,LPS168_2),(LPS16_1,X1));"))
  tab <- allele_table_template(tr, accessions = c("LPS16", "LPS168", "LPS168_9"))
  expect_equal(tab$accession[match(c("LPS168_9_1","LPS168_2","LPS16_1"), tab$allele)], c("LPS168_9","LPS168","LPS16"))
  expect_equal(tab$note[tab$allele == "X1"], "no matching accession")
})
test_that("template guesses accessions and CSV round-trips", {
  tr <- read_gene_trees(c(L1 = "((T1_1_2,T1_L1),(A_3,B));"))
  tab <- allele_table_template(tr)
  expect_equal(tab$accession[match(c("T1_1_2", "T1_L1", "A_3", "B"), tab$allele)], c("T1", "T1", "A", "B"))
  expect_true(all(tab$note == "guessed"))
  f <- tempfile(fileext = ".csv")
  tab$ploidy <- 2L
  allele_table_template(tr, file = f)
  r <- read_allele_table(f)
  expect_s3_class(r, "allele_table"); expect_equal(nrow(r), 4)
  writeLines("locus,allele\nL1,a", f)
  expect_error(read_allele_table(f), "missing column")
})
