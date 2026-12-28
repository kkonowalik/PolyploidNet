test_that("make_ids gives per-row allele IDs and per-species/per-accession IDs", {
  tab <- allele_table(c("g1", "g1", "g1", "g2", "g2"), c("A1", "B1", "T1", "A1", "T1"),
                      c("A", "B", "T", "A", "T"), c("A", "B", "T", "A", "T"), c(2, 2, 4, 2, 4))
  ids <- make_ids(tab)
  expect_equal(ids$table$allele_id, paste0("a", 1:5))
  expect_equal(ids$table$species_id, c("s1", "s2", "s3", "s1", "s3"))
  expect_equal(ids$pseudo("s3", 2), "s3_2")
  tr <- ape::read.tree(text = "((s1,s3_2),(s2,s3_1));")
  expect_setequal(back_labels(tr, ids)$tip.label, c("A", "B", "T_1", "T_2"))
})

test_that("make_ids uses the species column for diploids and the accession for polyploids", {
  tab <- allele_table(c("g1", "g1", "g1"), c("x1", "y1", "p1"),
                      c("acc1", "acc2", "P"), c("L. alpina", "L. alpina", "Pspec"), c(2, 2, 4))
  ids <- make_ids(tab)
  expect_equal(ids$table$species_id, c("s1", "s1", "s2"))
  tr <- ape::read.tree(text = "(s1,(s2_1,s2_2));")
  expect_setequal(back_labels(tr, ids)$tip.label, c("L. alpina", "P_1", "P_2"))
})

test_that("the number of subgenomes covers odd ploidies and `subgenomes`", {
  tab <- allele_table("g1", c("A1", "t1", "h1"), c("A", "Tri", "Hex"), ploidy = c(2L, 3L, 6L))
  u <- make_ids(tab)$units
  expect_equal(vapply(u, `[[`, "", "name"), c("Tri", "Hex"))
  expect_equal(vapply(u, `[[`, 1L, "p"), c(2L, 3L))
  expect_equal(vapply(u, `[[`, 1L, "cap"), c(2L, 2L))
  u <- make_ids(tab, subgenomes = c(Hex = 2))$units
  expect_equal(u[[2]]$p, 2L)
  expect_equal(u[[2]]$cap, 4L)                       # the other one holds at least 2
  expect_error(make_ids(tab, subgenomes = c(Hex = 7)), "more than 6")
  expect_error(make_ids(tab, subgenomes = c(Nope = 1)), "Nope")
})

test_that("pooling uses the species of polyploids, but never mixes ploidies", {
  tab <- allele_table("g1", c("A1", "x1", "y1"), c("A", "x", "y"), c("A", "S", "S"), c(2L, 4L, 4L))
  ids <- make_ids(tab, pool = TRUE)
  expect_length(ids$units, 1L)
  expect_equal(ids$units[[1]]$name, "S")
  expect_equal(ids$table$species_id, c("s1", "s2", "s2"))
  tab$ploidy[3] <- 6L
  # accessions with different ploidies stay apart, also from the diploids of their species
  u <- make_ids(tab, pool = TRUE)$units
  expect_equal(vapply(u, `[[`, "", "name"), c("S 4x", "S 6x"))
  tab <- rbind(tab, allele_table("g1", c("z1", "w1", "v1"), c("z", "w", "v"), c("S", "Z", "Z"), c(2L, 4L, 4L)))
  ids <- make_ids(tab, pool = "Z")
  expect_equal(vapply(ids$units, `[[`, "", "name"), c("x", "y", "Z"))
  expect_equal(unname(ids$labels[ids$table$species_id[4]]), "S")
  expect_error(make_ids(tab, pool = c("Z", "A")), "not a polyploid species of the allele table: A")
})

test_that("clashing species and subgenome names are an error", {
  tab <- allele_table("g1", c("a", "t"), c("T_1", "T"), ploidy = c(2L, 4L))
  expect_error(make_ids(tab), "more than one species or subgenome: T_1")
})

test_that("polyploids can be chosen by accession or by species", {
  tab <- data.frame(locus = "g1", allele = paste0("t", 1:9), species = c("A", "T", "T", "T", "T", "U", "U", "V", "W"),
                    accession = c("A1", "T1", "T1", "T2", "T2", "U1", "U2", "V", "x"), ploidy = c(2L, 4L, 4L, 4L, 4L, 4L, 6L, 4L, 4L))
  ctx <- function(pool) { x <- make_ids(tab, pool = pool); list(tab = x$table, plans = x$units) }
  expect_equal(chosen_polyploids(NULL, ctx(FALSE)), c("T1", "T2", "U1", "U2", "V", "x"))
  expect_equal(chosen_polyploids(c("V", "T"), ctx(FALSE)), c("V", "T1", "T2"))
  expect_equal(chosen_polyploids(c("T2", "T", "W"), ctx(FALSE)), c("T2", "T1", "x"))      # every one once
  expect_equal(chosen_polyploids(c("T", "U"), ctx(TRUE)), c("T", "U 4x", "U 6x"))
  expect_equal(chosen_polyploids(c("T", "U 6x"), ctx("U")), c("T1", "T2", "U 6x"))
  expect_error(chosen_polyploids(c("T", "A", "Z"), ctx(FALSE)), "Not a polyploid of the allele table: A, Z")
  expect_length(chosen_polyploids(character(), ctx(FALSE)), 0L)
  # accessions are pooled by themselves only if there are many, and never if single ones were chosen
  expect_true(many_lineages(tab, most = 10))
  expect_true(many_lineages(tab, c("T", "U"), most = 8))
  expect_false(many_lineages(tab, "T", most = 8))
  expect_false(many_lineages(tab, c("T", "U1"), most = 1))
})
