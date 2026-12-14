make_result <- function(ties = TRUE) {
  tree <- ape::read.tree(text = "(O:1,(C:3,((T_1:2,B:2):5,(A:4,T_2:3):5):6):2);")
  structure(list(
    pairings = data.frame(
      accession = "T", locus = c("L1", "L1", "L2", "L2"),
      subgenome = c(1L, 2L, 1L, 2L),
      alleles = c("T4g1,T3g1", "T1g1", "T2g1", "T5g1,T6g1"),
      stringsAsFactors = FALSE),
    step1 = data.frame(accession = "T", locus = c("L1", "L1", "L2", "L2"),
                       candidate = c(1L, 2L, 1L, 2L), mapping = "x",
                       extra_lineages = c(3, 4, 5, 6),
                       chosen = c(TRUE, FALSE, TRUE, FALSE),
                       stringsAsFactors = FALSE),
    step2 = data.frame(accession = "T", candidate = 1:2, assignment = "x",
                       extra_lineages = c(33, 35), chosen = c(TRUE, FALSE),
                       stringsAsFactors = FALSE),
    ties = if (ties) {
      data.frame(accession = "T", step = "step2", locus = NA_character_,
                 n_tied = 2L, stringsAsFactors = FALSE)
    } else {
      data.frame(accession = character(), step = character(),
                 locus = character(), n_tied = integer())
    },
    mul_tree = tree,
    extra_lineages = 33,
    settings = list(command = "MDC", branch_lengths = TRUE,
                    phylonet_version = "3.8.2", jar = "x.jar", call = NULL)
  ), class = "polyploid_mdc")
}

test_that("print shows summary, ties and tree", {
  x <- make_result()
  expect_output(print(x), "Extra lineages: 33")
  expect_output(print(x), "Ties")
  expect_output(print(x), "T step2: 2 equally good candidates")
  expect_output(print(x), "PolyploidNet result \\(MDC, PhyloNet 3.8.2\\)")
  expect_output(print(x), "T_1")
  expect_identical(withVisible(print(x))$visible, FALSE)
  expect_output(print(make_result(FALSE)), "Ties: none")
})

test_that("print truncates long lines", {
  x <- make_result()
  x$pairings$alleles[1] <- paste(rep("LongAlleleName", 20), collapse = ",")
  out <- capture.output(print(x))
  expect_true(all(nchar(out[!grepl("^\\(", out)]) <= 100))
})

test_that("summary tabulates per accession", {
  s <- summary(make_result())
  expect_s3_class(s, "data.frame")
  expect_equal(s$accession, "T")
  expect_equal(s$loci, 2L)
  expect_equal(s$step1_runs, 4L)
  expect_equal(s$step2_runs, 2L)
  expect_equal(s$best_score, 33)
  expect_equal(s$ties, 1L)
})

test_that("write_mul_tree round-trips", {
  x <- make_result()
  f <- tempfile(fileext = ".nwk")
  on.exit(unlink(f))
  expect_identical(withVisible(write_mul_tree(x, f))$visible, FALSE)
  expect_identical(write_mul_tree(x, f), f)
  expect_equal(ape::Ntip(ape::read.tree(f)), 6L)
  expect_error(write_mul_tree(list(), f), "polyploid_mdc")
})

test_that("plot runs", {
  x <- make_result()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(x))
  expect_no_error(plot(x, main = "custom"))
})
