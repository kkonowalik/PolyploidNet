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
  expect_output(v <- withVisible(print(x)))
  expect_false(v$visible)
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
  expect_equal(s$polyploid, "T")
  expect_equal(s$origin, "allo")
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

make_result2 <- function() {
  x <- make_result()
  x$mul_tree <- ape::read.tree(text = paste0(
    "(O:1,(C:3,(('L. alpina_1':2,B:2):5,('L. alpina_2':4,('X(1)_1':2,'X(1)_2':2):1):5):6):2);"))
  x$mul_tree$tip.label <- gsub("'", "", x$mul_tree$tip.label)
  x$pairings <- data.frame(
    accession = rep(c("L. alpina", "X(1)"), each = 4),
    locus = rep(c("L1", "L1", "L2", "L2"), 2),
    subgenome = rep(c(1L, 2L, 1L, 2L), 2),
    alleles = c("a1", "a2", "a3", "a4", "b1", "b2", "b3", "b4"),
    stringsAsFactors = FALSE)
  x
}

test_that("tip colours use exact accession names", {
  x <- make_result2()
  cols <- mul_tip_colors(x)
  tips <- x$mul_tree$tip.label
  names(cols) <- tips
  expect_equal(unname(cols[c("O", "C", "B")]), rep("black", 3))
  a <- cols[c("L. alpina_1", "L. alpina_2")]
  b <- cols[c("X(1)_1", "X(1)_2")]
  expect_true(all(a != "black") && all(b != "black"))
  expect_equal(length(unique(a)), 1L)
  expect_equal(length(unique(b)), 1L)
  expect_false(a[[1]] == b[[1]])
})

test_that("plot copes with odd accession names and user tip.color", {
  x <- make_result2()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(x))
  expect_no_error(plot(x, tip.color = "red"))
  expect_no_error(plot(x, tip.color = "red", main = "m"))
})

test_that("print shows every accession block", {
  out <- capture.output(print(make_result2()))
  expect_true(any(grepl("^L. alpina$", out)))
  expect_true(any(grepl("^X\\(1\\)$", out)))
})

test_that("print shows PhyloNet's own score only when it differs", {
  x <- make_result()
  x$phylonet_extra_lineages <- 33
  out <- capture.output(print(x))
  expect_true("Extra lineages: 33" %in% out)
  expect_false(any(grepl("own rooting", out)))
  x$extra_lineages <- 193; x$phylonet_extra_lineages <- 195
  expect_output(print(x), "Extra lineages: 193 \\(PhyloNet's own rooting: 195\\)")
  x$phylonet_extra_lineages <- NULL
  expect_true("Extra lineages: 193" %in% capture.output(print(x)))
})

test_that("print lists notes, and nothing when there are none", {
  x <- make_result()
  expect_false(any(grepl("Notes", capture.output(print(x)))))
  x$notes <- character(0)
  expect_false(any(grepl("Notes", capture.output(print(x)))))
  x$notes <- c("T: locus L3 was dropped", "another note")
  out <- capture.output(print(x))
  i <- which(out == "Notes:")
  expect_length(i, 1L)
  expect_equal(out[i + 1:2], c("  T: locus L3 was dropped", "  another note"))
})

# Titles (main) drawn on the current device.
plot_titles <- function() {
  p <- grDevices::recordPlot()
  unlist(lapply(p[[1]], function(e) {
    if (identical(e[[2]][[1]]$name, "C_title")) e[[2]][[2]]
  }))
}

test_that("plot(main = NULL) draws no title; the default title gives the score", {
  x <- make_result()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  grDevices::dev.control("enable")
  plot(x)
  expect_equal(plot_titles(), "MUL tree (33 extra lineages)")
  plot(x, main = NULL)
  expect_null(plot_titles())
  plot(x, main = "custom")
  expect_equal(plot_titles(), "custom")
})

test_that("tip colours ignore NA subgenomes", {
  x <- make_result()
  x$pairings$subgenome[2] <- NA
  expect_no_error(cols <- mul_tip_colors(x))
  names(cols) <- x$mul_tree$tip.label
  expect_true(all(cols[c("T_1", "T_2")] != "black"))
  x$pairings$subgenome <- NA_integer_
  expect_equal(unname(mul_tip_colors(x)), rep("black", 6))
})

test_that("labels with special characters are written as valid Newick", {
  ex <- example_data()
  a <- ex$alleles
  a$species[a$species == "A"] <- "O'Neil"; a$species[a$species == "B"] <- "alpina [2x]"
  a$species[a$species == "C"] <- "L. alpina"
  r <- assign_homoeologs(ex$trees, a, "O")
  f <- tempfile(); write_mul_tree(r, f)
  expect_setequal(ape::read.tree(f)$tip.label, c("O", "O-Neil", "alpina_-2x-", "L._alpina", "T_1", "T_2"))
  expect_equal(newick_labels(c("a b", "a_b", "a b")), c("a_b", "a_b_1", "a_b"))
  expect_output(print(r), "O-Neil", fixed = TRUE)
})

test_that("the search does not claim that there are no ties", {
  ex <- example_data()
  r <- assign_homoeologs(ex$trees, ex$alleles, "O", method = "search", starts = 1, iterations = 0)
  if (!nrow(r$ties)) expect_output(print(r), "none found (the search", fixed = TRUE) else expect_output(print(r), "equally good")
})
