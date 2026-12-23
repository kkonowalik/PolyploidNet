rt <- function(s) ape::read.tree(text = s)

test_that("origins: auto, allo, and several subgenomes from one parent", {
  o <- polyploid_origins(rt("(O,(C,((B,T_1),(A,(T_2,T_3)))));"), "T")
  expect_equal(o$origin, c("allo", "allo"))
  expect_equal(o$closest_diploids, c("B", "A"))
  expect_equal(o$subgenomes, c("T_1", "T_2, T_3"))
  expect_equal(o$clades, c(1L, 1L))
  # one parent, though the subgenomes are not sisters
  o <- polyploid_origins(rt("(O,(B,((A,T_1),T_2)));"), "T")
  expect_equal(o$origin, "auto")
  expect_equal(o$clades, 2L)
  o <- polyploid_origins(rt("(O,((A,B),(T_1,T_2)));"), "T")
  expect_equal(o$closest_diploids, "A + B")
  # names with regular-expression characters, and names that start alike
  o <- polyploid_origins(rt("(O,((A,X.1_1),(B,(X.1_2,X.11_1))));"), c("X.1", "X.11"))
  expect_equal(o$polyploid, c("X.1", "X.1", "X.11"))
  expect_error(polyploid_origins(rt("(A,B);")), "polyploids")
})

test_that("MUL trees are folded into networks", {
  f <- function(s, p) mul_to_network(rt(s), p)
  expect_equal(f("(O,((A,(T_1,T_2)),B));", "T")$newick, "(O,((A,T),B));")
  n <- f("(O,(C,((B,T_1),(A,T_2))));", "T")
  expect_equal(n$hybrids, data.frame(hybrid = "#H1", species = "T", parents = 2L))
  expect_s3_class(n$evonet, "evonet")
  expect_setequal(n$evonet$tip.label, c("A", "B", "C", "O", "T"))
  expect_equal(nrow(n$evonet$reticulation), 1)
  expect_equal(f("(O,((A,H_1),((B,H_2),(C,H_3))));", "H")$hybrids$parents, 3L)
  # an allopolyploid ancestor of two species is one hybridisation
  n <- f("(O,((A,(T_1,U_1)),(B,(T_2,U_2))));", c("T", "U"))
  expect_equal(n$hybrids$species, "T, U")
  expect_equal(nrow(n$hybrids), 1)
})

# Extended Newick -> nested key with every hybrid reference replaced by its
# subtree and the children sorted.
network_key <- function(nwk) {
  tok <- regmatches(nwk, gregexpr("[(),]|[^(),;]+", nwk))[[1]]
  pos <- 0L; sub <- list()
  node <- function() {
    pos <<- pos + 1L
    if (tok[pos] != "(") return(tok[pos])
    kids <- list()
    repeat {
      kids[[length(kids) + 1L]] <- node()
      pos <<- pos + 1L
      if (tok[pos] == ")") break
    }
    nx <- if (pos < length(tok)) tok[pos + 1L] else ""
    if (startsWith(nx, "#")) {
      pos <<- pos + 1L
      sub[[nx]] <<- if (length(kids) == 1L) kids[[1L]] else kids
      return(nx)
    }
    kids
  }
  key <- function(x) {
    if (is.list(x)) return(paste0("(", paste(sort(vapply(x, key, "")), collapse = ","), ")"))
    if (startsWith(x, "#")) key(sub[[x]]) else x
  }
  key(node())
}

test_that("unfolding a network gives the MUL tree back, and no tip is left empty", {
  set.seed(2)
  for (i in 1:40) {
    t <- ape::rtree(12)
    t$tip.label <- sample(c(LETTERS[1:5], paste0("X_", 1:3), paste0("Y_", 1:2), paste0("Z_", 1:2)))
    t$edge.length <- NULL
    n <- mul_to_network(t, c("X", "Y", "Z"))
    expect_setequal(n$evonet$tip.label, c(LETTERS[1:5], "X", "Y", "Z"))
    m <- t; m$tip.label <- sub("_[0-9]+$", "", m$tip.label)
    want <- network_key(ape::write.tree(m))
    # identical sister groups count once
    repeat {
      k <- gsub("\\(([A-Z]),\\1\\)", "\\1", want)
      if (k == want) break
      want <- network_key(paste0(k, ";"))
    }
    expect_equal(network_key(n$newick), want)
  }
})

test_that("networks can be printed, plotted and written", {
  n <- mul_to_network(rt("(O,(C,((B,T_1),(A,T_2))));"), "T")
  expect_output(print(n), "1 hybrid node")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_no_error(plot(n))
  expect_no_error(plot(mul_to_network(rt("(O,(A,(T_1,T_2)));"), "T")))
  f <- tempfile(); write_network(n, f)
  expect_equal(readLines(f), n$newick)
  expect_error(write_network(1, f), "polyploid_network")
})

test_that("PhyloNet's network method agrees on the example (PhyloNet live)", {
  jar <- network_jar()
  ex <- example_data()
  n <- infer_network_phylonet(ex$trees, ex$alleles, jar = jar, runs = 2)
  expect_equal(n$extra_lineages, 33)
  expect_equal(n$hybrids$species, "T")
  expect_equal(n$hybrids$parents, 2L)
  sets <- tree_sets(lapply(unclass(ex$trees), function(t) structure(list(t, t), class = "multiPhylo")))
  expect_equal(infer_network_phylonet(sets, ex$alleles, jar = jar, runs = 2)$extra_lineages, 33)
  expect_error(infer_network_phylonet(ex$trees, ex$alleles, hybrids = "A", jar = jar), "not a polyploid")
})

test_that("a diploid called like a subgenome is a diploid", {
  ex <- example_data()
  a <- ex$alleles; a$species[a$species == "C"] <- "T_3"        # T has T_1 and T_2 only
  r <- assign_homoeologs(ex$trees, a, "O")
  o <- polyploid_origins(r)
  expect_equal(nrow(o), 2L)
  expect_match(mul_to_network(r)$newick, "T_3")
  s <- homoeolog_support(ex$trees, a, "O", replicates = 4)
  expect_equal(unique(s$origins$parents), 2L)
  a$species[a$species == "T_3"] <- "T_2"
  expect_error(assign_homoeologs(ex$trees, a, "O"), "subgenome label T_2")
})

test_that("a polyploid with the name of a diploid stays apart in the network", {
  n <- mul_to_network(rt("(O,((B,A_1),(A,A_2)));"), "A")
  expect_equal(sort(ape::read.evonet(text = n$newick)$tip.label), c("A", "A_polyploid", "B", "O"))
})

test_that("labels that differ only in special characters are not merged", {
  t <- rt("(O,((X,T_1),(Y,T_2)));")
  t$tip.label[t$tip.label == "X"] <- "L. alpina"; t$tip.label[t$tip.label == "Y"] <- "L._alpina"
  n <- mul_to_network(t, "T")
  expect_equal(nrow(n$hybrids), 1L)
  expect_equal(n$hybrids$species, "T")
})

test_that("every hybrid finds a place in the plot if there is one", {
  t <- rt("(((Z_1,Y_1),((((X_1,Y_2),A),(Y_3,B)),(Z_2,X_2))),O);")
  n <- mul_to_network(t, c("X", "Y", "Z"))
  expect_true(all(nzchar(n$evonet$tip.label)))
})
