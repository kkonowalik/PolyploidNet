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

test_that("polyploid parents need the whole set of subgenomes", {
  f <- function(nwk, ...) polyploid_parents(rt(nwk), ploidy = c(...))
  # X = T + C
  p <- f("(O,(((A,(T_1,X_1)),(B,(T_2,X_2))),(C,X_3)));", T = 4, X = 6)
  x <- p[p$polyploid == "X", ]
  expect_equal(x$parent, c("T", "C"))
  expect_equal(x$type, c("polyploid", "diploid lineage"))
  expect_equal(x$subgenomes, c("X_1, X_2", "X_3"))
  expect_equal(p$parent[p$polyploid == "T"], c("A", "B"))
  # X = T doubled, whatever the order of the nodes
  p <- f("(O,((A,((T_1,X_1),X_2)),(B,((X_3,X_4),T_2))));", T = 4, X = 8)
  expect_equal(p$copies[p$parent == "T"], 2L)
  expect_equal(sum(p$polyploid == "X"), 1L)
  # only one genome shared: not a parent
  p <- f("(O,(((A,(T_1,X_1)),(B,T_2)),(C,(X_2,X_3))));", T = 4, X = 6)
  expect_equal(p$parent[p$polyploid == "X"], c("A", "C"))
  expect_equal(p$copies[p$polyploid == "X"], 1:2)
  # a diploid in between: not a parent
  p <- f("(O,(((A,X_1),T_1),((B,X_2),(T_2,X_3))));", T = 4, X = 6)
  expect_false("polyploid" %in% p$type)
  # 12x = 8x + 4x, and the 8x = 4x + 4x
  p <- f(paste0("(O,(((A,((T_1,Y_5),(E_1,Y_1))),(B,((T_2,Y_6),(E_2,Y_2)))),",
                "((C,(U_1,(E_3,Y_3))),(D,(U_2,(E_4,Y_4))))));"), T = 4, U = 4, E = 8, Y = 12)
  expect_equal(p$parent[p$polyploid == "Y"], c("E", "T"))
  expect_equal(p$parent[p$polyploid == "E"], c("T", "U"))
  expect_equal(unname(parents_text(p)[c("Y", "T")]), c("E; T", "near A; near B"))
  # the order does not depend on the numbers of the subgenomes
  swap <- function(t, x) { i <- match(names(x), t$tip.label); t$tip.label[i] <- x; t }
  t <- rt("(O,(((A,(T_1,X_1)),(B,(T_2,X_2))),((C,X_3),(D,X_4))));")
  u <- swap(t, c(X_1 = "X_4", X_4 = "X_1", X_2 = "X_3", X_3 = "X_2"))
  expect_equal(polyploid_parents(u, c(T = 4, X = 8))[, 1:4], polyploid_parents(t, c(T = 4, X = 8))[, 1:4])
  expect_equal(polyploid_parents(u, c(T = 4, X = 8))$parent, c("A", "B", "T", "C", "D"))
  # a triploid from a tetraploid, but not the other way round
  v <- ape::read.tree(text = "(O,(((A,(T_1,X_1)),(B,(T_2,X_2))),(C,X_3)));")
  expect_equal(polyploid_parents(v, c(T = 4, X = 3))$parent, c("A", "B", "T", "C"))
  expect_equal(polyploid_parents(v, c(T = 3, X = 4))$parent, c("A", "B", "A", "B", "C"))
  expect_error(polyploid_parents(rt("(O,(A,T_1));"), c(X = 4)), "no subgenomes")
  expect_error(polyploid_parents(rt("(O,(A,T_1));")), "ploidy")
})

test_that("polyploid parents are found from gene trees and get support", {
  st <- ape::multi2di(rt("(O:9,(((A:2,(T_1:1,X_1:1):1):2,(B:2,(T_2:1,X_2:1):1):2):2,(C:1,X_3:1):5):3);"))
  set.seed(3)
  tr <- simulate_gene_trees(st, n_loci = 8)
  tips <- lapply(tr, `[[`, "tip.label")
  sp <- sub("_.*", "", unlist(tips))
  pl <- c(T = 4L, X = 6L)
  tab <- allele_table(rep(names(tr), lengths(tips)), unlist(tips), sp, sp, ifelse(sp %in% names(pl), pl[sp], 2L))
  r <- assign_homoeologs(tr, tab, "O", method = "search", starts = 4, iterations = 5)
  p <- polyploid_parents(r)
  expect_equal(p$parent[p$polyploid == "X"], c("T", "C"))
  expect_output(print(r), "X (6x): T; near C", fixed = TRUE)
  s <- homoeolog_support(tr, tab, "O", reference = r, replicates = 4)
  expect_gt(s$parents$frequency[s$parents$polyploid == "X" & s$parents$parents == "T; near C"], 0.5)
  pp <- s$polyploid_parents
  expect_equal(pp[1, c("polyploid", "parent")], data.frame(polyploid = "X", parent = "T"))
  expect_gte(pp$frequency[1], s$parents$frequency[s$parents$polyploid == "X"][1])
  expect_lte(pp$frequency[1], 1)
  expect_output(print(s), "T of X: [0-9]+% \\*")
})

test_that("a triploid can have three different genomes", {
  st <- rt("(O:9,((A:1,T_1:1):4,((B:1,T_2:1):2,(C:1,T_3:1):2):2):4);")
  set.seed(2)
  tr <- simulate_gene_trees(st, n_loci = 6)
  # one allele per subgenome
  tr[] <- lapply(tr, function(t) ape::drop.tip(t, grep("^T_[123]_a2$", t$tip.label)))
  tips <- lapply(tr, `[[`, "tip.label")
  sp <- sub("_.*", "", unlist(tips))
  tab <- allele_table(rep(names(tr), lengths(tips)), unlist(tips), sp, sp, ifelse(sp == "T", 3L, 2L))
  k <- compare_subgenomes(tr, tab, "O", k = 1:3)
  expect_true(all(k$saved[2:3] > 2))
  r <- assign_homoeologs(tr, tab, "O", subgenomes = c(T = 3))
  expect_setequal(polyploid_origins(r)$closest_diploids, c("A", "B", "C"))
  expect_error(assign_homoeologs(tr, tab, "O", subgenomes = c(T = 4)), "cannot have more than 3")
})

test_that("a PhyloNet run without a network shows PhyloNet's own message", {
  ex <- example_data()
  local_mocked_bindings(
    phylonet_jar = function(...) "fake.jar",
    run_phylonet = function(...) structure(c("", paste0("InferNetwork_MP_Allopp (", strrep("g1, ", 200), ")")),
                                           stderr = "java.lang.OutOfMemoryError: Java heap space"))
  err <- tryCatch(infer_network_phylonet(ex$trees, ex$alleles), error = conditionMessage)
  expect_match(err, "returned no network.*OutOfMemoryError.*InferNetwork_MP_Allopp")
  expect_lt(max(nchar(strsplit(err, "\n")[[1]])), 170)
})

test_that("a PhyloNet run that ends silently is repeated once", {
  ex <- example_data()
  runs <- 0
  local_mocked_bindings(
    phylonet_jar = function(...) "fake.jar",
    run_phylonet = function(...) {
      runs <<- runs + 1
      structure(if (runs != 2) "InferNetwork_MP_Allopp (g1)" else
        c("Inferred Network #1:", "(s1,s2);", "Total number of extra lineages: 3"), stderr = character(0))
    })
  expect_message(n <- infer_network_phylonet(ex$trees, ex$alleles), "once more")
  expect_equal(c(runs, n$extra_lineages), c(2, 3))
  expect_error(suppressMessages(infer_network_phylonet(ex$trees, ex$alleles)), "returned no network")
  expect_equal(runs, 4)
})
