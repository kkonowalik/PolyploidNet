example_data <- function() {
  read_matlab_input(system.file("extdata", "example.txt", package = "PolyploidNet"), c(T = 4L))
}

mainz_data <- function() {
  suppressMessages(read_matlab_input(
    system.file("extdata", "Input_Mainz.txt", package = "PolyploidNet"),
    c(LPS119_7 = 4L, LPS150_1 = 4L, LPS168_9 = 6L, LPS189 = 6L)))
}

# Simulated gene trees with a polyploid "T" (tips T_1.. of the species tree)
# and the allele table that goes with them.
simulated_data <- function(newick, n_loci, ploidy, alleles = 2L, seed = 1L) {
  set.seed(seed)
  g <- simulate_gene_trees(ape::read.tree(text = newick), n_loci, alleles)
  list(trees = g, alleles = table_for(g, ploidy))
}

table_for <- function(g, ploidy) {
  d <- do.call(rbind, lapply(names(g), function(l) {
    t <- if (inherits(g[[l]], "phylo")) g[[l]] else g[[l]][[1L]]
    s <- sub("^T_.*", "T", sub("_a[0-9]+$", "", t$tip.label))
    data.frame(locus = l, allele = t$tip.label, sp = s, stringsAsFactors = FALSE)
  }))
  allele_table(d$locus, d$allele, d$sp, d$sp, ifelse(d$sp == "T", ploidy, 2L))
}

# Extra lineages straight from the definition, for a rooted gene tree without
# polytomies: maximal clades of the gene tree with all alleles in the cluster.
slow_extra_lineages <- function(gene, species_of, st) {
  nt <- length(gene$tip.label)
  below <- c(as.list(gene$tip.label), lapply(ape::prop.part(gene), function(i) gene$tip.label[i]))
  parent <- integer(nt + gene$Nnode); parent[gene$edge[, 2]] <- gene$edge[, 1]
  pp <- ape::prop.part(st)
  cl <- c(as.list(st$tip.label), lapply(pp[-1], function(i) st$tip.label[i]))
  sum(vapply(cl, function(A) {
    inside <- vapply(below, function(b) all(species_of[b] %in% A), TRUE)
    n <- sum(inside & !(parent > 0L & inside[pmax(parent, 1L)]))
    max(n - 1, 0)
  }, 0))
}

# All rooted binary trees on the labels, as Newick text without ";".
all_rooted_trees <- function(x) {
  if (length(x) == 1L) return(x)
  out <- character()
  for (m in seq_len(2^(length(x) - 1L)) - 1L) {
    left <- c(TRUE, bitwAnd(m, 2^(seq_len(length(x) - 1L) - 1L)) > 0)
    if (all(left)) next
    g <- expand.grid(all_rooted_trees(x[left]), all_rooted_trees(x[!left]), stringsAsFactors = FALSE)
    out <- c(out, paste0("(", g[[1]], ",", g[[2]], ")"))
  }
  out
}

random_tree <- function(tips, polytomies = 0) {
  t <- ape::rtree(length(tips))
  t$tip.label <- sample(tips)
  t$edge.length[t$edge[, 2] > length(tips) & stats::runif(nrow(t$edge)) < polytomies] <- 0
  t <- ape::di2multi(t, 1e-8)
  t$edge.length <- NULL
  t
}
