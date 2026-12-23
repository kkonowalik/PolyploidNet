# R side of the built-in MDC engine (src/mdc.cpp).

# Gene trees as flat arrays with children before their parent: a list of
# list(parent, leaf, weight, locus), 0-based; `alleles` gives the allele
# index of every tip label.
encode_trees <- function(trees, alleles, weights = rep(1, length(trees)),
                         locus = seq_along(trees)) {
  lapply(seq_along(trees), function(i) {
    tr <- trees[[i]]
    e <- ape::reorder.phylo(tr, "postorder")$edge
    nt <- length(tr$tip.label)
    if (nt == 1L) {
      nodes <- 1L; par <- -1L
    } else {
      nodes <- c(e[, 2L], nt + 1L)
      par <- c(match(e[, 1L], nodes) - 1L, -1L)
    }
    leaf <- rep(-1L, length(nodes))
    tip <- nodes <= nt
    leaf[tip] <- match(tr$tip.label[nodes[tip]], alleles) - 1L
    if (anyNA(leaf)) stop("internal error: gene-tree tip without an allele", call. = FALSE)
    list(as.integer(par), as.integer(leaf), as.numeric(weights[i]), as.integer(locus[i] - 1L))
  })
}

# .Call() that turns an interrupt inside the engine into an interrupt of R: the
# C++ code has to clean up first and reports it as an error.
call_engine <- function(...) {
  tryCatch(.Call(...), error = function(e) {
    if (!identical(conditionMessage(e), "interrupted by the user")) stop(e)
    signalCondition(structure(list(message = "", call = NULL), class = c("interrupt", "condition")))
    invokeRestart("abort")
  })
}

# Search settings: solve exactly up to `exact_max` leaves (the time grows as
# 3^leaves: about 0.5 ms for 12, 1 s for 18); above that, a heuristic with
# `restarts` perturbed restarts and at most `max_clusters` gene-tree clusters.
engine_control <- function(exact_max, max_clusters = 4000L, restarts = 0L) {
  as.integer(c(exact_max, max_clusters, restarts))
}

# Best species tree for one assignment. `sp`: species index (1-based) of every
# allele, NA or 0 for alleles left out; `labels`: species labels.
engine_mdc <- function(enc, sp, labels, outgroup = integer(), unrooted = FALSE,
                       control = engine_control(16L, restarts = 100L), max_trees = 100L) {
  sp[is.na(sp)] <- 0L
  r <- call_engine(C_mdc, enc, as.integer(sp - 1L), length(labels), as.integer(outgroup - 1L),
             unrooted, control, as.integer(max_trees))
  names(r) <- c("score", "newick", "exact", "n_opt", "alternatives")
  relabel <- function(nwk) {
    t <- if (grepl("(", nwk, fixed = TRUE)) ape::read.tree(text = nwk) else {
      structure(list(edge = matrix(c(2L, 1L), 1L), tip.label = sub(";", "", nwk), Nnode = 1L),
                class = "phylo")
    }
    t$tip.label <- labels[as.integer(t$tip.label)]
    t
  }
  r$tree <- relabel(r$newick)
  r$alternatives <- structure(lapply(r$alternatives, relabel), class = "multiPhylo")
  r
}

# Scores of the best species trees for many assignments (columns of `spm`).
engine_batch <- function(enc, spm, nsp, outgroup = integer(), unrooted = FALSE,
                         control = engine_control(12L, restarts = 3L)) {
  spm[is.na(spm)] <- 0L
  storage.mode(spm) <- "integer"
  call_engine(C_mdc_batch, enc, spm - 1L, as.integer(nsp), as.integer(outgroup - 1L), unrooted,
        control)
}

# Extra lineages of every branch of a fixed species tree (any shape) with tip
# labels among `labels`; returns the tree with them as branch lengths.
engine_score_tree <- function(enc, sp, labels, tree, unrooted = FALSE) {
  sp[is.na(sp)] <- 0L
  nt <- length(tree$tip.label)
  tr <- ape::reorder.phylo(tree, "postorder")
  below <- vector("list", nt + tr$Nnode)
  for (i in seq_len(nt)) below[[i]] <- match(tr$tip.label[i], labels)
  for (i in seq_len(nrow(tr$edge))) {
    p <- tr$edge[i, 1L]
    below[[p]] <- c(below[[p]], below[[tr$edge[i, 2L]]])
  }
  sets <- lapply(below[tr$edge[, 2L]], function(x) as.integer(x - 1L))
  x <- call_engine(C_cluster_cost, enc, as.integer(sp - 1L), length(labels), sets, unrooted)
  tr$edge.length <- x
  list(tree = tr, extra_lineages = sum(x))
}

# Search for the best assignment (src/search.cpp). `groups`: the allele indices
# of every accession and locus, and the species index they are `known` to belong
# to, if any; `units`: labels (species indices) and the
# capacity of each polyploid. `best_tree`: every locus uses the one of its
# trees that fits best; `trees` then gives them for every assignment. `first`:
# number of the first start (start 1 begins with the loci with most alleles).
# `trees`: with `use_start` and `best_tree`, the gene trees to begin with.
engine_search <- function(enc, sp, nsp, groups, units, outgroup = integer(), unrooted = FALSE,
                          starts = 5L, iterations = 20L, use_start = FALSE,
                          exact_max = 10L, max_clusters = 2000L, max_ties = 100L,
                          best_tree = FALSE, first = 1L, trees = integer()) {
  sp[is.na(sp)] <- 0L
  g <- lapply(groups, function(x) {
    known <- if (is.null(x$known)) rep(0L, length(x$alleles)) else x$known
    known[is.na(known)] <- 0L
    list(as.integer(x$locus - 1L), as.integer(x$unit - 1L), as.integer(x$alleles - 1L), as.integer(known - 1L))
  })
  u <- lapply(units, function(x) list(as.integer(x$labels - 1L), as.integer(x$cap)))
  r <- call_engine(C_search, enc, as.integer(sp - 1L), as.integer(nsp), g, u,
             as.integer(outgroup - 1L), unrooted,
             as.integer(c(starts, iterations, use_start, exact_max, max_clusters, max_ties,
                          best_tree, first)), as.integer(trees - 1L))
  list(score = r[[1L]], assignments = r[[2L]] + 1L, start_scores = r[[3L]], trees = r[[4L]] + 1L)
}

# Extra lineages on a fixed binary tree by the fast evaluator (for tests).
engine_eval_tree <- function(enc, sp, labels, tree, unrooted = FALSE) {
  sp[is.na(sp)] <- 0L
  nt <- length(tree$tip.label)
  e <- ape::reorder.phylo(tree, "postorder")$edge
  nodes <- c(e[, 2L], nt + 1L)
  kids <- split(match(e[, 2L], nodes) - 1L, factor(e[, 1L], levels = nodes))
  two <- lengths(kids) == 2L
  left <- right <- rep(-1L, length(nodes))
  left[two] <- vapply(kids[two], `[`, 1L, 1L); right[two] <- vapply(kids[two], `[`, 1L, 2L)
  species <- rep(-1L, length(nodes))
  species[!two] <- match(tree$tip.label[nodes[!two]], labels) - 1L
  .Call(C_eval_tree, enc, as.integer(sp - 1L), length(labels), left, right, species, unrooted)
}
