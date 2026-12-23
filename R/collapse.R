#' Collapse weakly supported branches of gene trees
#'
#' Programs that estimate trees return fully resolved ones even if the
#' sequences say nothing about some branches. The search for the assignment
#' with the fewest extra lineages takes every branch at face value, so
#' arbitrary branches add noise. This function removes branches with low
#' support or (practically) no length. The result has polytomies, which count
#' as their best resolution for the species tree (see [assign_homoeologs()]).
#'
#' @details
#' **Support** is read from the node labels: bootstrap values or posterior
#' probabilities as written by most programs, and the probabilities in the
#' consensus trees of MrBayes and TreeAnnotator (`prob=`, `posterior=`), which
#' [read_gene_trees()] reads as node labels. Give `support` on the same scale
#' as the trees: 0.7 for probabilities, 70 for percentages. IQ-TREE can write
#' two values (`"85.3/97"`); then give two thresholds, for example
#' `c(80, 95)`, or `NA` for a value that should be ignored. A branch is
#' collapsed if any of its values is too low. Branches without a value are
#' kept.
#'
#' **Length**: maximum likelihood programs give branches without any
#' substitution a tiny length (1e-6 in IQ-TREE) instead of zero. `length =
#' 1e-5` removes those. Use a value far below one substitution per sequence (1
#' divided by the number of sites).
#'
#' **Roots**: collapse *after* [root_gene_trees()]. The two branches at the
#' root of a tree are one branch of the unrooted tree and are treated as one.
#' If one side of the root is a single tip, the other side is never collapsed
#' for its length.
#'
#' @param trees Gene trees (see [read_gene_trees()]) or several per locus
#'   ([tree_sets()]).
#' @param support Collapse branches with less support than this.
#' @param length Collapse branches that are not longer than this.
#' @return The trees, in the same form and with the same names, with an
#'   attribute `"collapsed"`: a data frame with the number of internal
#'   `branches` per locus, how many of them were `collapsed`, and how many had
#'   `no_support` value (for tree sets, the sums over all trees).
#' @examples
#' t <- read_gene_trees(c(g1 = "(O:1,((A:1,B:1)45:0.1,(C:1,D:1)98:0.4)90:0.3);"))
#' ape::write.tree(collapse_branches(t, support = 70)[[1]])
#' @export
collapse_branches <- function(trees, support = NULL, length = NULL) {
  if (is.null(support) && is.null(length)) {
    stop("give a threshold: `support`, `length` or both.", call. = FALSE)
  }
  if (!is.null(support) && (!(is.numeric(support) || all(is.na(support))) || all(is.na(support)) ||
                              any(support < 0, na.rm = TRUE))) {
    stop("`support` must be a number, e.g. 0.7 (probabilities) or 70 (percent).", call. = FALSE)
  }
  if (!is.null(length) && (!is.numeric(length) || base::length(length) != 1L || is.na(length) || length < 0)) {
    stop("`length` must be a single number, e.g. 1e-5.", call. = FALSE)
  }
  sets <- inherits(trees, "tree_sets")
  rooting <- attr(trees, "rooting")
  if (!sets) trees <- read_gene_trees(trees)
  loci <- if (sets) lapply(unclass(trees), unclass) else lapply(unclass(trees), list)
  values <- if (!is.null(support)) lapply(names(loci), function(l) {
    lapply(loci[[l]], node_support, n = base::length(support), where = l)
  })
  if (!is.null(support)) check_support_scale(support, values)
  if (!is.null(length)) {
    no <- names(loci)[!vapply(loci, function(x) all(vapply(x, function(t) !is.null(t$edge.length), TRUE)), TRUE)]
    if (base::length(no)) stop("`length` needs trees with branch lengths; none in: ", paste(no, collapse = ", "), call. = FALSE)
  }
  info <- data.frame(locus = names(loci), branches = 0L, collapsed = 0L, no_support = 0L, stringsAsFactors = FALSE)
  out <- lapply(seq_along(loci), function(i) {
    lapply(seq_along(loci[[i]]), function(k) {
      r <- collapse_one(loci[[i]][[k]], support, if (!is.null(support)) values[[i]][[k]], length)
      info[i, 2:4] <<- info[i, 2:4] + r$n
      r$tree
    })
  })
  if (is.null(support)) info$no_support <- NA_integer_
  keep <- attributes(trees)
  out <- if (sets) lapply(out, structure, class = "multiPhylo") else lapply(out, `[[`, 1L)
  attributes(out) <- keep
  attr(out, "rooting") <- rooting
  attr(out, "collapsed") <- info
  out
}

# Support values of the internal nodes, one column per value; NA if there is
# none (always for the root).
node_support <- function(tr, n, where) {
  out <- matrix(NA_real_, tr$Nnode, n)
  lab <- tr$node.label
  if (is.null(lab)) return(out)
  lab[is.na(lab)] <- ""
  v <- strsplit(trimws(lab), "/", fixed = TRUE)
  num <- lapply(v, function(x) suppressWarnings(as.numeric(x)))
  ok <- lengths(num) > 0L & !vapply(num, anyNA, TRUE)
  ok[1L] <- FALSE
  if (any(lengths(num)[ok] != n)) {
    k <- lengths(num)[ok & lengths(num) != n][1L]
    stop("the node labels of ", where, " have ", k, " value(s), like \"", lab[ok & lengths(num) == k][1L],
         "\", but `support` has ", n, ". Give one threshold per value (NA to ignore one).", call. = FALSE)
  }
  if (any(ok)) out[ok, ] <- matrix(unlist(num[ok]), ncol = n, byrow = TRUE)
  out
}

# Probabilities or percentages? Mixing them up would collapse all or nothing.
check_support_scale <- function(support, values) {
  for (j in which(!is.na(support))) {
    v <- unlist(lapply(values, function(x) lapply(x, function(m) m[, j])))
    v <- v[!is.na(v)]
    if (!length(v)) {
      stop("the trees have no support values (as node labels). For tree sets, collapse by `length`, ",
           "or make a consensus tree first (consensus_gene_trees()).", call. = FALSE)
    }
    if (support[j] > 1 && max(v) <= 1) {
      stop("the support values of the trees are at most ", format(max(v)), ": give `support` as a proportion, e.g. ",
           format(support[j] / 100), ".", call. = FALSE)
    }
    if (support[j] > 0 && support[j] < 1 && max(v) > 1) {
      stop("the support values of the trees go up to ", format(max(v)), ": give `support` in percent, e.g. ",
           format(support[j] * 100), ".", call. = FALSE)
    }
  }
}

SHORT <- 1e-5                 # programs give branches without a change 1e-6 or so

collapse_one <- function(tr, support, value, length) {
  nt <- base::length(tr$tip.label)
  child <- tr$edge[, 2L]
  inner <- child > nt
  top <- which(tr$edge[, 1L] == nt + 1L)
  both <- base::length(top) == 2L && all(inner[top])           # one branch of the unrooted tree
  drop <- logical(nrow(tr$edge))
  missing <- 0L
  if (!is.null(support)) {
    v <- matrix(NA_real_, nrow(tr$edge), ncol(value))
    v[inner, ] <- value[child[inner] - nt, ]
    if (both) for (j in seq_len(ncol(v))) {
      x <- v[top, j]
      if (sum(is.na(x)) == 1L) v[top, j] <- x[!is.na(x)]
    }
    for (j in which(!is.na(support))) drop <- drop | (!is.na(v[, j]) & v[, j] < support[j])
    # the branch at the root of a tree rooted on a single tip needs no support
    trivial <- if (base::length(top) == 2L && !both) top else integer()
    missing <- sum(rowSums(is.na(v[, !is.na(support), drop = FALSE])) > 0L & inner & !seq_along(child) %in% c(trivial, if (both) top[1L]))
  }
  if (!is.null(length)) {
    len <- tr$edge.length
    if (both) len[top] <- sum(len[top])
    short <- inner & !is.na(len) & len <= length
    if (base::length(top) == 2L && !both) short[top] <- FALSE
    drop <- drop | short
  }
  one <- seq_along(child) != top[1L] | !both                   # the two at the root count once
  n <- c(sum(inner & one), sum(drop & one), missing)
  if (any(drop)) {
    len <- tr$edge.length
    tr$edge.length <- ifelse(drop, 0, 1)
    tr <- ape::di2multi(tr, tol = 0.5)
    tr$edge.length <- len[!drop]
    # still rooted, although the root is now a polytomy
    if (base::length(top) == 2L && is.null(tr$root.edge) && sum(tr$edge[, 1L] == nt + 1L) > 2L) tr$root.edge <- 0
  }
  list(tree = tr, n = n)
}

#' Majority-rule consensus of the trees of each locus
#'
#' Summarises the trees of every locus (a posterior sample, bootstrap trees or
#' equally parsimonious trees) by one tree with polytomies. It has the clades
#' that are in more than half of the trees (`p = 0.5`), or in all of them
#' (`p = 1`, strict consensus). Unlike a single best tree it says nothing where
#' the trees disagree.
#'
#' @param sets A [tree_sets()] object.
#' @param p Smallest proportion of the trees with a clade: from 0.5 (more than
#'   half) to 1 (all).
#' @return A `multiPhylo` with one tree per locus. The node labels are the
#'   proportions of trees with the clade. The trees are rooted if all trees of
#'   the locus are rooted.
#' @seealso [collapse_branches()]; [homoeolog_support()], which uses all the
#'   trees instead of a summary.
#' @examples
#' s <- tree_sets(list(g1 = ape::read.tree(text = c(
#'   "(O,((A,B),(C,D)));", "(O,((A,B),(C,D)));", "(O,(((A,B),C),D));"))))
#' ape::write.tree(consensus_gene_trees(s)[[1]])
#' @export
consensus_gene_trees <- function(sets, p = 0.5) {
  if (!inherits(sets, "tree_sets")) {
    stop("`sets` must be a tree_sets object (several trees per locus, see tree_sets()).", call. = FALSE)
  }
  if (!is.numeric(p) || base::length(p) != 1L || is.na(p) || p < 0.5 || p > 1) {
    stop("`p` must be a proportion from 0.5 to 1.", call. = FALSE)
  }
  out <- lapply(unclass(sets), function(x) {
    x <- unclass(x)
    tips <- x[[1L]]$tip.label
    if (base::length(tips) < 3L) return(x[[1L]])
    rooted <- all(vapply(x, ape::is.rooted, TRUE))
    if (!rooted) x <- lapply(x, ape::root, outgroup = tips[1L], resolve.root = TRUE)
    cl <- lapply(x, function(t) unique(vapply(clades(t), paste, "", collapse = "\r")))
    f <- table(unlist(cl)) / base::length(x)
    f <- f[if (p == 0.5) f > 0.5 + EPS else f >= p - EPS]
    set <- strsplit(as.character(names(f)), "\r", fixed = TRUE)
    t <- tree_from_clades(tips, set, format(round(as.numeric(f), 3), trim = TRUE, drop0trailing = TRUE))
    if (!rooted) {
      t <- ape::unroot(t)
      t$node.label[1L] <- ""                  # was the branch to a single tip
      return(t)
    }
    if (!ape::is.rooted(t)) t$root.edge <- 0
    t
  })
  structure(out, class = "multiPhylo")
}
