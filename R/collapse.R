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
#' as the trees: 0.7 for proportions, 70 for percentages. IQ-TREE can write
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
#' **Which threshold?** In simulations with trees estimated from short
#' sequences, removing the branches without length was the most useful step: it
#' raised the proportion of completely right MUL trees from 60% to 77% (200
#' sites, five loci). Removing branches with less than 50% support (ultrafast
#' bootstrap of IQ-TREE) as well made no difference, a threshold of 70% was slightly worse, and with 95% most of
#' the information was lost. Weak branches still count when many loci are
#' combined.
#'
#' **Roots**: collapse *after* [root_gene_trees()]. The two branches at the
#' root of a tree are one branch of the unrooted tree. They count as one, their
#' lengths are added, and a support value on one side holds for both. (Trees
#' that were estimated with a root, such as those of BEAST, have a value for
#' each side; then each side is judged by its own.) If one side of the root is a
#' single tip, the other side is never collapsed for its length. A tree stays
#' rooted, also if its root becomes a polytomy; `ape::write.tree()` cannot show
#' this if the tree has no branch lengths.
#'
#' @param trees Gene trees (see [read_gene_trees()]) or several per locus
#'   ([tree_sets()]).
#' @param support Collapse branches with less support than this.
#' @param length Collapse branches that are not longer than this.
#' @return The trees, in the same form and with the same names, with an
#'   attribute `"collapsed"`: a data frame with the number of internal
#'   `branches` per locus, how many of them were `collapsed`, and how many had
#'   `no_support` value (for tree sets, the sums over all trees). A branch that
#'   only separates a single tip at the root from all others is not counted,
#'   unless it has a support value.
#' @examples
#' t <- read_gene_trees(c(g1 = "(O:1,((A:1,B:1)45:0.1,(C:1,D:1)98:0.4)90:0.3);"))
#' ape::write.tree(collapse_branches(t, support = 70)[[1]])
#' @export
collapse_branches <- function(trees, support = NULL, length = NULL) {
  if (is.null(support) && is.null(length)) {
    stop("give a threshold: `support`, `length` or both.", call. = FALSE)
  }
  if (!is.null(support) && (!(is.numeric(support) || all(is.na(support))) || all(is.na(support)) ||
                              any(support < 0 | support > 100, na.rm = TRUE))) {
    stop("`support` must be a number, e.g. 0.7 (proportion) or 70 (percent).", call. = FALSE)
  }
  if (!is.null(length) && (!is.numeric(length) || base::length(length) != 1L || is.na(length) || length < 0)) {
    stop("`length` must be a single number, e.g. 1e-5.", call. = FALSE)
  }
  sets <- inherits(trees, "tree_sets")
  rooting <- attr(trees, "rooting")
  if (!sets) trees <- read_gene_trees(trees)
  loci <- if (sets) lapply(unclass(trees), unclass) else lapply(unclass(trees), list)
  loci <- lapply(loci, lapply, tidy_tree)
  values <- if (!is.null(support)) lapply(stats::setNames(nm = names(loci)), function(l) {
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
  # (the additional "/" keeps an empty last value)
  num <- lapply(strsplit(paste0(trimws(lab), "/"), "/", fixed = TRUE), function(x) suppressWarnings(as.numeric(x)))
  ok <- !vapply(num, function(x) all(is.na(x)), TRUE)
  ok[1L] <- FALSE
  if (any(lengths(num)[ok] != n)) {
    k <- lengths(num)[ok & lengths(num) != n][1L]
    stop("the node labels of ", where, " have ", k, " value(s), like \"", lab[ok & lengths(num) == k][1L],
         "\", but `support` has ", n, ". Give one threshold per value (NA to ignore one).", call. = FALSE)
  }
  if (any(ok)) out[ok, ] <- matrix(unlist(num[ok]), ncol = n, byrow = TRUE)
  out
}

# Proportions or percentages? Mixing them up would collapse all or nothing.
check_support_scale <- function(support, values) {
  none <- character()
  for (j in which(!is.na(support))) {
    top <- vapply(values, function(x) max(-Inf, unlist(lapply(x, function(m) m[, j])), na.rm = TRUE), 0)
    if (all(top == -Inf)) {
      stop("the trees have no support values (as node labels). For tree sets, collapse by `length`, ",
           "or make a consensus tree first (consensus_gene_trees()).", call. = FALSE)
    }
    none <- union(none, names(top)[top == -Inf])
    top <- top[top > 0]                         # 0 is the same on both scales
    if (!length(top)) next
    wrong <- if (support[j] > 1) top <= 1 else support[j] > 0 & top > 1
    if (any(wrong) && !all(wrong)) {
      stop("the support values are proportions in some loci (", paste(names(top)[top <= 1], collapse = ", "),
           ") and percentages in others (", paste(names(top)[top > 1], collapse = ", "),
           "). Collapse the two groups separately, each with its own `support`.", call. = FALSE)
    }
    if (any(wrong)) {
      stop("the support values of the trees go up to ", format(max(top)), ": give `support` ",
           if (support[j] > 1) paste0("as a proportion, e.g. ", format(support[j] / 100)) else
             paste0("in percent, e.g. ", format(support[j] * 100)), ".", call. = FALSE)
    }
  }
  if (length(none)) message("No support values in: ", paste(none, collapse = ", "))
}

SHORT <- 1e-5                 # programs give branches without a change 1e-6 or so

# Edges in the usual order, and no nodes with a single branch below them. The
# support value of such a node belongs to the next node if that has none.
tidy_tree <- function(tr) {
  rooted <- ape::is.rooted(tr)
  tr <- stats::reorder(tr, "cladewise")
  if (ape::has.singles(tr)) {
    nt <- length(tr$tip.label)
    if (!is.null(tr$node.label)) {
      single <- which(tabulate(tr$edge[, 1L]) == 1L)
      for (i in which(tr$edge[, 1L] %in% setdiff(single, nt + 1L) & tr$edge[, 2L] > nt)) {
        k <- tr$edge[i, ] - nt
        if (tr$node.label[k[2L]] %in% c("", NA)) tr$node.label[k[2L]] <- tr$node.label[k[1L]]
      }
    }
    tr <- stats::reorder(ape::collapse.singles(tr), "cladewise")
  }
  if (rooted && !ape::is.rooted(tr)) tr$root.edge <- 0
  tr
}

collapse_one <- function(tr, support, value, length) {
  nt <- base::length(tr$tip.label)
  child <- tr$edge[, 2L]
  inner <- child > nt
  top <- which(tr$edge[, 1L] == nt + 1L)
  two <- base::length(top) == 2L
  both <- two && all(inner[top])           # one branch of the unrooted tree
  drop <- logical(nrow(tr$edge))
  known <- logical(nrow(tr$edge))
  if (!is.null(support)) {
    v <- matrix(NA_real_, nrow(tr$edge), ncol(value))
    v[inner, ] <- value[child[inner] - nt, ]
    if (both) for (j in seq_len(ncol(v))) {
      x <- v[top, j]
      if (sum(is.na(x)) == 1L) v[top, j] <- x[!is.na(x)]
    }
    for (j in which(!is.na(support))) {
      known <- known | !is.na(v[, j])
      drop <- drop | (!is.na(v[, j]) & v[, j] < support[j])
    }
  }
  if (!is.null(length)) {
    len <- tr$edge.length
    if (both) len[top] <- sum(len[top])
    short <- inner & !is.na(len) & len <= length
    if (two && !both) short[top] <- FALSE
    drop <- drop | short
  }
  # Branches to count: the two at the root are one; opposite a single tip the
  # branch says nothing about the unrooted tree and counts only with a label.
  count <- inner
  if (both) count[top[1L]] <- FALSE else if (two) count[top] <- known[top]
  n <- c(sum(count), sum(drop & count), if (is.null(support)) 0L else sum(count & !known))
  if (both && any(drop[top]) && !drop[top[2L]]) n[2L] <- n[2L] + 1L
  if (any(drop)) {
    rooted <- ape::is.rooted(tr)
    len <- tr$edge.length
    tr$edge.length <- ifelse(drop, 0, 1)
    tr <- ape::di2multi(tr, tol = 0.5)
    tr$edge.length <- len[!drop]
    # still rooted, although the root is now a polytomy
    if (rooted && !ape::is.rooted(tr)) tr$root.edge <- 0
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
#'   proportions of trees with the clade. The trees have no branch lengths, and
#'   are rooted if all trees of the locus are rooted. A locus with a single tree
#'   keeps this tree as it is.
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
    if (base::length(tips) < 3L || base::length(x) == 1L) return(x[[1L]])
    rooted <- all(vapply(x, ape::is.rooted, TRUE))
    if (!rooted) x <- lapply(x, ape::root, outgroup = tips[1L], resolve.root = TRUE)
    cl <- lapply(x, function(t) unique(vapply(clades(t), paste, "", collapse = "\r")))
    f <- table(unlist(cl)) / base::length(x)
    f <- f[if (p == 0.5) f > 0.5 + EPS else f >= p - EPS]
    set <- strsplit(as.character(names(f)), "\r", fixed = TRUE)
    f <- f[lengths(set) < base::length(tips)]
    set <- set[lengths(set) < base::length(tips)]
    t <- tree_from_clades(tips, set, num_label(as.numeric(f)))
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
