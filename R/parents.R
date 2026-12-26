#' Which polyploids are parents of other polyploids?
#'
#' A polyploid can itself be the parent of another polyploid, usually of a higher ploidy: a
#' tetraploid can double to an octoploid, or cross with an octoploid to give a
#' dodecaploid. The higher polyploid then has the *whole* set of subgenomes of
#' its polyploid parent. In the MUL tree every subgenome of the parent has a
#' subgenome of the descendant next to it, with no diploid in between. This
#' function looks for such complete sets and explains each polyploid by as few
#' parents as possible, other polyploids and diploid lineages.
#'
#' @details
#' For every subgenome of a polyploid the closest relatives are the species in
#' the smallest clade that contains it and any diploid or any polyploid that can be
#' a parent. This depends on the ploidies: a polyploid with an even ploidy can have descendants of
#' higher ploidy, but also a triploid can come from a tetraploid (4x crossed with 2x); one with an odd ploidy
#' has to double its genome (3x to 6x). A polyploid counts as a parent if all its subgenomes are the
#' closest relatives of different subgenomes. It can be a parent several times
#' (`copies`): an octoploid that is a doubled tetraploid has it twice. Among
#' the possible explanations the one that covers most subgenomes is taken, and
#' then the one with the fewest parents. The subgenomes that remain come from
#' diploid lineages, named by their closest diploids. If they share only a part
#' of the genome of a polyploid, that polyploid is not a parent.
#'
#' What this can and cannot tell:
#' * The parent is the polyploid in the data *or a relative with the same
#'   genomes*, for example its extinct ancestor. Gene trees do not distinguish
#'   them, and the direction is taken from the ploidy.
#' * Two polyploids that arose independently from the same diploid species
#'   look similar. Then their subgenomes are not consistently next to each
#'   other, so look at the support: `homoeolog_support(...)$parents`.
#' * All polyploids have to be analysed together, which is the default
#'   (`refine`) of `method = "search"`. The permutation method assigns the
#'   alleles of every polyploid with the diploids only.
#'
#' @param x A result of [assign_homoeologs()], or a rooted MUL tree (`phylo`).
#' @param ploidy For a tree: the ploidies of the polyploids, for example
#'   `c(T = 4, X = 8)`; their subgenomes are the tips `T_1`, `T_2`, `X_1`, ...
#' @return A data frame with one row per polyploid and parent: `polyploid`,
#'   `parent` (a polyploid, or the closest diploids), `type` (`"polyploid"` or
#'   `"diploid lineage"`), `copies` (how many times this parent contributed all
#'   its genomes) and `subgenomes` (those that come from it).
#' @seealso [mul_to_network()] shows the same relationships as a network.
#' @examples
#' # T is a tetraploid with genomes from A and B, X = T + C a hexaploid
#' t <- ape::read.tree(text = "(O,(((A,(T_1,X_1)),(B,(T_2,X_2))),(C,X_3)));")
#' polyploid_parents(t, ploidy = c(T = 4, X = 6))
#' @export
polyploid_parents <- function(x, ploidy = NULL) {
  if (inherits(x, "polyploid_mdc")) {
    if (is.null(x$settings$ploidy)) stop("`x` was made with an older version; repeat the analysis.", call. = FALSE)
    return(parents_table(x$mul_tree, x$settings$n_subgenomes, x$settings$ploidy))
  }
  if (!inherits(x, "phylo")) stop("`x` must be a polyploid_mdc object or a phylo.", call. = FALSE)
  if (!is.numeric(ploidy) || is.null(names(ploidy)) || anyNA(ploidy)) {
    stop("`ploidy` must give the ploidy of every polyploid, e.g. c(T = 4, X = 8).", call. = FALSE)
  }
  n <- guess_subgenomes(x$tip.label, names(ploidy))
  if (any(n == 0L)) stop("no subgenomes in the tree: ", paste(names(n)[n == 0L], collapse = ", "), call. = FALSE)
  parents_table(x, n, ploidy)
}

# `n`, `ploidy`: number of subgenomes and ploidy, named by polyploid.
parents_table <- function(tree, n, ploidy) {
  tl <- tree_lineages(tree)
  lab <- tree$tip.label
  tips <- lapply(stats::setNames(nm = names(n)), function(p) subgenome_tips(lab, p, n[[p]]))
  dip <- setdiff(seq_along(lab), unlist(tips))
  rbind_all(lapply(names(n), function(p) {
    tp <- tips[[p]]
    if (!length(tp)) return(NULL)
    lower <- names(n)[may_descend(ploidy[names(n)], ploidy[[p]]) & lengths(tips) > 0L]
    known <- c(dip, unlist(tips[lower]))
    near <- lapply(tp, function(v) {
      while (tl$parent[v] > 0L && !any(tl$below[[v]] %in% known)) v <- tl$parent[v]
      intersect(tl$below[[v]], known)
    })
    only_poly <- !vapply(near, function(s) any(s %in% dip), TRUE)
    # fits[[q]]: which subgenomes of p (rows) can come from those of q (columns)
    fits <- lapply(tips[lower], function(tq) {
      m <- vapply(tq, function(t) only_poly & vapply(near, function(s) t %in% s, TRUE), logical(length(tp)))
      matrix(m, length(tp))
    })
    most <- vapply(fits, function(m) min(colSums(m)), 0)
    from <- best_cover(fits[most > 0], most[most > 0], length(tp))
    # in a fixed order: the subgenome numbers have no meaning
    q <- unique(from$parent[!is.na(from$parent)])
    rows <- lapply(q[order(-ploidy[q], q)], function(q) {
      k <- which(from$parent %in% q)
      data.frame(polyploid = p, parent = q, type = "polyploid", copies = length(k) %/% length(tips[[q]]),
                 subgenomes = paste(lab[tp[k]], collapse = ", "), stringsAsFactors = FALSE)
    })
    left <- which(is.na(from$parent))
    if (length(left)) {
      txt <- vapply(tp[left], function(v) {
        while (tl$parent[v] > 0L && !any(tl$below[[v]] %in% dip)) v <- tl$parent[v]
        paste(sort(lab[intersect(tl$below[[v]], dip)]), collapse = " + ")
      }, "")
      rows <- c(rows, lapply(sort(unique(txt), method = "radix"), function(d) {
        k <- left[txt == d]
        data.frame(polyploid = p, parent = d, type = "diploid lineage", copies = length(k),
                   subgenomes = paste(lab[tp[k]], collapse = ", "), stringsAsFactors = FALSE)
      }))
    }
    rbind_all(rows)
  }))
}

# Combination of parents (with repeats) that covers most of `p` subgenomes,
# then with the fewest parents. Returns the parent of every subgenome or NA.
best_cover <- function(fits, most, p) {
  best <- list(parent = rep(NA_character_, p), covered = 0L, n = 0L)
  size <- vapply(fits, ncol, 1L)
  try_from <- function(q, copies) {
    used <- sum(copies * size)
    if (q > length(fits)) {
      n <- sum(copies)
      if (!n || used < best$covered || (used == best$covered && n >= best$n)) return(invisible())
      # columns: every copy of every parental subgenome, then "none"
      m <- do.call(cbind, lapply(which(copies > 0L), function(k) do.call(cbind, rep(list(fits[[k]]), copies[k]))))
      who <- rep(names(fits), copies * size)
      w <- cbind(m * 1, matrix(0, p, p - used))
      a <- best_matching(w)
      if (sum(w[cbind(seq_len(p), a)]) == used) best <<- list(parent = who[a], covered = used, n = n)
      return(invisible())
    }
    for (k in 0:min(most[q], (p - used) %/% size[q])) {
      copies[q] <- k
      try_from(q + 1L, copies)
    }
  }
  if (length(fits)) try_from(1L, integer(length(fits)))
  best
}

# "T + near C" / "T (2x)" for every polyploid.
parents_text <- function(pt) {
  vapply(split(pt, factor(pt$polyploid, unique(pt$polyploid))), function(d) {
    paste0(ifelse(d$type == "polyploid", d$parent, paste0("near ", d$parent)),
           ifelse(d$copies > 1L, paste0(" (", d$copies, "x)"), ""), collapse = "; ")
  }, "")
}
