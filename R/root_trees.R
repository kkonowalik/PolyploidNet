#' Root gene trees on an outgroup species
#'
#' MrBayes and similar programs write unrooted trees, but the extra lineages
#' are counted on rooted gene trees, so unrooted trees give misleading scores.
#' This roots every gene tree on the alleles of the outgroup species.
#' Polytomies are never resolved, apart from the new root, which is always
#' bifurcating. (Alternatively, `assign_homoeologs(gene_trees = "unrooted")`
#' needs no roots.)
#'
#' For each locus the outgroup alleles present in that tree are found.
#' If they form a monophyletic group the tree is rooted on that clade
#' (`"outgroup clade"`). If they are not monophyletic the tree is rooted on the
#' first outgroup allele in table order (`"first outgroup allele"`), and if no
#' outgroup allele is present, or all the tips are outgroup alleles, the tree
#' is left unchanged (`"not rooted"`). A message lists the loci not rooted on
#' the full outgroup clade. Branch lengths and support values (node labels) stay
#' with their branches; at the new root, one of the two branches gets the whole
#' length. A tree that already has this root is not changed.
#'
#' @param trees Gene trees (see [read_gene_trees()]), or several per locus
#'   ([tree_sets()]).
#' @param alleles An [allele_table()].
#' @param outgroup Name(s) of the outgroup species (diploids in the `species`
#'   column of the table).
#' @return A `multiPhylo` of the rooted trees with the names of `trees`, and an
#'   attribute `"rooting"`: a `data.frame` with columns `locus`, `method` and
#'   `tips` (the outgroup alleles used, comma-separated). For tree sets, a
#'   `tree_sets` object, and the attribute has one row per locus and method
#'   with the number of `trees` instead of `tips`.
#' @export
root_gene_trees <- function(trees, alleles, outgroup) {
  if (!is.character(outgroup) || !length(outgroup) || anyNA(outgroup)) {
    stop("`outgroup` must be the name of a species.", call. = FALSE)
  }
  a <- table_df(alleles)
  a <- a[is.na(a$ploidy) | a$ploidy == 2L, , drop = FALSE]      # never root on a polyploid
  bad <- setdiff(outgroup, a$species)
  if (length(bad)) stop(outgroup_error(bad, a), call. = FALSE)
  if (inherits(trees, "tree_sets")) return(root_tree_sets(trees, a, outgroup))
  trees <- read_gene_trees(trees)
  r <- lapply(seq_along(trees), function(i) root_one(trees[[i]], outgroup_alleles(a, names(trees)[i], outgroup)))
  out <- lapply(r, `[[`, "tree")
  method <- vapply(r, `[[`, "", "method"); tips <- vapply(r, `[[`, "", "tips")
  names(out) <- names(trees)
  rooting <- data.frame(locus = names(trees), method = method, tips = tips,
                        stringsAsFactors = FALSE)
  bad <- rooting$method != "outgroup clade"
  if (any(bad)) {
    message("Not rooted on the full outgroup clade (", sum(bad), " of ", nrow(rooting),
            " loci): ",
            paste0(rooting$locus[bad], " (", rooting$method[bad], ")", collapse = ", "))
  }
  structure(out, class = "multiPhylo", rooting = rooting)
}

outgroup_alleles <- function(a, locus, outgroup) {
  unique(a$allele[a$locus == locus & a$species %in% outgroup])
}

# Root one gene tree on its outgroup alleles `og`.
root_one <- function(tr, og) {
  og <- og[og %in% tr$tip.label]
  if (!length(og) || length(og) == ape::Ntip(tr)) {
    return(list(tree = tr, method = "not rooted", tips = ""))
  }
  if (ape::has.singles(tr)) tr <- tidy_tree(tr)
  mono <- length(og) == 1L || ape::is.monophyletic(tr, og, reroot = TRUE)
  use <- if (mono) og else og[1L]
  list(tree = if (is_rooted_on(tr, use)) tr else
         ape::root(unroot_labelled(tr), outgroup = use, resolve.root = TRUE, edgelabel = TRUE),
       method = if (mono) "outgroup clade" else "first outgroup allele",
       tips = paste(use, collapse = ", "))
}

# Two branches at the root, and one leads to exactly these tips?
is_rooted_on <- function(tr, og) {
  nt <- ape::Ntip(tr)
  top <- tr$edge[tr$edge[, 1L] == nt + 1L, 2L]
  if (length(top) != 2L) return(FALSE)
  below <- function(v) if (v <= nt) tr$tip.label[v] else ape::extract.clade(tr, v)$tip.label
  setequal(below(top[1L]), og) || setequal(below(top[2L]), og)
}

# Unroot a tree with node labels that are the support of branches. The two
# branches at the root become one, whose support can be the label of either
# side (if both have one, the split has at least the higher support). The label
# of the root itself belongs to no branch and must not move to one.
unroot_labelled <- function(tr) {
  nt <- length(tr$tip.label)
  top <- tr$edge[tr$edge[, 1L] == nt + 1L, 2L]
  if (length(top) == 2L && nt > 2L) {
    if (!is.null(tr$node.label) && all(top > nt)) {
      tr$node.label[top - nt] <- join_labels(tr$node.label[top - nt])
    }
    tr$root.edge <- NULL
    tr <- ape::unroot(tr)
  }
  if (!is.null(tr$node.label)) tr$node.label[1L] <- ""
  tr
}

# One label for two sides of a branch: the higher value, also for each of
# several values ("85/97").
join_labels <- function(x) {
  x[is.na(x)] <- ""
  part <- strsplit(paste0(x, "/"), "/", fixed = TRUE)
  num <- lapply(part, function(p) suppressWarnings(as.numeric(p)))
  use <- which(!vapply(num, function(v) all(is.na(v)), TRUE))
  if (!length(use)) return(c(x[nzchar(x)], "")[1L])
  if (length(use) == 1L || length(num[[1L]]) != length(num[[2L]])) return(x[use[1L]])
  second <- is.na(num[[1L]]) | (!is.na(num[[2L]]) & num[[2L]] > num[[1L]])
  paste(ifelse(second, part[[2L]], part[[1L]]), collapse = "/")
}

root_tree_sets <- function(sets, a, outgroup) {
  info <- list()
  out <- lapply(names(sets), function(l) {
    og <- outgroup_alleles(a, l, outgroup)
    r <- lapply(unclass(sets[[l]]), root_one, og = og)
    n <- table(vapply(r, `[[`, "", "method"))
    info[[l]] <<- data.frame(locus = l, method = names(n), trees = as.integer(n),
                             stringsAsFactors = FALSE)
    structure(lapply(r, `[[`, "tree"), class = "multiPhylo")
  })
  names(out) <- names(sets)
  info <- rbind_all(info)
  bad <- info[info$method != "outgroup clade", , drop = FALSE]
  if (nrow(bad)) {
    message("Gene trees not rooted on the full outgroup clade: ",
            paste0(bad$locus, " (", bad$trees, " of ", lengths(sets)[bad$locus], ", ", bad$method, ")",
                   collapse = ", "))
  }
  structure(out, class = "tree_sets", rooting = info)
}

# Root the MUL tree on the outgroup. If that fails (e.g. the outgroup is not
# monophyletic in the MUL tree), warn and root on outgroup[1]; if that fails
# too, warn and keep PhyloNet's rooting. Never throws the result away.
root_mul_tree <- function(tree, outgroup) {
  try_root <- function(og) {
    tryCatch(ape::root(tree, og, resolve.root = TRUE), error = function(e) e)
  }
  out <- try_root(outgroup)
  if (!inherits(out, "error")) return(out)
  og <- paste(outgroup, collapse = ", ")
  msg <- conditionMessage(out)
  if (length(outgroup) > 1L) {
    out1 <- try_root(outgroup[1L])
    if (!inherits(out1, "error")) {
      warning("The MUL tree could not be rooted on the outgroup (", og, "): ", msg,
              ". It was rooted on ", outgroup[1L], " instead.", call. = FALSE)
      return(out1)
    }
    og <- paste0(og, " or on ", outgroup[1L])
    msg <- conditionMessage(out1)
  }
  warning("The MUL tree could not be rooted on the outgroup (", og, "): ", msg,
          ". It keeps PhyloNet's rooting.", call. = FALSE)
  tree
}
