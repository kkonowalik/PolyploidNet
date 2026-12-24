#' Check gene trees against an allele table
#'
#' @param trees Gene trees (see [read_gene_trees()]), or several per locus
#'   ([tree_sets()]; notes on rooting and polytomies then give the number of
#'   trees concerned).
#' @param alleles An [allele_table()].
#' @param outgroup Optional species name that must occur in the table.
#'
#' @details Notes (not errors) are given for unrooted gene trees and for gene
#' trees with polytomies, and for trees with internal branches of (almost) zero
#' length (see [collapse_branches()]). A polytomy is an internal node with more than two
#' children. For an unrooted tree the basal trichotomy is not counted; the
#' root is counted only if it has more than three children. Polytomies are
#' never resolved by the package. An odd ploidy is allowed (see
#' [assign_homoeologs()]).
#' @return An object of class `allele_check`: `ok`, `problems` (`level`,
#'   `message`) and `counts` (accessions x loci).
#' @export
check_alleles <- function(trees, alleles, outgroup = NULL) {
  sets <- as_tree_sets(trees)
  trees <- lapply(unclass(sets), `[[`, 1L)     # all trees of a locus have the same tips
  lv <- character(); msg <- character()
  add <- function(level, m) {
    lv <<- c(lv, rep(level, length(m))); msg <<- c(msg, m)
  }
  a <- table_df(alleles)
  # tips not in table / rows not in tree (per locus)
  for (l in names(trees)) {
    tips <- trees[[l]]$tip.label
    dup <- unique(tips[duplicated(tips)])
    if (length(dup)) add("error", paste0("locus ", l, ": tip label(s) occur more than once in the tree: ",
                                         paste(dup, collapse = ", ")))
    k <- length(sets[[l]])
    ur <- sum(!vapply(unclass(sets[[l]]), ape::is.rooted, TRUE))
    if (ur) {
      add("note", paste0(if (k == 1L) paste0("gene tree ", l, " is unrooted (basal polytomy)") else
                           paste0("locus ", l, ": ", ur, " of ", k, " gene trees are unrooted"),
                         "; by default it is treated as rooted there, which changes the scores. ",
                         "Root the gene trees on the outgroup with root_gene_trees(), or use ",
                         "gene_trees = \"unrooted\""))
    }
    np <- vapply(unclass(sets[[l]]), count_polytomies, 1L)
    if (k == 1L && np > 0L) {
      add("note", paste0("gene tree ", l, " has ", np, " ", if (np == 1L) "polytomy" else "polytomies",
                         "; they are kept as they are (not resolved)"))
    } else if (any(np > 0L)) {
      add("note", paste0("locus ", l, ": ", sum(np > 0L), " of ", k, " gene trees have polytomies",
                         "; they are kept as they are (not resolved)"))
    }
    ns <- short_branches(sets[[l]])
    if (ns[1L] > 0L) {
      add("note", paste0(if (k == 1L) paste0("gene tree ", l, " has ", ns[1L]) else
                           paste0("locus ", l, ": ", ns[1L], " of ", ns[2L]),
                         " internal ", if (k == 1L && ns[1L] == 1L) "branch" else "branches",
                         if (k > 1L) " of its gene trees are", " of (almost) zero length, which no character supports; ",
                         "collapse_branches(trees, length = 1e-5) removes them"))
    }
    rows <- a[a$locus == l, , drop = FALSE]
    miss <- setdiff(tips, rows$allele)
    if (length(miss)) add("error", paste0("locus ", l, ": tip(s) not in the allele table: ",
                                          paste(miss, collapse = ", ")))
  }
  # loci without a gene tree are left out of the analysis
  extra <- !a$locus %in% names(trees)
  if (any(extra)) {
    n <- table(factor(a$locus[extra], unique(a$locus[extra])))
    add("note", paste0("locus ", names(n), " of the allele table has no gene tree; its ", n,
                       " row(s) are not used"))
    a <- a[!extra, , drop = FALSE]
  }
  for (i in seq_len(nrow(a))) {
    l <- a$locus[i]
    if (!(a$allele[i] %in% trees[[l]]$tip.label)) {
      add("error", paste0("allele table row (locus ", l, ", allele ", a$allele[i],
                          ") is not in any tree"))
    }
  }
  comma <- grepl(",", a$allele, fixed = TRUE)
  if (any(comma)) add("error", paste0("allele name with a comma: ", unique(a$allele[comma])))
  # rows without an accession: report, then drop so the rest of the check runs
  noacc <- is.na(a$accession) | !nzchar(a$accession)
  if (any(noacc)) {
    add("error", paste0("allele ", a$allele[noacc], " at locus ", a$locus[noacc],
                        " has no accession"))
    a <- a[!noacc, , drop = FALSE]
  }
  # label assigned to two accessions (per locus)
  key <- paste(a$locus, a$allele, sep = "\r")
  for (k in unique(key[duplicated(key)])) {
    r <- a[key == k, , drop = FALSE]
    if (length(unique(r$accession)) > 1L) {
      add("error", paste0("locus ", r$locus[1], ": allele ", r$allele[1],
                          " is assigned to two accessions: ",
                          paste(unique(r$accession), collapse = ", ")))
    }
  }
  # ploidy per accession
  acc <- unique(a$accession)
  pl <- rep(NA_integer_, length(acc)); names(pl) <- acc
  for (x in acc) {
    ps <- unique(a$ploidy[a$accession == x])
    if (length(ps) > 1L) {
      add("error", paste0("accession ", x, " has conflicting ploidy values: ",
                          paste(ps, collapse = ", ")))
    } else if (is.na(ps)) {
      add("error", paste0("accession ", x, " has missing ploidy"))
    } else if (ps < 2L) {
      add("error", paste0("accession ", x, " has ploidy ", ps, " (must be at least 2)"))
    }
    if (length(ps) == 1L) pl[[x]] <- ps
  }
  # diploid rows need a species (it becomes the species label)
  nosp <- !is.na(a$ploidy) & a$ploidy == 2L & (is.na(a$species) | !nzchar(a$species))
  if (any(nosp)) {
    add("error", paste0("diploid allele ", a$allele[nosp], " at locus ", a$locus[nosp],
                        " has no species"))
  }
  # pseudo-diploid labels <accession>_<j> must not clash with species labels
  poly <- names(pl)[!is.na(pl) & pl > 2L]
  owner <- rep(poly, n_subgenomes(pl[poly]))
  pseudo <- paste0(owner, "_", sequence(n_subgenomes(pl[poly])))
  dip_sp <- unique(a$species[!is.na(a$ploidy) & a$ploidy == 2L & !nosp])
  for (i in which(pseudo %in% c(dip_sp, pseudo[duplicated(pseudo)]))) {
    add("error", paste0("subgenome label ", pseudo[i], " (polyploid accession ", owner[i],
                        ") is also used for another species or subgenome; ",
                        "rename the accession or the species"))
  }
  # counts
  ok_rows <- a[a$locus %in% names(trees), , drop = FALSE]
  in_tree <- vapply(seq_len(nrow(ok_rows)), function(i) {
    ok_rows$allele[i] %in% trees[[ok_rows$locus[i]]]$tip.label
  }, TRUE)
  ok_rows <- ok_rows[in_tree, , drop = FALSE]
  ok_rows <- unique(ok_rows[, c("locus", "allele", "accession")])
  counts <- matrix(0L, nrow = length(acc), ncol = length(trees),
                   dimnames = list(acc, names(trees)))
  if (nrow(ok_rows)) {
    tb <- table(factor(ok_rows$accession, acc), factor(ok_rows$locus, names(trees)))
    counts[] <- as.integer(tb)
  }
  for (x in acc) {
    p <- pl[[x]]
    if (is.na(p)) next
    for (l in names(trees)) {
      n <- counts[x, l]
      if (p > 2L) {
        if (n > p) add("error", paste0("accession ", x, " has more alleles than ploidy at locus ",
                                       l, " (", n, " > ", p, ")"))
        else if (n <= 1L) add("note", paste0("polyploid accession ", x, " has ", n,
                                             " allele(s) at locus ", l))
      } else if (p == 2L && n > 2L) {
        add("warning", paste0("diploid accession ", x, " has more than 2 alleles at locus ",
                              l, " (", n, ")"))
      }
    }
  }
  if (!is.null(outgroup) && !all(outgroup %in% a$species)) {
    add("error", outgroup_error(setdiff(outgroup, a$species), a))
  }
  problems <- data.frame(level = lv, message = msg, stringsAsFactors = FALSE)
  structure(list(ok = !any(lv == "error"), problems = problems, counts = counts),
            class = "allele_check")
}

# `outgroup` has to be a species; codes of accessions are a common mix-up.
outgroup_error <- function(bad, a) {
  k <- match(bad[1L], a$accession)
  paste0("outgroup is not a species in the allele table: ", paste(bad, collapse = ", "),
         if (!is.na(k)) paste0(" (this is an accession; its species is ", a$species[k], ")"))
}

# Number of internal branches of the trees of a locus that no character
# supports, and of all internal branches. Programs that give fully resolved
# trees (maximum likelihood, bootstrap) have many of them. A few among many trees
# (such as a posterior sample) are chance and are not counted.
short_branches <- function(set) {
  n <- vapply(unclass(set), function(tr) {
    len <- tr$edge.length
    inner <- tr$edge[, 2L] > length(tr$tip.label)
    if (!any(len > SHORT, na.rm = TRUE)) return(c(0L, sum(inner)))        # no real lengths
    top <- which(tr$edge[, 1L] == length(tr$tip.label) + 1L)
    if (length(top) == 2L) {
      if (all(inner[top])) len[top[1L]] <- sum(len[top]) else inner[top] <- FALSE
      inner[top[2L]] <- FALSE
    }
    c(sum(inner & len <= SHORT, na.rm = TRUE), sum(inner))
  }, c(0L, 0L))
  n <- rowSums(n)
  if (length(set) > 1L && n[1L] < 0.02 * n[2L]) n[1L] <- 0
  n
}

# Say once per analysis if the gene trees should have been prepared: unrooted
# trees that are used as if they were rooted, or branches without any support.
# `unrooted_ok`: the function has an argument for unrooted gene trees.
warn_gene_trees <- function(sets, gene_trees = "rooted", unrooted_ok = TRUE) {
  short <- vapply(unclass(sets), short_branches, c(0, 0))
  if (any(short[1L, ] > 0)) {
    message(sum(short[1L, ]), " of ", sum(short[2L, ]), " internal branches of the gene trees have (almost) zero ",
            "length. No character supports them, and they can mislead the analysis: remove them with ",
            "collapse_branches(trees, length = 1e-5).")
  }
  if (gene_trees != "rooted") return(invisible())
  ur <- vapply(unclass(sets), function(s) sum(!vapply(unclass(s), ape::is.rooted, TRUE)), 1L)
  if (any(ur > 0L)) {
    warning(sum(ur), " of ", sum(lengths(sets)), " gene trees are unrooted but are used as if they were ",
            "rooted, which can give wrong results. Root them with root_gene_trees()",
            if (unrooted_ok) ", or use gene_trees = \"unrooted\"", ".", call. = FALSE)
  }
  invisible()
}

# Number of internal nodes with > 2 children; the root of an unrooted tree
# needs > 3 children to count.
count_polytomies <- function(tree) {
  ntip <- length(tree$tip.label)
  nch <- tabulate(tree$edge[, 1], nbins = ntip + tree$Nnode)[ntip + seq_len(tree$Nnode)]
  limit <- rep(2L, length(nch))
  if (!ape::is.rooted(tree)) limit[1L] <- 3L
  sum(nch > limit)
}

#' @export
print.allele_check <- function(x, ...) {
  p <- x$problems
  cat("Allele check: ", if (x$ok) "OK" else "PROBLEMS FOUND", "\n", sep = "")
  cat(sum(p$level == "error"), " error(s), ", sum(p$level == "warning"),
      " warning(s), ", sum(p$level == "note"), " note(s)\n", sep = "")
  for (i in seq_len(nrow(p))) cat("  [", p$level[i], "] ", p$message[i], "\n", sep = "")
  cat("Alleles per accession and locus:\n")
  print(x$counts)
  invisible(x)
}
