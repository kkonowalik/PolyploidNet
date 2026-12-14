#' Check gene trees against an allele table
#'
#' @param trees Gene trees (see [read_gene_trees()]).
#' @param alleles An [allele_table()].
#' @param outgroup Optional species name that must occur in the table.
#'
#' @details Notes (not errors) are given for unrooted gene trees and for gene
#' trees with polytomies. A polytomy is an internal node with more than two
#' children. For an unrooted tree the basal trichotomy is not counted; the
#' root is counted only if it has more than three children. Polytomies are
#' never resolved by the package.
#' @return An object of class `allele_check`: `ok`, `problems` (`level`,
#'   `message`) and `counts` (accessions x loci).
#' @export
check_alleles <- function(trees, alleles, outgroup = NULL) {
  trees <- read_gene_trees(trees)
  lv <- character(); msg <- character()
  add <- function(level, m) {
    lv <<- c(lv, rep(level, length(m))); msg <<- c(msg, m)
  }
  a <- as.data.frame(alleles, stringsAsFactors = FALSE)
  # tips not in table / rows not in tree (per locus)
  for (l in names(trees)) {
    tips <- trees[[l]]$tip.label
    dup <- unique(tips[duplicated(tips)])
    if (length(dup)) add("error", paste0("locus ", l, ": tip label(s) occur more than once in the tree: ",
                                         paste(dup, collapse = ", ")))
    if (!ape::is.rooted(trees[[l]])) {
      add("note", paste0("gene tree ", l, " is unrooted (basal polytomy); PhyloNet treats it ",
                         "as rooted, which changes the scores. Consider rooting the gene ",
                         "trees on the outgroup with root_gene_trees()"))
    }
    np <- count_polytomies(trees[[l]])
    if (np > 0L) {
      add("note", paste0("gene tree ", l, " has ", np, " ", if (np == 1L) "polytomy" else "polytomies",
                         "; they are kept as they are (not resolved)"))
    }
    rows <- a[a$locus == l, , drop = FALSE]
    miss <- setdiff(tips, rows$allele)
    if (length(miss)) add("error", paste0("locus ", l, ": tip(s) not in the allele table: ",
                                          paste(miss, collapse = ", ")))
  }
  for (i in seq_len(nrow(a))) {
    l <- a$locus[i]
    if (!(l %in% names(trees)) || !(a$allele[i] %in% trees[[l]]$tip.label)) {
      add("error", paste0("allele table row (locus ", l, ", allele ", a$allele[i],
                          ") is not in any tree"))
    }
  }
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
    } else if (ps %% 2L != 0L) {
      add("error", paste0("accession ", x, " has ploidy ", ps, ", which is not even"))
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
  poly <- names(pl)[!is.na(pl) & pl > 2L & pl %% 2L == 0L]
  owner <- rep(poly, pl[poly] %/% 2L)
  pseudo <- paste0(owner, "_", sequence(pl[poly] %/% 2L))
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
    add("error", paste0("outgroup not a species in the allele table: ",
                        paste(setdiff(outgroup, a$species), collapse = ", ")))
  }
  problems <- data.frame(level = lv, message = msg, stringsAsFactors = FALSE)
  structure(list(ok = !any(lv == "error"), problems = problems, counts = counts),
            class = "allele_check")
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
