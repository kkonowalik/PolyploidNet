# Input of an analysis: checks, internal IDs, and one description per
# polyploid.

prepare_input <- function(trees, alleles, outgroup, opt, weights = NULL) {
  sets <- as_tree_sets(trees)
  chk <- check_alleles(sets, alleles, outgroup)
  if (!chk$ok) {
    stop("The gene trees and the allele table do not match:\n",
         paste(utils::capture.output(print(chk)), collapse = "\n"), call. = FALSE)
  }
  a <- as.data.frame(alleles, stringsAsFactors = FALSE)
  a <- a[!duplicated(a[c("locus", "allele")]) & a$locus %in% names(sets), , drop = FALSE]
  ids <- make_ids(a, opt$subgenomes, opt$pool_accessions)
  tab <- ids$table
  if (!any(tab$ploidy > 2L)) {
    stop("The allele table has no polyploid accession (ploidy > 2).", call. = FALSE)
  }
  bad <- setdiff(outgroup, tab$species[tab$ploidy == 2L])
  if (length(bad)) {
    stop("The outgroup must be a diploid species: ", paste(bad, collapse = ", "), call. = FALSE)
  }
  if (opt$branch_lengths) {
    nobl <- names(sets)[vapply(sets, function(s) any(vapply(s, function(t) is.null(t$edge.length), TRUE)), TRUE)]
    if (length(nobl)) {
      stop("branch_lengths = TRUE, but these gene trees have no branch lengths: ",
           paste(nobl, collapse = ", "), call. = FALSE)
    }
  }
  ctx <- list(tab = tab, ids = ids, loci = names(sets), tnames = paste0("g", seq_along(sets)),
              outgroup = outgroup, opt = opt,
              sets = if (all(lengths(sets) == 1L)) "single" else opt$sets)
  ctx$sets_by_locus <- lapply(seq_along(sets), function(i) id_trees(sets[[i]], i, ctx))
  names(ctx$sets_by_locus) <- ctx$tnames
  ctx$plans <- lapply(seq_along(ids$units), plan_polyploid, ctx = ctx)
  ctx
}

# Everything about polyploid number `idx` that is known before any scoring.
plan_polyploid <- function(idx, ctx) {
  tab <- ctx$tab
  u <- ctx$ids$units[[idx]]
  mine <- tab$species_id == u$sid
  other <- tab$allele_id[tab$ploidy > 2L & !mine]
  # loci with fewer than two tips once the other polyploids are removed say nothing
  use <- vapply(ctx$sets_by_locus, function(s) length(setdiff(s[[1L]]$tip.label, other)) >= 2L,
                TRUE, USE.NAMES = FALSE)
  # one group of alleles per accession and locus
  groups <- list()
  for (acc in unique(tab$accession[mine])) for (i in seq_along(ctx$loci)) {
    al <- tab$allele_id[mine & tab$accession == acc & tab$locus == ctx$loci[i]]
    if (length(al)) groups[[length(groups) + 1L]] <- list(accession = acc, locus = i, alleles = al)
  }
  gl <- vapply(groups, `[[`, 1L, "locus")
  if (!any(use[gl])) {
    stop("Polyploid ", u$name, " has no locus left with at least 2 tips once the other ",
         "polyploids are removed.", call. = FALSE)
  }
  n <- integer(length(ctx$loci))
  n[gl] <- vapply(groups, function(g) length(g$alleles), 1L)
  notes <- vapply(which(!use), function(i) {
    al <- unlist(lapply(groups[gl == i], `[[`, "alleles"))
    paste0(u$name, ": locus ", ctx$loci[i], " has fewer than 2 tips once the other polyploids ",
           "are removed and was left out",
           if (length(al)) paste0("; its allele ", paste(id_to_label(al, ctx$ids), collapse = ","),
                                  " was put in ", u$name, "_1 untested") else "")
  }, "")
  s1 <- which(n >= 2L & use)
  c(u, list(idx = idx, use = use, groups = groups, n = n, notes = notes, s1_loci = s1,
            # order of the original scripts: loci with >= 2 alleles, then with one
            s2_loci = c(s1, which(n == 1L & use)), dropped = which(!use & n > 0L)))
}

# Alleles of a polyploid at locus i (permutation method: one accession).
plan_alleles <- function(pl, i) {
  unlist(lapply(pl$groups, function(g) if (g$locus == i) g$alleles), use.names = FALSE)
}

# Number of candidates of the permutation method (steps 1 and 2) for all
# polyploids, without enumerating them: an upper bound where the choice in
# step 1 decides how many pairs are empty.
count_candidates <- function(ctx) {
  all_ties <- ctx$opt$ties == "all"
  sum(vapply(ctx$plans, function(pl) {
    n <- pl$n[pl$s2_loci]; p <- pl$p
    s1 <- vapply(pl$n[pl$s1_loci], n_partitions, 0, p = p)
    # fewest empty pairs: as many pairs as possible are split into single alleles
    e <- pmax(0, p - n)
    ways <- factorial(p) / factorial(e)
    s2 <- if (all_ties) prod(ways) else prod(ways[-1L])
    sum(s1) + s2
  }, 0))
}

# Number of splits of n alleles into at most p unordered pairs or singles.
n_partitions <- function(n, p) {
  two <- max(0, n - p):(n %/% 2L)            # number of full pairs
  sum(exp(lfactorial(n) - lfactorial(n - 2 * two) - lfactorial(two) - two * log(2)))
}
