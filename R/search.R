# method = "search": best assignment by alternating between tree and
# assignment (src/search.cpp).

assign_by_search <- function(ctx) {
  o <- ctx$opt
  nsp <- length(ctx$leaves)
  leaves <- lapply(ctx$plans, function(pl) match(ctx$ids$pseudo(pl$sid, seq_len(pl$p)), ctx$leaves))
  units <- lapply(seq_along(ctx$plans), function(q) list(labels = leaves[[q]], cap = ctx$plans[[q]]$cap))
  groups <- lapply(seq_along(ctx$plans), function(q) lapply(ctx$plans[[q]]$groups, function(g) {
    al <- unname(ctx$row[g$alleles])
    # which of several equally good assignments is found depends on the order
    if (o$ties == "random") al <- al[sample.int(length(al))]
    list(locus = g$locus, unit = 1L, alleles = al,
         known = match(ctx$ids$pseudo(ctx$plans[[q]]$sid, ctx$tab$known[al]), ctx$leaves))
  }))
  n_joint <- max(1L, min(4L, as.integer(o$starts) %/% 2L))
  n_starts <- as.integer(o$starts)
  jobs <- expand.grid(start = seq_len(n_starts), q = seq_along(ctx$plans))
  seeds <- sample.int(.Machine$integer.max, nrow(jobs) + n_joint)
  best_tree <- ctx$sets == "best"
  # every polyploid on its own, with the diploids; every start is one job with
  # its own seed, so the result does not depend on the number of cores
  runs <- par_lapply(seq_len(nrow(jobs)), function(j) {
    set.seed(seeds[j])
    q <- jobs$q[j]
    engine_search(ctx$enc, ctx$base, nsp, groups[[q]], units[q], ctx$og, ctx$unrooted,
                  starts = 1L, iterations = o$iterations, best_tree = best_tree,
                  max_ties = o$max_ties, first = jobs$start[j])
  }, o$cores)
  one <- lapply(seq_along(ctx$plans), function(q) {
    r <- runs[jobs$q == q]
    score <- vapply(r, `[[`, 0, "score")
    c(merge_joint(r[score <= min(score) + EPS], o$max_ties), list(score = min(score), start_scores = score))
  })
  choose <- function(n) switch(o$ties, first = 1L, random = sample.int(n, 1L), seq_len(n))
  sets_of <- function(q, sp) {
    pl <- ctx$plans[[q]]
    x <- vector("list", length(ctx$loci))
    for (i in seq_along(ctx$loci)) {
      al <- plan_alleles(pl, i)
      if (length(al)) x[[i]] <- lapply(leaves[[q]], function(s) al[sp[ctx$row[al]] == s])
    }
    x
  }
  assigned <- lapply(seq_along(one), function(q) {
    m <- one[[q]]$assignments
    m <- m[, choose(ncol(m)), drop = FALSE]
    lapply(seq_len(ncol(m)), function(k) sets_of(q, m[, k]))
  })
  info <- rbind_all(lapply(seq_along(one), function(q) {
    s <- one[[q]]
    data.frame(accession = ctx$plans[[q]]$name, best_score = s$score, starts = length(s$start_scores),
               starts_at_best = sum(s$start_scores <= s$score + EPS),
               n_assignments = ncol(s$assignments), stringsAsFactors = FALSE)
  }))
  ties <- rbind_all(lapply(seq_len(nrow(info)), function(r) {
    tie_row(info$accession[r], "search", NA_character_, info$n_assignments[r])
  }))
  notes <- unlist(lapply(ctx$plans, `[[`, "notes"))

  used <- NULL
  if (best_tree && length(ctx$plans) == 1L) {
    keep <- choose(ncol(one[[1L]]$assignments))
    fin <- finish_joint(lapply(keep, function(k) {
      structure(list(sets_of(1L, one[[1L]]$assignments[, k])), trees = one[[1L]]$trees[, k])
    }), ctx)
    used <- fin$trees
  } else if ((o$refine && length(ctx$plans) > 1L) || best_tree) {
    # all polyploids together, starting from the separate solutions
    all_groups <- unlist(lapply(seq_along(groups), function(q) {
      lapply(groups[[q]], function(g) { g$unit <- q; g })
    }), recursive = FALSE)
    sp0 <- ctx$species_of(lapply(assigned, `[[`, 1L))
    joint <- par_lapply(seq_len(n_joint), function(j) {
      set.seed(utils::tail(seeds, n_joint)[j])
      engine_search(ctx$enc, sp0, nsp, all_groups, units, ctx$og, ctx$unrooted, starts = 1L,
                    iterations = o$iterations, use_start = TRUE, best_tree = best_tree,
                    max_ties = o$max_ties,
                    trees = if (best_tree) one[[(j - 1L) %% length(one) + 1L]]$trees[, 1L] else integer())
    }, o$cores)
    score <- vapply(joint, `[[`, 0, "score")
    j <- merge_joint(joint[score <= min(score) + EPS], o$max_ties)
    info <- rbind(info, data.frame(accession = "(all together)", best_score = min(score),
                                   starts = n_joint, starts_at_best = sum(score <= min(score) + EPS),
                                   n_assignments = ncol(j$assignments), stringsAsFactors = FALSE))
    m <- j$assignments
    keep <- choose(ncol(m))
    # tied solutions of all polyploids together: treat them as one unit
    sols <- lapply(keep, function(k) {
      structure(lapply(seq_along(ctx$plans), function(q) sets_of(q, m[, k])),
                trees = if (best_tree) j$trees[, k])
    })
    ties <- rbind_all(list(ties, tie_row("(all together)", "refine", NA_character_, ncol(m))))
    fin <- finish_joint(sols, ctx)
    used <- fin$trees
  } else {
    fin <- finish(assigned, ctx)
  }
  if (!is.null(used)) {
    first <- match(seq_along(ctx$loci), ctx$tree_locus)
    used <- data.frame(locus = ctx$loci, tree = used - first + 1L, stringsAsFactors = FALSE)
  }
  list(pairings = fin$pairings, step1 = empty_step1(), step2 = empty_step2(), search = info,
       ties = if (is.null(ties)) no_ties() else ties,
       mul_tree = fin$tree, equal_trees = fin$equal_trees, consensus_tree = fin$consensus_tree,
       extra_lineages = fin$extra_lineages, trees_used = used,
       notes = as.character(c(notes, fin$notes)))
}

# The different solutions of several searches with the same score.
merge_joint <- function(x, max_ties) {
  a <- do.call(cbind, lapply(x, `[[`, "assignments"))
  t <- do.call(cbind, lapply(x, `[[`, "trees"))
  keep <- which(!duplicated(t(a)))
  keep <- keep[seq_len(min(length(keep), max_ties))]
  list(assignments = a[, keep, drop = FALSE], trees = t[, keep, drop = FALSE])
}

# finish() for solutions that cover all polyploids at once.
finish_joint <- function(sols, ctx) {
  runs <- lapply(sols, ctx$final_tree)
  score <- vapply(runs, `[[`, 0, "extra_lineages")
  best <- which(score <= min(score) + EPS)
  a1 <- sols[[best[1L]]]
  trees <- list()
  for (b in best) {
    map <- match_solutions(a1, sols[[b]], ctx)
    trees <- c(trees, lapply(unclass(runs[[b]]$equal_trees), relabel_tips, map = map))
  }
  trees <- unique_trees(trees)
  c(list(pairings = pairings_table(a1, ctx), equal_trees = trees,
         consensus_tree = strict_consensus(trees)),
    runs[[best[1L]]][c("tree", "extra_lineages", "notes")], list(trees = attr(a1, "trees")))
}

empty_step1 <- function() {
  data.frame(accession = character(), locus = character(), candidate = integer(),
             mapping = character(), extra_lineages = numeric(), chosen = logical())
}
empty_step2 <- function() {
  data.frame(accession = character(), candidate = integer(), assignment = character(),
             extra_lineages = numeric(), chosen = logical())
}
