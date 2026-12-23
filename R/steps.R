# The permutation method: step 1, step 2 and the final tree. The scores come
# from `ctx$score_step1`, `ctx$score_step2` and `ctx$final_tree`, which the
# engines provide (R/native.R, R/phylonet_engine.R).

assign_by_permutation <- function(ctx) {
  res <- lapply(ctx$plans, function(pl) {
    s1 <- run_step1(pl, ctx)
    s2 <- run_step2(pl, s1$kept, ctx)
    list(step1 = s1, step2 = s2)
  })
  # combinations of the equally good assignments of all polyploids
  assigned <- lapply(res, function(r) r$step2$assigned)
  fin <- finish(assigned, ctx)
  ties <- rbind_all(lapply(res, function(r) rbind(r$step1$ties, r$step2$ties)))
  list(pairings = fin$pairings,
       step1 = rbind_all(lapply(res, function(r) r$step1$table)),
       step2 = rbind_all(lapply(res, function(r) r$step2$table)),
       search = NULL,
       ties = if (is.null(ties)) no_ties() else ties,
       mul_tree = fin$tree, equal_trees = fin$equal_trees,
       consensus_tree = fin$consensus_tree, extra_lineages = fin$extra_lineages,
       phylonet_extra_lineages = fin$phylonet_extra_lineages,
       notes = as.character(c(unlist(lapply(ctx$plans, `[[`, "notes")), fin$notes)))
}

rbind_all <- function(x) {
  x <- do.call(rbind, unname(x))
  if (!is.null(x)) rownames(x) <- NULL
  x
}

no_ties <- function() {
  data.frame(accession = character(), step = character(), locus = character(), n_tied = integer())
}

tie_row <- function(acc, step, locus, n) {
  if (n < 2L) return(NULL)
  data.frame(accession = acc, step = step, locus = locus, n_tied = as.integer(n),
             stringsAsFactors = FALSE)
}

EPS <- 1e-9

pick_one <- function(x) x[sample.int(length(x), 1L)]

# Step 1: best split of the alleles into pairs at each locus with >= 2 alleles.
# Returns `kept`: for every locus the best split(s), each a list of p pairs.
run_step1 <- function(pl, ctx) {
  parts <- lapply(seq_along(ctx$loci), function(i) {
    if (pl$n[i]) pair_partitions(plan_alleles(pl, i), 2L * pl$p)
  })
  kept <- lapply(parts, function(x) x[1L])
  if (!length(pl$s1_loci)) {
    return(list(kept = kept, ties = NULL,
                table = data.frame(accession = character(), locus = character(),
                                   candidate = integer(), mapping = character(),
                                   extra_lineages = numeric(), chosen = logical())))
  }
  li <- rep(pl$s1_loci, lengths(parts[pl$s1_loci]))
  pidx <- unlist(lapply(parts[pl$s1_loci], seq_along), use.names = FALSE)
  umap <- vapply(seq_along(li), function(r) {
    user_mapping(pl$sid, parts[[li[r]]][[pidx[r]]], ctx$ids)
  }, "")
  # MATLAB (step4_nexusfile_one.m) runs unique() on each locus's command lines,
  # which sorts them (C locale), and min() keeps the first optimum: take the
  # candidates in that order so ties are broken the same way.
  o <- order(li, paste0(umap, ">;"), method = "radix")
  li <- li[o]; pidx <- pidx[o]; umap <- umap[o]
  cand <- stats::ave(seq_along(li), li, FUN = seq_along)
  score <- ctx$score_step1(pl, li, lapply(seq_along(li), function(r) parts[[li[r]]][[pidx[r]]]))
  is_best <- logical(length(li)); ties <- list()
  for (i in pl$s1_loci) {
    w <- which(li == i)
    b <- w[score[w] <= min(score[w]) + EPS]
    ties[[length(ties) + 1L]] <- tie_row(pl$name, "step1", ctx$loci[i], length(b))
    b <- switch(ctx$opt$ties, first = b[1L], random = pick_one(b), b)
    is_best[b] <- TRUE
    kept[[i]] <- lapply(b, function(r) structure(parts[[i]][[pidx[r]]], candidate = cand[r]))
  }
  list(kept = kept, ties = do.call(rbind, ties),
       table = data.frame(accession = pl$name, locus = ctx$loci[li], candidate = cand,
                          mapping = umap, extra_lineages = score, chosen = is_best,
                          stringsAsFactors = FALSE))
}

# Step 2: match the chosen pairs to subgenomes across loci. Returns
# `assigned`: the best assignment(s), each a list per locus of p allele sets.
run_step2 <- function(pl, kept, ctx) {
  L <- pl$s2_loci; k <- length(L); p <- pl$p
  all_ties <- ctx$opt$ties == "all"
  # options per locus: every distinct order of the pairs of every kept split;
  # at the first locus the order is fixed
  opts <- lapply(seq_len(k), function(li) {
    out <- list(); lab <- character()
    for (part in kept[[L[li]]]) {
      perms <- if (li == 1L) matrix(seq_len(p), 1L) else subgenome_permutations(p, which(lengths(part) == 0L))
      out <- c(out, lapply(seq_len(nrow(perms)), function(r) part[perms[r, ]]))
      cand <- attr(part, "candidate")
      lab <- c(lab, paste0(if (all_ties && !is.null(cand)) paste0(cand, "|"),
                           apply(perms, 1L, paste, collapse = if (p > 9L) "-" else "")))
    }
    list(sets = out, labels = lab)
  })
  n_opt <- vapply(opts, function(o) length(o$sets), 1L)
  if (prod(n_opt) > ctx$opt$max_runs) {
    stop("Step 2 for ", pl$name, " needs ", format_run_count(prod(n_opt)),
         " candidate assignments with ties = \"all\", more than max_runs = ",
         format(ctx$opt$max_runs, scientific = FALSE), ". Use method = \"search\" or ties = \"first\".",
         call. = FALSE)
  }
  # the second locus varies fastest (the first one is fixed), as in MATLAB's
  # step6_allele_combination_two.m
  combo <- first_combinations(n_opt, Inf)
  combo <- drop_label_twins(combo, opts)
  score <- ctx$score_step2(pl, L, opts, combo)
  tied <- which(score <= min(score) + EPS)
  best <- switch(ctx$opt$ties, first = tied[1L], random = pick_one(tied),
                 tied[seq_len(min(length(tied), ctx$opt$max_ties))])

  shown <- if (all_ties) seq_len(k) else seq_len(k)[-1L]
  assignment <- if (length(shown)) {
    do.call(paste, c(lapply(shown, function(li) {
      paste0(ctx$loci[L[li]], "=", opts[[li]]$labels[combo[, li]])
    }), sep = ";"))
  } else ""
  assigned <- lapply(best, function(b) {
    x <- vector("list", length(ctx$loci))
    for (li in seq_len(k)) x[[L[li]]] <- opts[[li]]$sets[[combo[b, li]]]
    for (i in pl$dropped) x[[i]] <- kept[[i]][[1L]]      # untested
    x
  })
  list(assigned = assigned, ties = tie_row(pl$name, "step2", NA_character_, length(tied)),
       table = data.frame(accession = pl$name, candidate = seq_along(score),
                          assignment = assignment, extra_lineages = score,
                          chosen = seq_along(score) %in% best, stringsAsFactors = FALSE))
}

# If the fixed first locus leaves two or more subgenomes empty, swapping their
# labels gives the same solution: keep the first of such twins.
drop_label_twins <- function(combo, opts) {
  empty <- lapply(opts[[1L]]$sets, function(s) which(lengths(s) == 0L))
  if (all(lengths(empty) < 2L) || ncol(combo) < 2L) return(combo)
  p <- length(opts[[1L]]$sets[[1L]])
  txt <- lapply(opts, function(o) {
    t(vapply(o$sets, function(s) vapply(s, function(a) paste(sort(a), collapse = ","), ""),
             character(p)))
  })
  cont <- vapply(seq_len(p), function(j) {
    do.call(paste, c(lapply(seq_along(txt), function(li) txt[[li]][combo[, li], j]), sep = "|"))
  }, character(nrow(combo)))
  dim(cont) <- c(nrow(combo), p)
  key <- vapply(seq_len(nrow(combo)), function(r) {
    e <- empty[[combo[r, 1L]]]
    x <- cont[r, ]
    if (length(e) > 1L) x[e] <- sort(x[e], method = "radix")
    paste(x, collapse = "\n")
  }, "")
  combo[!duplicated(key), , drop = FALSE]
}

# Final MUL tree for the best assignment(s). `assigned`: for every polyploid a
# list of equally good assignments (list per locus of p allele sets).
finish <- function(assigned, ctx) {
  n <- lengths(assigned)
  grid <- first_combinations(n, ctx$opt$max_ties)
  notes <- character()
  if (prod(n) > nrow(grid)) {
    notes <- paste0("Only ", nrow(grid), " of the ", format_run_count(prod(n)), " combinations of equally ",
                    "good assignments were followed (max_ties).")
  }
  runs <- lapply(seq_len(nrow(grid)), function(r) {
    ctx$final_tree(lapply(seq_along(assigned), function(q) assigned[[q]][[grid[r, q]]]))
  })
  score <- vapply(runs, `[[`, 0, "extra_lineages")
  best <- which(score <= min(score) + EPS)
  ref <- runs[[best[1L]]]
  a1 <- lapply(seq_along(assigned), function(q) assigned[[q]][[grid[best[1L], q]]])
  # all equally good trees, with the subgenome labels of the first solution
  trees <- list()
  for (b in best) {
    ab <- lapply(seq_along(assigned), function(q) assigned[[q]][[grid[b, q]]])
    map <- match_solutions(a1, ab, ctx)
    trees <- c(trees, lapply(unclass(runs[[b]]$equal_trees), relabel_tips, map = map))
  }
  trees <- unique_trees(trees)
  c(list(pairings = pairings_table(a1, ctx), equal_trees = trees,
         consensus_tree = strict_consensus(trees)),
    ref[c("tree", "extra_lineages", "phylonet_extra_lineages")],
    list(notes = c(notes, ref$notes)))
}

# Data frame of the alleles per accession, locus and subgenome.
pairings_table <- function(assigned, ctx) {
  acc_of <- stats::setNames(ctx$tab$accession, ctx$tab$allele_id)
  rbind_all(lapply(seq_along(ctx$plans), function(q) {
    pl <- ctx$plans[[q]]
    accs <- unique(vapply(pl$groups, `[[`, "", "accession"))
    rbind_all(lapply(accs, function(acc) rbind_all(lapply(seq_along(ctx$loci), function(i) {
      s <- lapply(assigned[[q]][[i]], function(a) a[acc_of[a] == acc])
      g <- which(lengths(s) > 0L)
      if (!length(g)) return(NULL)
      data.frame(accession = acc, polyploid = pl$name, locus = ctx$loci[i], subgenome = g,
                 alleles = vapply(s[g], function(a) paste(id_to_label(a, ctx$ids), collapse = ","), ""),
                 stringsAsFactors = FALSE)
    }))))
  }))
}

# Tip labels of solution `b` -> those of solution `a`: subgenomes are matched
# by the alleles they share.
match_solutions <- function(a, b, ctx) {
  unlist(lapply(seq_along(a), function(q) {
    pl <- ctx$plans[[q]]
    lab <- paste0(pl$name, "_", seq_len(pl$p))
    members <- function(x) lapply(seq_len(pl$p), function(j) {
      unlist(lapply(x, function(s) if (length(s)) s[[j]]), use.names = FALSE)
    })
    m <- match_subgenomes(members(a[[q]]), members(b[[q]]))
    stats::setNames(lab[m], lab)
  }))
}

# For every set in `b` the index of its partner in `a`, so that the partners
# share as many elements as possible.
match_subgenomes <- function(a, b) {
  w <- vapply(b, function(y) vapply(a, function(x) as.numeric(length(intersect(x, y))), 0),
              numeric(length(a)))
  dim(w) <- c(length(a), length(b))
  best_matching(t(w))
}

relabel_tips <- function(tree, map) {
  k <- match(tree$tip.label, names(map))
  tree$tip.label[!is.na(k)] <- unname(map[k[!is.na(k)]])
  tree
}

# Different rooted topologies of a list of trees with the same tips.
unique_trees <- function(trees) {
  key <- vapply(trees, tree_key, "")
  structure(unname(trees[!duplicated(key)]), class = "multiPhylo")
}

# Text that identifies a rooted topology.
tree_key <- function(tree) {
  paste(sort(vapply(clades(tree), paste, "", collapse = "\r")), collapse = "\n")
}

# Sorted tip labels below every internal node except the root.
clades <- function(tree) {
  nt <- length(tree$tip.label)
  if (tree$Nnode < 2L) return(list())
  lapply(ape::prop.part(tree)[-1L], function(i) sort(tree$tip.label[i]))
}

# Strict consensus of the trees that have the same tips as the first one (a
# subgenome without any allele is not in the tree).
strict_consensus <- function(trees) {
  tips <- trees[[1L]]$tip.label
  trees <- trees[vapply(trees, function(t) setequal(t$tip.label, tips), TRUE)]
  if (length(trees) == 1L) return(trees[[1L]])
  ct <- ape::consensus(trees, p = 1, rooted = TRUE)
  ct$node.label <- NULL
  ct
}
