# The PhyloNet steps of assign_homoeologs(): step 1, step 2 and the final run.

# Step 1: best split of the alleles into pairs at each locus with >= 2 alleles.
run_step1 <- function(pl, ctx) {
  chosen <- lapply(pl$parts, `[[`, 1L)
  if (!length(pl$s1_loci)) {
    return(list(chosen = chosen, ties = NULL,
                table = data.frame(accession = character(), locus = character(),
                                   candidate = integer(), mapping = character(),
                                   extra_lineages = numeric(), chosen = logical())))
  }
  li <- rep(pl$s1_loci, lengths(pl$parts[pl$s1_loci]))
  pidx <- unlist(lapply(pl$parts[pl$s1_loci], seq_along), use.names = FALSE)
  umap <- vapply(seq_along(li), function(r) {
    user_mapping(pl$sid, pl$parts[[li[r]]][[pidx[r]]], ctx$ids)
  }, "")
  # MATLAB (step4_nexusfile_one.m) runs unique() on each locus's command lines,
  # which sorts them (C locale), and min() keeps the first optimum: run the
  # candidates in that order so ties are broken the same way.
  o <- order(li, paste0(umap, ">;"), method = "radix")
  li <- li[o]; pidx <- pidx[o]; umap <- umap[o]
  cand <- stats::ave(seq_along(li), li, FUN = seq_along)
  cmds <- vapply(seq_along(li), function(r) {
    part <- pl$parts[[li[r]]][[pidx[r]]]
    names(part) <- ctx$ids$pseudo(pl$sid, seq_along(part))
    map <- c(diploid_mapping(pl$pruned[ctx$tnames[li[r]]], ctx$tab), part)
    phylonet_command(ctx$tnames[li[r]], map, ctx$branch_lengths)
  }, "")
  file <- file.path(ctx$workdir, paste0("step1_", pl$idx, ".nex"))
  score <- run_commands(pl$pruned, cmds, file, ctx, paste("accession:", pl$acc))$extra_lineages
  is_best <- logical(length(li)); ties <- list()
  for (i in pl$s1_loci) {
    w <- which(li == i)
    b <- w[which.min(score[w])]
    is_best[b] <- TRUE
    chosen[[i]] <- pl$parts[[i]][[pidx[b]]]
    ties[[length(ties) + 1L]] <- tie_row(pl$acc, "step1", ctx$loci[i], score[w])
  }
  list(chosen = chosen, ties = do.call(rbind, ties),
       table = data.frame(accession = pl$acc, locus = ctx$loci[li], candidate = cand,
                          mapping = umap, extra_lineages = score, chosen = is_best,
                          stringsAsFactors = FALSE))
}

# Step 2: assign the chosen pairs to subgenomes across loci.
run_step2 <- function(pl, chosen, ctx) {
  L <- pl$s2_loci; k <- length(L); p <- pl$p
  perms <- subgenome_permutations(p)
  np <- nrow(perms)
  combo <- matrix(1L, 1L, 1L)
  if (k > 1L) {
    # one permutation per distinct mapping at each locus, in permutation order;
    # expand.grid varies its first column fastest: the second locus varies
    # fastest, as in MATLAB's step6_allele_combination_two.m
    keep <- lapply(L[-1L], function(i) distinct_assignments(chosen[[i]], perms))
    combo <- cbind(1L, as.matrix(expand.grid(keep, KEEP.OUT.ATTRS = FALSE)))
  }
  dimnames(combo) <- NULL
  # seg[[li]][r, j]: allele IDs that permutation row r gives subgenome j at locus L[li]
  seg <- lapply(L, function(i) {
    matrix(vapply(seq_len(np * p), function(x) {
      r <- (x - 1L) %% np + 1L; j <- (x - 1L) %/% np + 1L
      paste(chosen[[i]][[perms[r, j]]], collapse = ",")
    }, ""), np, p)
  })
  pseudo <- ctx$ids$pseudo(pl$sid, seq_len(p))
  cmds <- paste0(ctx$cmd, "(", paste(pl$tnames, collapse = ","), ") -a <",
                 format_mapping(diploid_mapping(pl$pruned, ctx$tab)))
  for (j in seq_len(p)) {
    s <- vapply(seq_len(k), function(li) seg[[li]][combo[, li], j], character(nrow(combo)))
    s <- matrix(s, nrow(combo), k)
    s <- apply(s, 1L, function(x) paste(x[nzchar(x)], collapse = ","))
    cmds <- paste0(cmds, ifelse(nzchar(s), paste0(";", pseudo[j], ":", s), ""))
  }
  cmds <- paste0(cmds, ">;")
  chunks <- split(seq_along(cmds), (seq_along(cmds) - 1L) %/% 5000L)
  score <- unlist(lapply(seq_along(chunks), function(ci) {
    file <- file.path(ctx$workdir, paste0("step2_", pl$idx, "_", ci, ".nex"))
    run_commands(pl$pruned, cmds[chunks[[ci]]], file, ctx,
                 paste("accession:", pl$acc))$extra_lineages
  }), use.names = FALSE)
  best <- which.min(score)

  digits <- apply(perms, 1L, paste, collapse = if (p > 9L) "-" else "")
  assignment <- if (k > 1L) {
    do.call(paste, c(lapply(2:k, function(li) paste0(ctx$loci[L[li]], "=", digits[combo[, li]])),
                     sep = ";"))
  } else ""
  # loci left out after pruning keep the first (untested) assignment
  assigned <- c(lapply(seq_len(k), function(li) chosen[[L[li]]][perms[combo[best, li], ]]),
                chosen[pl$dropped])
  LL <- c(L, pl$dropped)
  pr <- do.call(rbind, lapply(seq_along(LL), function(li) {
    a <- assigned[[li]]
    keep <- lengths(a) > 0L
    data.frame(accession = rep(pl$acc, sum(keep)), locus = rep(ctx$loci[LL[li]], sum(keep)),
               subgenome = which(keep),
               alleles = vapply(a[keep], function(x) paste(id_to_label(x, ctx$ids), collapse = ","), ""),
               stringsAsFactors = FALSE)
  }))
  pr <- pr[order(match(pr$locus, ctx$loci), pr$subgenome), , drop = FALSE]
  list(assigned = assigned, pairings = pr,
       ties = tie_row(pl$acc, "step2", NA_character_, score),
       table = data.frame(accession = pl$acc, candidate = seq_along(score),
                          assignment = assignment, extra_lineages = score,
                          chosen = seq_along(score) == best, stringsAsFactors = FALSE))
}

# Final run: all loci, unpruned trees, every polyploid's chosen assignment.
run_final <- function(res, plans, itrees, outgroup, ctx) {
  map <- diploid_mapping(itrees, ctx$tab)
  for (n in seq_along(plans)) {
    pl <- plans[[n]]; assigned <- res[[n]]$step2$assigned
    for (j in seq_len(pl$p)) {
      map[[ctx$ids$pseudo(pl$sid, j)]] <- unlist(lapply(assigned, `[[`, j), use.names = FALSE)
    }
  }
  cmd <- phylonet_command(ctx$tnames, map, ctx$branch_lengths)
  out <- run_commands(itrees, cmd, file.path(ctx$workdir, "final.nex"), ctx)
  id_tree <- ape::read.tree(text = out$tree)
  rooted <- root_mul_tree(back_labels(id_tree, ctx$ids), outgroup)
  fin <- list(tree = rooted, extra_lineages = out$extra_lineages,
              phylonet_extra_lineages = out$extra_lineages, notes = character())
  if (ctx$branch_lengths) {
    fin$notes <- paste("Infer_ST_MDC_Time: extra_lineages is PhyloNet's score for its own",
                       "rooting; DeepCoalCount_tree cannot rescore the rooted tree by the",
                       "time-based criterion.")
    return(fin)
  }
  sc <- tryCatch(rescore_mul_tree(rooted, id_tree$tip.label, itrees, map, ctx),
                 error = function(e) e)
  if (inherits(sc, "error")) {
    warning("The rooted MUL tree could not be rescored with DeepCoalCount_tree: ",
            conditionMessage(sc), "\nextra_lineages is PhyloNet's score for its own rooting.",
            call. = FALSE)
    return(fin)
  }
  fin$tree <- sc$tree
  fin$extra_lineages <- sc$extra_lineages
  fin
}

# Score the rooted MUL tree: PhyloNet DeepCoalCount_tree on the unpruned gene
# trees with the final mapping. `id_labels`: its tips as internal IDs in tip
# order (ape::root keeps the tip numbering). Returns the tree with this
# rooting's per-branch extra lineages as branch lengths, and the score.
rescore_mul_tree <- function(rooted, id_labels, itrees, map, ctx) {
  if (!identical(id_to_label(id_labels, ctx$ids), rooted$tip.label)) {
    stop("internal error: tip labels changed while rooting", call. = FALSE)
  }
  mul <- rooted
  mul$tip.label <- id_labels
  cmd <- deepcoal_command("mul", ctx$tnames, map)
  file <- file.path(ctx$workdir, "final_score.nex")
  ctx$files$written <- c(ctx$files$written, file)
  write_phylonet_nexus(itrees, cmd, file, ctx$branch_lengths, extra_trees = list(mul = mul))
  sc <- parse_deepcoal_output(run_phylonet(file, ctx$jar), cmd)
  tree <- back_labels(ape::read.tree(text = sc$tree), ctx$ids)
  if (!isTRUE(ape::all.equal.phylo(tree, rooted, use.edge.length = FALSE))) {
    stop("PhyloNet scored a different tree", call. = FALSE)
  }
  list(tree = tree, extra_lineages = sc$extra_lineages)
}
