#' Assign polyploid alleles to parental subgenomes
#'
#' Reimplements the permutation / minimising-deep-coalescences method of
#' Oberprieler et al. (2017). For each polyploid accession (ploidy > 2, in
#' table order), the other polyploids are pruned from the gene trees. Step 1
#' chooses, at every locus with at least two alleles, the split of the alleles
#' into pairs with the fewest extra lineages (PhyloNet `Infer_ST_MDC` on that
#' locus). Step 2 tries every assignment of those pairs to the pseudo-diploid
#' subgenomes `<accession>_1 ... <accession>_p` across loci (the first locus is
#' fixed) and keeps the one with the fewest extra lineages over all loci. A
#' final run on the unpruned trees with every polyploid's chosen assignment
#' gives the MUL tree.
#'
#' Ties are broken in the same order as the original MATLAB scripts (the
#' first optimum is kept) and are recorded in `ties`. In step 1 the
#' candidates of a locus are run in the sorted (C locale) order of their
#' mapping strings (`step1$mapping`), because MATLAB sorts the command lines
#' with `unique()`. In step 2 the loci are taken in MATLAB's order: loci with
#' at least two alleles of the polyploid, then loci with one allele, each in
#' gene-tree order. The first of these is fixed, the second varies fastest,
#' and the permutations come identity first, then lexicographic.
#' `step2$assignment` gives the permutation of every other locus in that
#' order (e.g. `"g2=21;g3=12"`: at g2 subgenome 1 gets pair 2).
#'
#' @param trees Gene trees (anything accepted by [read_gene_trees()]).
#' @param alleles An [allele_table()] describing every tip.
#' @param outgroup Diploid species name(s) to root the MUL tree on. If they
#'   are not monophyletic in the MUL tree, a warning is given and the tree is
#'   rooted on the first one instead; if that fails too, it keeps PhyloNet's
#'   rooting. `extra_lineages` is PhyloNet's score either way.
#' @param branch_lengths Use the gene-tree branch lengths
#'   (`Infer_ST_MDC_Time`); every tree must have them.
#' @param jar PhyloNet jar (see [phylonet_jar()]).
#' @param max_runs Stop before any Java call if steps 1 and 2 need more
#'   PhyloNet runs than this.
#' @param workdir Folder for the NEXUS files.
#' @param keep_files Keep the files in `workdir`.
#' @return An object of class `polyploid_mdc`: `pairings`, `step1`, `step2`,
#'   `ties`, `mul_tree` (rooted `phylo`; branch lengths are PhyloNet's
#'   per-branch extra-lineage counts), `extra_lineages` and `settings`.
#' @export
assign_homoeologs <- function(trees, alleles, outgroup, branch_lengths = FALSE,
                              jar = NULL, max_runs = 1e5,
                              workdir = tempfile("polyploidnet_"),
                              keep_files = FALSE) {
  cl <- match.call()
  validate_pipeline_args(outgroup, branch_lengths, max_runs, workdir, keep_files)
  trees <- read_gene_trees(trees)
  chk <- check_alleles(trees, alleles, outgroup)
  if (!chk$ok) {
    stop("The gene trees and the allele table do not match:\n",
         paste(utils::capture.output(print(chk)), collapse = "\n"), call. = FALSE)
  }
  alleles <- as.data.frame(alleles, stringsAsFactors = FALSE)
  alleles <- alleles[!duplicated(alleles[c("locus", "allele")]), , drop = FALSE]
  ids <- make_ids(alleles)
  tab <- ids$table
  polys <- unique(tab$accession[tab$ploidy > 2L])
  if (!length(polys)) {
    stop("The allele table has no polyploid accession (ploidy > 2).", call. = FALSE)
  }
  if (!all(outgroup %in% tab$species[tab$ploidy == 2L])) {
    stop("The outgroup must be a diploid species: ",
         paste(setdiff(outgroup, tab$species[tab$ploidy == 2L]), collapse = ", "),
         call. = FALSE)
  }
  if (branch_lengths) {
    nobl <- names(trees)[vapply(trees, function(t) is.null(t$edge.length), TRUE)]
    if (length(nobl)) {
      stop("branch_lengths = TRUE, but these gene trees have no branch lengths: ",
           paste(nobl, collapse = ", "), call. = FALSE)
    }
  }

  ctx <- list(tab = tab, ids = ids, loci = names(trees),
              tnames = paste0("g", seq_along(trees)), branch_lengths = branch_lengths,
              cmd = if (branch_lengths) "Infer_ST_MDC_Time" else "Infer_ST_MDC")
  itrees <- id_trees(trees, ctx)
  safe <- make.unique(gsub("[^A-Za-z0-9._-]", "_", polys), sep = "_")
  plans <- Map(plan_polyploid, polys, safe, MoreArgs = list(itrees = itrees, ctx = ctx))

  n_runs <- sum(vapply(plans, function(p) p$n_step1 + p$n_step2, 0))
  if (n_runs > max_runs) {
    stop("This analysis needs ", format(n_runs, scientific = FALSE, big.mark = ","),
         " PhyloNet runs (steps 1 and 2), more than max_runs = ",
         format(max_runs, scientific = FALSE), ". Use fewer loci or raise max_runs.",
         call. = FALSE)
  }

  ctx$jar <- phylonet_jar(jar)
  version <- phylonet_version(ctx$jar)
  existed <- dir.exists(workdir)
  if (!existed && !dir.create(workdir, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create workdir: ", workdir, call. = FALSE)
  }
  ctx$workdir <- workdir
  ctx$files <- new.env(parent = emptyenv())
  ctx$files$written <- character()
  if (!keep_files) {
    on.exit(if (existed) unlink(ctx$files$written) else unlink(workdir, recursive = TRUE),
            add = TRUE)
  }

  res <- lapply(plans, function(pl) {
    s1 <- run_step1(pl, ctx)
    s2 <- run_step2(pl, s1$chosen, ctx)
    list(step1 = s1, step2 = s2)
  })
  fin <- run_final(res, plans, itrees, outgroup, ctx)

  bind <- function(f) {
    x <- do.call(rbind, unname(lapply(res, f)))
    if (!is.null(x)) rownames(x) <- NULL
    x
  }
  ties <- bind(function(r) rbind(r$step1$ties, r$step2$ties))
  if (is.null(ties)) {
    ties <- data.frame(accession = character(), step = character(),
                       locus = character(), n_tied = integer())
  }
  structure(list(
    pairings = bind(function(r) r$step2$pairings),
    step1 = bind(function(r) r$step1$table),
    step2 = bind(function(r) r$step2$table),
    ties = ties,
    mul_tree = fin$tree,
    extra_lineages = fin$extra_lineages,
    settings = list(command = ctx$cmd, branch_lengths = branch_lengths,
                    phylonet_version = version, jar = ctx$jar, call = cl)
  ), class = "polyploid_mdc")
}

validate_pipeline_args <- function(outgroup, branch_lengths, max_runs, workdir, keep_files) {
  flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!is.character(outgroup) || length(outgroup) < 1L || anyNA(outgroup)) {
    stop("`outgroup` must be a character vector of species names.", call. = FALSE)
  }
  if (!flag(branch_lengths)) stop("`branch_lengths` must be TRUE or FALSE.", call. = FALSE)
  if (!flag(keep_files)) stop("`keep_files` must be TRUE or FALSE.", call. = FALSE)
  if (!is.numeric(max_runs) || length(max_runs) != 1L || is.na(max_runs) || max_runs < 1) {
    stop("`max_runs` must be a positive number.", call. = FALSE)
  }
  if (!is.character(workdir) || length(workdir) != 1L || is.na(workdir) || !nzchar(workdir)) {
    stop("`workdir` must be a folder path.", call. = FALSE)
  }
}

# Gene trees with tips relabelled to allele IDs and names g1..gk.
id_trees <- function(trees, ctx) {
  out <- lapply(seq_along(trees), function(i) {
    tr <- trees[[i]]
    rows <- ctx$tab[ctx$tab$locus == ctx$loci[i], , drop = FALSE]
    tr$tip.label <- rows$allele_id[match(tr$tip.label, rows$allele)]
    tr
  })
  names(out) <- ctx$tnames
  structure(out, class = "multiPhylo")
}

# Everything about one polyploid that is known before running PhyloNet.
plan_polyploid <- function(acc, safe, itrees, ctx) {
  tab <- ctx$tab
  poly <- tab$ploidy > 2L
  rows <- tab[poly & tab$accession == acc, , drop = FALSE]
  others <- tab$allele_id[poly & tab$accession != acc]
  pruned <- lapply(itrees, function(t) {
    d <- intersect(t$tip.label, others)
    if (length(d)) ape::drop.tip(t, d) else t
  })
  pruned <- structure(pruned, names = names(itrees), class = "multiPhylo")
  ploidy <- rows$ploidy[1L]
  al <- lapply(ctx$loci, function(l) rows$allele_id[rows$locus == l])
  parts <- lapply(al, pair_partitions, ploidy = ploidy)
  s1 <- which(lengths(al) >= 2L)
  # MATLAB step-2 locus order: loci with >= 2 alleles, then loci with 1 allele
  s2 <- c(s1, which(lengths(al) == 1L))
  p <- ploidy %/% 2L
  list(acc = acc, safe = safe, sid = rows$species_id[1L], p = p, pruned = pruned,
       parts = parts, s1_loci = s1, s2_loci = s2,
       n_step1 = sum(lengths(parts[s1])), n_step2 = factorial(p)^(length(s2) - 1L))
}

# Diploid species -> their allele IDs present in `trees` (species-ID order).
diploid_mapping <- function(trees, tab) {
  dip <- tab[tab$ploidy == 2L, , drop = FALSE]
  tips <- unlist(lapply(trees, `[[`, "tip.label"), use.names = FALSE)
  dip <- dip[dip$allele_id %in% tips, , drop = FALSE]
  m <- split(dip$allele_id, factor(dip$species_id, levels = unique(dip$species_id)))
  m[lengths(m) > 0L]
}

format_mapping <- function(map) {
  map <- map[lengths(map) > 0L]
  paste0(names(map), ":", vapply(map, paste, "", collapse = ","), collapse = ";")
}

# Pseudo-diploid part of a mapping, in user labels ("T_1:T4g1,T1g1;T_2:...").
user_mapping <- function(sid, pairs, ids) {
  names(pairs) <- id_to_label(ids$pseudo(sid, seq_along(pairs)), ids)
  pairs <- lapply(pairs, id_to_label, ids = ids)
  format_mapping(pairs)
}

# Write one NEXUS file, run PhyloNet once, return the parsed results.
run_commands <- function(trees, commands, file, ctx) {
  ctx$files$written <- c(ctx$files$written, file)
  write_phylonet_nexus(trees, commands, file, ctx$branch_lengths)
  out <- run_phylonet(file, ctx$jar)
  parse_phylonet_output(out, length(commands), commands)
}

tie_row <- function(acc, step, locus, scores) {
  n <- sum(scores == min(scores))
  if (n < 2L) return(NULL)
  data.frame(accession = acc, step = step, locus = locus, n_tied = n,
             stringsAsFactors = FALSE)
}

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
    map <- c(diploid_mapping(pl$pruned[li[r]], ctx$tab), part)
    phylonet_command(ctx$tnames[li[r]], map, ctx$branch_lengths)
  }, "")
  file <- file.path(ctx$workdir, paste0("step1_", pl$safe, ".nex"))
  score <- run_commands(pl$pruned, cmds, file, ctx)$extra_lineages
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
    # expand.grid varies its first column fastest: the second locus varies
    # fastest, as in MATLAB's step6_allele_combination_two.m
    g <- as.matrix(expand.grid(rep(list(seq_len(np)), k - 1L), KEEP.OUT.ATTRS = FALSE))
    combo <- cbind(1L, g)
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
  cmds <- paste0(ctx$cmd, "(", paste(ctx$tnames, collapse = ","), ") -a <",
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
    file <- file.path(ctx$workdir, paste0("step2_", pl$safe, "_", ci, ".nex"))
    run_commands(pl$pruned, cmds[chunks[[ci]]], file, ctx)$extra_lineages
  }), use.names = FALSE)
  best <- which.min(score)

  digits <- apply(perms, 1L, paste, collapse = if (p > 9L) "-" else "")
  assignment <- if (k > 1L) {
    do.call(paste, c(lapply(2:k, function(li) paste0(ctx$loci[L[li]], "=", digits[combo[, li]])),
                     sep = ";"))
  } else ""
  assigned <- lapply(seq_len(k), function(li) chosen[[L[li]]][perms[combo[best, li], ]])
  pr <- do.call(rbind, lapply(seq_len(k), function(li) {
    a <- assigned[[li]]
    keep <- lengths(a) > 0L
    data.frame(accession = rep(pl$acc, sum(keep)), locus = rep(ctx$loci[L[li]], sum(keep)),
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
  tree <- back_labels(ape::read.tree(text = out$tree), ctx$ids)
  list(tree = root_mul_tree(tree, outgroup), extra_lineages = out$extra_lineages)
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
