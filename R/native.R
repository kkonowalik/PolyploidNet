# Scoring with the built-in engine (R/engine.R, src/).

native_setup <- function(ctx, weights = NULL) {
  tab <- ctx$tab
  dip <- unique(tab$species_id[tab$ploidy == 2L])
  pseudo <- unlist(lapply(ctx$plans, function(pl) ctx$ids$pseudo(pl$sid, seq_len(pl$p))))
  ctx$leaves <- c(dip, pseudo)
  # equally good trees are listed in an order that depends on that of the taxa
  if (ctx$opt$ties == "random") ctx$leaves <- sample(ctx$leaves)
  ctx$base <- match(tab$species_id, ctx$leaves)   # NA for the polyploid alleles
  ctx$row <- stats::setNames(seq_len(nrow(tab)), tab$allele_id)
  ctx$og <- match(unique(tab$species_id[tab$species %in% ctx$outgroup & tab$ploidy == 2L]), ctx$leaves)
  ctx$unrooted <- ctx$opt$gene_trees == "unrooted"
  nt <- lengths(ctx$sets_by_locus)
  locus <- rep(seq_along(nt), nt)
  lw <- if (is.null(weights)) rep(1, length(nt)) else as.numeric(weights[ctx$loci])
  trees <- unlist(lapply(ctx$sets_by_locus, unclass), recursive = FALSE, use.names = FALSE)
  if (ctx$unrooted) trees <- lapply(trees, function(t) if (ape::is.rooted(t) && ape::Ntip(t) > 2L) ape::unroot(t) else t)
  # "average": the trees of a locus share its weight; "best": one is used
  w <- if (ctx$sets == "best") lw else lw / nt
  ctx$enc <- encode_trees(trees, tab$allele_id, weights = w[locus], locus = locus)
  ctx$tree_locus <- locus

  # species index of every allele: diploids, plus sets[[j]] -> subgenome j
  with_sets <- function(sp, sid, sets) {
    lf <- match(ctx$ids$pseudo(sid, seq_along(sets)), ctx$leaves)
    sp[ctx$row[unlist(sets, use.names = FALSE)]] <- rep(lf, lengths(sets))
    sp
  }
  nsp <- length(ctx$leaves)
  # Scores of candidates (columns). Above the size for which the best tree is
  # certain, the best candidates are examined again, more thoroughly.
  batch <- function(enc, spm) engine_batch(enc, spm, nsp, ctx$og, ctx$unrooted)
  recheck <- function(enc, spm_of, score) {
    if (nsp <= 12L) return(score)
    w <- which(score <= min(score) + 3)
    w <- utils::head(w[order(score[w])], 40L)
    chunks <- split(w, (seq_along(w) - 1L) %/% 5L)
    better <- par_lapply(chunks, function(k) {
      engine_batch(enc, spm_of(k), nsp, ctx$og, ctx$unrooted, engine_control(12L, restarts = 40L))
    }, ctx$opt$cores)
    score[w] <- pmin(score[w], unlist(better, use.names = FALSE))
    score
  }

  ctx$score_step1 <- function(pl, li, parts) {
    out <- numeric(length(li))
    todo <- split(seq_along(li), li)
    spm_of <- function(w) vapply(w, function(r) with_sets(ctx$base, pl$sid, parts[[r]]), ctx$base)
    enc_of <- function(w) ctx$enc[ctx$tree_locus == li[w[1L]]]
    r <- par_lapply(todo, function(w) batch(enc_of(w), spm_of(w)), ctx$opt$cores)
    for (k in seq_along(todo)) {
      w <- todo[[k]]
      out[w] <- recheck(enc_of(w), function(j) spm_of(w[j]), r[[k]])
    }
    out
  }

  ctx$score_step2 <- function(pl, L, opts, combo) {
    lf <- match(ctx$ids$pseudo(pl$sid, seq_len(pl$p)), ctx$leaves)
    # per locus: alleles x options matrix of species indices
    tabs <- lapply(opts, function(o) {
      al <- unlist(o$sets[[1L]], use.names = FALSE)
      list(rows = ctx$row[al], m = matrix(vapply(o$sets, function(s) {
        rep(lf, lengths(s))[match(al, unlist(s, use.names = FALSE))]
      }, integer(length(al))), length(al)))
    })
    chunks <- split(seq_len(nrow(combo)), (seq_len(nrow(combo)) - 1L) %/% 2000L)
    spm_of <- function(w) {
      spm <- matrix(ctx$base, length(ctx$base), length(w))
      for (li in seq_along(opts)) spm[tabs[[li]]$rows, ] <- tabs[[li]]$m[, combo[w, li], drop = FALSE]
      spm
    }
    # all loci, also those without alleles of this polyploid
    score <- unlist(par_lapply(chunks, function(w) batch(ctx$enc, spm_of(w)), ctx$opt$cores), use.names = FALSE)
    recheck(ctx$enc, spm_of, score)
  }

  # assigned: per polyploid a list per locus of p allele sets
  ctx$species_of <- function(assigned) {
    sp <- ctx$base
    for (q in seq_along(ctx$plans)) for (s in assigned[[q]]) {
      if (length(s)) sp <- with_sets(sp, ctx$plans[[q]]$sid, s)
    }
    sp
  }

  ctx$final_tree <- function(assigned) {
    sp <- ctx$species_of(assigned)
    used <- attr(assigned, "trees")               # sets = "best"
    enc <- if (is.null(used)) ctx$enc else ctx$enc[used]
    r <- final_mdc(enc, sp, ctx)
    notes <- character()
    free <- engine_mdc(enc, sp, ctx$leaves, integer(), ctx$unrooted, final_control(length(ctx$leaves), length(enc)), 1L)$score
    if (r$score > free + EPS) {
      notes <- paste0("Placing the root on the outgroup (", paste(ctx$outgroup, collapse = ", "),
                      ") costs ", fmt_num(r$score - free), " extra lineage(s) compared with the ",
                      "best tree without this condition.")
    }
    list(tree = back_labels(r$tree, ctx$ids), extra_lineages = r$score,
         equal_trees = structure(lapply(unclass(r$alternatives), back_labels, ids = ctx$ids),
                                 class = "multiPhylo"),
         notes = notes)
  }
  ctx
}

# Fewer restarts for large data sets, where each of them takes long (the time
# grows about with the square of the number of taxa and with the loci).
final_control <- function(taxa, trees) {
  engine_control(16L, 6000L, as.integer(max(5, min(200, 200 * (40 / taxa)^2 * sqrt(50 / trees)))))
}

final_mdc <- function(enc, sp, ctx) {
  engine_mdc(enc, sp, ctx$leaves, ctx$og, ctx$unrooted, final_control(length(ctx$leaves), length(enc)), max_trees = 100L)
}
