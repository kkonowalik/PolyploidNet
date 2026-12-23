# Scoring with PhyloNet (engine = "phylonet"): Infer_ST_MDC for steps 1 and 2
# and the final tree, DeepCoalCount_tree for the score of the rooted tree.

phylonet_setup <- function(ctx) {
  o <- ctx$opt
  ctx$cmd <- if (o$branch_lengths) "Infer_ST_MDC_Time" else "Infer_ST_MDC"
  ctx$branch_lengths <- o$branch_lengths
  ctx$jar <- phylonet_jar(o$jar, need = "mdc")
  ctx$version <- phylonet_version(ctx$jar)
  workdir <- o$workdir
  existed <- dir.exists(workdir)
  if (!existed && !dir.create(workdir, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create workdir: ", workdir, call. = FALSE)
  }
  ctx$workdir <- workdir
  files <- new.env(parent = emptyenv())
  files$written <- character()
  ctx$files <- files
  ctx$cleanup <- function() {
    if (o$keep_files) return(invisible())
    if (existed) unlink(files$written) else unlink(workdir, recursive = TRUE)
  }
  itrees <- structure(lapply(ctx$sets_by_locus, `[[`, 1L), class = "multiPhylo")
  # gene trees without the other polyploids, per polyploid
  pruned <- lapply(ctx$plans, function(pl) {
    others <- ctx$tab$allele_id[ctx$tab$ploidy > 2L & ctx$tab$species_id != pl$sid]
    t <- lapply(unclass(itrees)[pl$use], function(t) {
      d <- intersect(t$tip.label, others)
      if (length(d)) ape::drop.tip(t, d) else t
    })
    structure(t, class = "multiPhylo")
  })
  run <- function(trees, cmds, name, pl) {
    file <- file.path(workdir, name)
    files$written <- c(files$written, file)
    write_phylonet_nexus(trees, cmds, file, ctx$branch_lengths,
                         comment = if (!is.null(pl)) paste("accession:", pl$name))
    parse_phylonet_output(run_phylonet(file, ctx$jar), length(cmds), cmds)
  }

  ctx$score_step1 <- function(pl, li, parts) {
    tr <- pruned[[pl$idx]]
    cmds <- vapply(seq_along(li), function(r) {
      part <- parts[[r]]
      names(part) <- ctx$ids$pseudo(pl$sid, seq_along(part))
      map <- c(diploid_mapping(tr[ctx$tnames[li[r]]], ctx$tab), part)
      phylonet_command(ctx$tnames[li[r]], map, ctx$branch_lengths)
    }, "")
    run(tr, cmds, paste0("step1_", pl$idx, ".nex"), pl)$extra_lineages
  }

  ctx$score_step2 <- function(pl, L, opts, combo) {
    tr <- pruned[[pl$idx]]
    pseudo <- ctx$ids$pseudo(pl$sid, seq_len(pl$p))
    cmds <- paste0(ctx$cmd, "(", paste(names(tr), collapse = ","), ") -a <",
                   format_mapping(diploid_mapping(tr, ctx$tab)))
    for (j in seq_len(pl$p)) {
      s <- vapply(seq_along(opts), function(li) {
        vapply(opts[[li]]$sets, function(x) paste(x[[j]], collapse = ","), "")[combo[, li]]
      }, character(nrow(combo)))
      s <- matrix(s, nrow(combo), length(opts))
      s <- apply(s, 1L, function(x) paste(x[nzchar(x)], collapse = ","))
      cmds <- paste0(cmds, ifelse(nzchar(s), paste0(";", pseudo[j], ":", s), ""))
    }
    cmds <- paste0(cmds, ">;")
    chunks <- split(seq_along(cmds), (seq_along(cmds) - 1L) %/% 5000L)
    unlist(lapply(seq_along(chunks), function(ci) {
      run(tr, cmds[chunks[[ci]]], paste0("step2_", pl$idx, "_", ci, ".nex"), pl)$extra_lineages
    }), use.names = FALSE)
  }

  ctx$final_tree <- function(assigned) {
    map <- diploid_mapping(itrees, ctx$tab)
    for (q in seq_along(ctx$plans)) {
      pl <- ctx$plans[[q]]
      for (j in seq_len(pl$p)) {
        map[[ctx$ids$pseudo(pl$sid, j)]] <-
          unlist(lapply(assigned[[q]], function(s) if (length(s)) s[[j]]), use.names = FALSE)
      }
    }
    out <- run(itrees, phylonet_command(ctx$tnames, map, ctx$branch_lengths), "final.nex", NULL)
    id_tree <- ape::read.tree(text = out$tree)
    rooted <- root_mul_tree(back_labels(id_tree, ctx$ids), ctx$outgroup)
    fin <- list(tree = rooted, extra_lineages = out$extra_lineages,
                phylonet_extra_lineages = out$extra_lineages, notes = character())
    if (ctx$branch_lengths) {
      fin$notes <- paste("Infer_ST_MDC_Time: extra_lineages is PhyloNet's score for its own",
                         "rooting; DeepCoalCount_tree cannot rescore the rooted tree by the",
                         "time-based criterion.")
    } else {
      sc <- tryCatch(rescore_mul_tree(rooted, id_tree$tip.label, itrees, map, ctx),
                     error = function(e) e)
      if (inherits(sc, "error")) {
        warning("The rooted MUL tree could not be rescored with DeepCoalCount_tree: ",
                conditionMessage(sc), "\nextra_lineages is PhyloNet's score for its own rooting.",
                call. = FALSE)
      } else {
        fin$tree <- sc$tree
        fin$extra_lineages <- sc$extra_lineages
      }
    }
    fin$equal_trees <- structure(list(fin$tree), class = "multiPhylo")
    fin
  }
  ctx
}

# Score the rooted MUL tree: PhyloNet DeepCoalCount_tree on all gene trees
# with the final mapping. `id_labels`: its tips as internal IDs in tip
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
