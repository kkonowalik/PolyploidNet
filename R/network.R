#' Fold a MUL tree into a species network
#'
#' In a multilabelled (MUL) tree every subgenome of a polyploid is a tip of its
#' own. This function joins them into one species per polyploid: subgenomes
#' next to each other become one lineage (autopolyploidy), and those in
#' different places are connected to one hybrid node with several parents
#' (allopolyploidy). Identical groups of polyploids that occur several times
#' are folded together, so that an allopolyploid ancestor of several species
#' appears as a single hybridisation (Huber et al. 2006, Mol. Biol. Evol.
#' 23:1784-1791).
#'
#' The network shows what the MUL tree says, with all its uncertainty: every
#' subgenome placed apart by incomplete lineage sorting becomes a reticulation.
#' See [homoeolog_support()] and [infer_network_phylonet()].
#'
#' @param x A result of [assign_homoeologs()], or a rooted MUL tree (`phylo`).
#' @param polyploids For a tree: the names of the polyploids whose subgenomes
#'   are the tips `<name>_1`, `<name>_2`, ...
#' @return An object of class `polyploid_network`: `newick` (extended Newick,
#'   readable by Dendroscope and PhyloNet), `evonet` (an [ape::evonet()] object
#'   for plotting; a plain `phylo` if there is no hybrid), `hybrids` (one row
#'   per hybrid node: its species and the number of its parental lineages), and
#'   `origins` ([polyploid_origins()]). A polyploid with the same name as a
#'   diploid species is called `<name>_polyploid` in the network.
#' @examples
#' t <- ape::read.tree(text = "(O,(C,((B,T_1),(A,T_2))));")
#' n <- mul_to_network(t, "T")
#' n$newick
#' plot(n)
#' @export
mul_to_network <- function(x, polyploids = NULL) {
  origins <- polyploid_origins(x, polyploids)
  attr(origins, "species") <- attr(origins, "tips") <- NULL
  mdc <- inherits(x, "polyploid_mdc")
  tree <- if (mdc) x$mul_tree else x
  n_sub <- if (mdc) result_subgenomes(x) else guess_subgenomes(tree$tip.label, polyploids)
  tips <- lapply(names(n_sub), function(p) subgenome_tips(tree$tip.label, p, n_sub[[p]]))
  lab <- tree$tip.label
  for (q in seq_along(tips)) lab[tips[[q]]] <- distinct_name(names(n_sub)[q], tree$tip.label[-unlist(tips)])
  nt <- length(lab)
  kids <- split(tree$edge[, 2L], factor(tree$edge[, 1L], levels = nt + seq_len(tree$Nnode)))
  safe <- newick_labels(lab)
  # nested lists: a tip is its label, an inner node a list of children
  build <- function(v) if (v <= nt) safe[v] else lapply(kids[[v - nt]], build)
  net <- fold_nested(build(nt + 1L))
  nwk <- paste0(net$text, ";")
  hy <- rbind_all(lapply(net$hybrids, function(h) {
    data.frame(hybrid = h$id, species = h$species, parents = h$parents, stringsAsFactors = FALSE)
  }))
  if (is.null(hy)) hy <- data.frame(hybrid = character(), species = character(), parents = integer())
  structure(list(newick = nwk, evonet = as_evonet(nwk), hybrids = hy, origins = origins),
            class = "polyploid_network")
}

# A polyploid with the name of a diploid species gets a name of its own.
distinct_name <- function(p, diploids) ifelse(p %in% diploids, paste0(p, "_polyploid"), p)

# Fold a nested list with repeated labels. Returns the extended Newick text
# and the hybrid nodes.
fold_nested <- function(x) {
  text <- function(x) if (is.character(x)) x else paste0("(", paste(sort(vapply(x, text, ""), method = "radix"), collapse = ","), ")")
  # 1. identical children of one node: a duplicated genome, keep one copy
  dedup <- function(x) {
    if (is.character(x)) return(x)
    x <- lapply(x, dedup)
    x <- x[!duplicated(vapply(x, text, ""))]
    if (length(x) == 1L) x[[1L]] else x
  }
  x <- dedup(x)
  size <- function(x) if (is.character(x)) 1L else sum(vapply(x, size, 1L))
  hybrids <- list()
  repeat {
    # 2. the largest subtree that occurs more than once becomes a hybrid
    all <- list()
    walk <- function(x) {
      t <- text(x)
      if (!(is.character(x) && startsWith(x, "#H"))) {
        all[[length(all) + 1L]] <<- list(text = t, size = size(x), sub = x)
      }
      if (!is.character(x)) lapply(x, walk)
      invisible()
    }
    # copies already folded are listed once in `hybrids` and also walked
    walk(x)
    for (h in hybrids) walk(h$sub)
    tx <- vapply(all, `[[`, "", "text")
    dup <- which(tx %in% tx[duplicated(tx)])
    if (!length(dup)) break
    s <- vapply(all[dup], `[[`, 1L, "size")
    pick <- all[[dup[which.max(s)]]]
    id <- paste0("#H", length(hybrids) + 1L)
    swap <- function(x) {
      if (text(x) == pick$text) return(id)
      if (is.character(x)) return(x)
      lapply(x, swap)
    }
    x <- dedup(swap(x))
    hybrids <- lapply(hybrids, function(h) { h$sub <- dedup(swap(h$sub)); h })
    hybrids[[length(hybrids) + 1L]] <- list(id = id, sub = pick$sub)
  }
  # 3. write: one reference of every hybrid carries its subtree. A node with
  # nothing but references would be drawn as an empty tip, so such nodes get
  # one of their hybrids first. (After folding every node has its own text.)
  is_ref <- function(x) is.character(x) && startsWith(x, "#H")
  num <- function(x) as.integer(substring(x, 3L))
  home <- rep(NA_character_, length(hybrids))
  need <- list()
  find <- function(x) {
    if (is.character(x)) return(invisible())
    if (all(vapply(x, is_ref, TRUE))) need[[text(x)]] <<- vapply(x, num, 1L)
    lapply(x, find)
    invisible()
  }
  find(x)
  for (h in hybrids) find(h$sub)
  # every such node needs a hybrid of its own (augmenting paths)
  settle <- function(nd) {
    for (k in need[[nd]]) {
      if (tried[k]) next
      tried[k] <<- TRUE
      if (is.na(home[k]) || settle(home[k])) { home[k] <<- nd; return(TRUE) }
    }
    FALSE
  }
  for (nd in names(need)) { tried <- logical(length(hybrids)); settle(nd) }
  refs <- integer(length(hybrids)); done <- logical(length(hybrids))
  put <- function(x, node = "") {
    if (is_ref(x)) {
      k <- num(x)
      refs[k] <<- refs[k] + 1L
      if (done[k] || (!is.na(home[k]) && home[k] != node)) return(x)
      done[k] <<- TRUE
      sub <- put(hybrids[[k]]$sub)
      return(paste0(if (is.character(hybrids[[k]]$sub)) paste0("(", sub, ")") else sub, x))
    }
    if (is.character(x)) return(x)
    here <- text(x)
    paste0("(", paste(vapply(x, put, "", node = here), collapse = ","), ")")
  }
  out <- put(x)
  species <- function(x) if (is.character(x)) {
    if (startsWith(x, "#H")) species(hybrids[[as.integer(substring(x, 3L))]]$sub) else x
  } else unlist(lapply(x, species))
  hybrids <- lapply(seq_along(hybrids), function(k) {
    list(id = hybrids[[k]]$id, species = paste(sort(unique(species(hybrids[[k]]$sub))), collapse = ", "),
         parents = refs[k])
  })
  list(text = out, hybrids = hybrids)
}

# ape's evonet for an extended Newick string (a phylo if it has no hybrids).
as_evonet <- function(nwk) {
  if (!grepl("#", nwk, fixed = TRUE)) return(ape::read.tree(text = nwk))
  net <- ape::read.evonet(text = nwk)
  net$node.label <- NULL
  net
}

#' @export
print.polyploid_network <- function(x, ...) {
  h <- x$hybrids
  cat("Species network with ", nrow(h), " hybrid node", if (nrow(h) != 1L) "s", "\n", sep = "")
  if (!is.null(x$extra_lineages)) cat("Extra lineages: ", fmt_num(x$extra_lineages), "\n", sep = "")
  if (!is.null(x$origins)) cat(paste0("  ", origin_text(x$origins), "\n"), sep = "") else
    if (nrow(h)) cat(paste0("  ", h$hybrid, ": ", h$species, " (", h$parents, " parental lineages)\n"), sep = "")
  cat("\nExtended Newick:\n", x$newick, "\n", sep = "")
  invisible(x)
}

#' Plot a polyploid network
#'
#' The tree is drawn with [ape::plot.phylo()]; dashed lines connect every
#' hybrid node with its further parental lineages.
#'
#' @param x A `polyploid_network`.
#' @param col Colour of the reticulation lines and of the hybrid species.
#' @param ... Passed to [ape::plot.phylo()].
#' @return `x`, invisibly.
#' @export
plot.polyploid_network <- function(x, col = "firebrick", ...) {
  tr <- x$evonet
  ret <- tr$reticulation
  tr$reticulation <- NULL
  class(tr) <- "phylo"
  args <- list(...)
  if (!"use.edge.length" %in% names(args)) args$use.edge.length <- FALSE
  if (!"node.depth" %in% names(args)) args$node.depth <- 2
  if (!"underscore" %in% names(args)) args$underscore <- TRUE
  if (!"tip.color" %in% names(args)) {
    hy <- unlist(strsplit(x$hybrids$species, ", ", fixed = TRUE))
    args$tip.color <- ifelse(tr$tip.label %in% hy, col, "black")
  }
  do.call(ape::plot.phylo, c(list(tr), args))
  if (!is.null(ret) && nrow(ret)) {
    pp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
    ret <- matrix(ret, ncol = 2L)
    graphics::segments(pp$xx[ret[, 1L]], pp$yy[ret[, 1L]], pp$xx[ret[, 2L]], pp$yy[ret[, 2L]],
                       col = col, lty = 2, lwd = 1.5)
  }
  invisible(x)
}

#' Write a network in extended Newick format
#'
#' @param x A `polyploid_network` from [mul_to_network()] or
#'   [infer_network_phylonet()].
#' @param file Path of the output file (readable by Dendroscope).
#' @return `file`, invisibly.
#' @export
write_network <- function(x, file) {
  if (!inherits(x, "polyploid_network")) {
    stop("`x` must be a polyploid_network.", call. = FALSE)
  }
  writeLines(x$newick, file)
  invisible(file)
}

#' Infer a species network with PhyloNet's method for allopolyploids
#'
#' Runs PhyloNet's `InferNetwork_MP_Allopp` (Yan et al. 2022, Syst. Biol.
#' 71:706-720), which searches for the species network with the fewest extra
#' lineages directly from the gene trees. It needs no assignment of the
#' alleles to subgenomes, so it is an independent check of
#' [assign_homoeologs()]. It needs Java and PhyloNet 3.8.3 or later
#' (`install_phylonet("3.8.5")`), and the number of hybridisations has to be
#' limited in advance.
#'
#' Two differences from [assign_homoeologs()]: a parental copy may get any
#' number of the polyploid's alleles, not two, so that its scores can be lower
#' for the same tree; and the outgroup is not kept at the root. The search is
#' quick for one or two hybridisations (seconds), but did not finish within
#' seven minutes for the four polyploids of the *Leucanthemopsis* data
#' together: analyse one polyploid at a time, or set a `timeout`.
#'
#' @param trees,alleles As in [assign_homoeologs()]; several gene trees per
#'   locus ([tree_sets()]) are allowed and share the weight of the locus.
#' @param max_reticulations Largest number of hybridisations. An allotetraploid
#'   needs one, an allohexaploid with three different parents two. The default
#'   is the number of polyploids. The run time grows quickly with it.
#' @param hybrids Names of the polyploids that must be hybrids in the network
#'   (default: all).
#' @param runs Number of independent searches.
#' @param n_networks Number of best networks to return.
#' @param cores Number of processor cores.
#' @param seed Random seed for PhyloNet.
#' @param timeout Stop PhyloNet after this many seconds (0: no limit).
#' @param jar The jar; see [phylonet_jar()].
#' @return The best `polyploid_network` with its score in `extra_lineages`; if
#'   `n_networks > 1`, all of them in the list element `networks`.
#' @export
infer_network_phylonet <- function(trees, alleles, max_reticulations = NULL, hybrids = NULL, runs = 5L,
                                   n_networks = 1L, cores = 1L, seed = 1L, timeout = 0, jar = NULL) {
  sets <- as_tree_sets(trees)
  chk <- check_alleles(sets, alleles)
  if (!chk$ok) {
    stop("The gene trees and the allele table do not match:\n",
         paste(utils::capture.output(print(chk)), collapse = "\n"), call. = FALSE)
  }
  warn_gene_trees(sets, unrooted_ok = FALSE)
  a <- table_df(alleles)
  a <- a[!duplicated(a[c("locus", "allele")]) & a$locus %in% names(sets), , drop = FALSE]
  ids <- make_ids(a)
  tab <- ids$table
  names_of <- vapply(ids$units, `[[`, "", "name")
  if (!length(names_of)) stop("The allele table has no polyploid accession (ploidy > 2).", call. = FALSE)
  if (is.null(hybrids)) hybrids <- names_of
  bad <- setdiff(hybrids, names_of)
  if (length(bad)) stop("`hybrids`: not a polyploid: ", paste(bad, collapse = ", "), call. = FALSE)
  if (is.null(max_reticulations)) max_reticulations <- length(names_of)
  sid <- stats::setNames(vapply(ids$units, `[[`, "", "sid"), names_of)
  jar <- phylonet_jar(jar, need = "network")

  ctx <- list(tab = tab, loci = names(sets))
  tr <- lapply(seq_along(sets), function(i) unclass(id_trees(sets[[i]], i, ctx)))
  nm <- lapply(seq_along(tr), function(i) paste0("g", i, if (length(tr[[i]]) > 1L) paste0("x", seq_along(tr[[i]]))))
  flat <- structure(unlist(tr, recursive = FALSE), names = unlist(nm), class = "multiPhylo")
  groups <- if (all(lengths(nm) == 1L)) paste(unlist(nm), collapse = ",") else
    paste0("{", vapply(nm, paste, "", collapse = ","), "}", collapse = ",")
  map <- split(tab$allele_id, factor(tab$species_id, levels = unique(tab$species_id)))
  cmd <- paste0("InferNetwork_MP_Allopp (", groups, ") ", as.integer(max_reticulations), " -a <",
                mapping_string(map), "> -h {", paste(sid[hybrids], collapse = ","), "} -n ",
                as.integer(n_networks), " -x ", as.integer(runs), " -pl ", as.integer(cores),
                " -rs ", as.integer(seed), ";")
  file <- tempfile(fileext = ".nex")
  on.exit(unlink(file), add = TRUE)
  write_phylonet_nexus(flat, cmd, file, FALSE)
  # Now and then PhyloNet ends without a result and without any message, and does
  # it right the next time.
  for (try in 1:2) {
    out <- run_phylonet(file, jar, timeout = timeout)
    at <- grep("^Inferred Network #[0-9]+:", out)
    if (length(at) || any(nzchar(attr(out, "stderr")))) break
    if (try == 1L) message("PhyloNet ended without a result. It is run once more.")
  }
  sc <- grep("^Total number of extra lineages:", out, value = TRUE)
  if (!length(at) || length(sc) != length(at)) {
    x <- c(attr(out, "stderr"), out)
    stop("PhyloNet returned no network. Its output (first 20 lines):\n",
         paste(vapply(utils::head(x[nzchar(x)], 20L), trunc_line, "", 160L), collapse = "\n"), call. = FALSE)
  }
  dip <- unique(tab$species_id[tab$ploidy == 2L])
  lab <- stats::setNames(newick_labels(c(ids$labels[dip], distinct_name(names(sid), ids$labels[dip]))), c(dip, sid))
  nets <- lapply(seq_along(at), function(k) {
    x <- gsub(":[^,()]*", "", trimws(out[at[k] + 1L]))
    m <- gregexpr("(?<![A-Za-z0-9_#])s[0-9]+(?![A-Za-z0-9_])", x, perl = TRUE)
    regmatches(x, m) <- list(unname(lab[regmatches(x, m)[[1L]]]))
    h <- unique(regmatches(x, gregexpr("#H[0-9]+", x))[[1L]])
    hy <- if (length(h)) data.frame(hybrid = h, species = vapply(h, function(i) hybrid_species(x, i), ""),
                                    parents = vapply(h, function(i) lengths(regmatches(x, gregexpr(paste0(i, "(?![0-9])"), x, perl = TRUE))), 1L),
                                    stringsAsFactors = FALSE, row.names = NULL) else
      data.frame(hybrid = character(), species = character(), parents = integer())
    structure(list(newick = x, evonet = as_evonet(x), hybrids = hy, origins = NULL,
                   extra_lineages = as.numeric(sub(".*: *", "", sc[k]))), class = "polyploid_network")
  })
  res <- nets[[1L]]
  if (length(nets) > 1L) res$networks <- nets
  res
}

# Species below the hybrid node `id` in an extended Newick string.
hybrid_species <- function(nwk, id) {
  p <- regexpr(paste0("\\)", id, "(?![0-9])"), nwk, perl = TRUE)
  if (p < 0L) return("")
  ch <- strsplit(substr(nwk, 1L, p), "")[[1L]]
  depth <- 0L
  for (i in rev(seq_along(ch))) {
    if (ch[i] == ")") depth <- depth + 1L else if (ch[i] == "(") depth <- depth - 1L
    if (depth == 0L) break
  }
  sub <- paste(ch[i:length(ch)], collapse = "")
  s <- setdiff(regmatches(sub, gregexpr("[^(),]+", sub))[[1L]], "")
  paste(sort(unique(s[!startsWith(s, "#")])), collapse = ", ")
}
