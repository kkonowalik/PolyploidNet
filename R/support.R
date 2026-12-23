#' Support for the assignment of homoeologs and the MUL tree
#'
#' Repeats [assign_homoeologs()] on resampled data and reports how often each
#' allele goes to each subgenome, how often each clade of the MUL tree is
#' found, and how often each polyploid is inferred as auto- or allopolyploid.
#'
#' @section Types:
#' * `"trees"`: every replicate draws one gene tree per locus from the tree
#'   sets. With posterior samples this carries the uncertainty of the gene
#'   trees through the whole analysis; with equally parsimonious trees it
#'   shows whether the result depends on which of them is used.
#' * `"bootstrap"`: every replicate draws the loci with replacement: how much
#'   does the result depend on the choice of loci?
#' * `"jackknife"`: leaves out one locus at a time (as many replicates as
#'   loci): does a single locus drive the result?
#' * `"both"`: bootstrap of the loci and one random tree per drawn locus.
#'
#' `"auto"` means `"trees"` if there are several trees per locus, otherwise
#' `"bootstrap"`.
#'
#' The numbering of the subgenomes is arbitrary in every replicate, so the
#' subgenomes are matched to those of the reference analysis by the alleles
#' they share before anything is counted. In the replicates of the bootstrap
#' and the jackknife, some loci are missing; the frequencies of their alleles
#' refer to the replicates in which they were present.
#'
#' @param trees,alleles,outgroup As in [assign_homoeologs()].
#' @param type See below.
#' @param replicates Number of replicates (not used for the jackknife).
#' @param ... Further arguments for [assign_homoeologs()], such as `method` or
#'   `gene_trees`; they apply to the reference analysis and to every
#'   replicate.
#' @param reference Optional result of [assign_homoeologs()] whose MUL tree
#'   gets the support values. By default the analysis of the full data (all
#'   trees of every locus together).
#' @param cores Number of processor cores for the replicates.
#' @param seed Random seed; the state of R's generator is not changed.
#' @return An object of class `homoeolog_support`:
#'   * `membership`: for every polyploid allele, the proportion of replicates
#'     in which it was in each subgenome of the reference, and whether this is
#'     the subgenome of the reference (`reference`);
#'   * `origins`: for every polyploid, the proportion of replicates with 1, 2,
#'     ... parents (1: autopolyploid; see [polyploid_origins()]);
#'   * `closest`: how often each diploid species (or group) is the closest one
#'     to each subgenome;
#'   * `mul_tree`: the MUL tree of the reference with the proportion of
#'     replicates in which each clade was found as node labels;
#'   * `consensus`: majority-rule consensus of the MUL trees of the replicates,
#'     with proportions as node labels;
#'   * `scores`, `trees`: score and MUL tree of every replicate;
#'   * `reference`: the reference analysis; `type`, `replicates`.
#' @examples
#' ex <- read_matlab_input(
#'   system.file("extdata", "example.txt", package = "PolyploidNet"),
#'   polyploids = c(T = 4L))
#' s <- homoeolog_support(ex$trees, ex$alleles, outgroup = "O", replicates = 20)
#' s
#' @export
homoeolog_support <- function(trees, alleles, outgroup,
                              type = c("auto", "trees", "bootstrap", "jackknife", "both"),
                              replicates = 100L, ..., reference = NULL, cores = 1L, seed = 1L) {
  type <- match.arg(type)
  sets <- as_tree_sets(trees)
  several <- any(lengths(sets) > 1L)
  if (type == "auto") type <- if (several) "trees" else "bootstrap"
  if (type %in% c("trees", "both") && !several) {
    stop("type = \"", type, "\" needs several gene trees per locus (see tree_sets()).", call. = FALSE)
  }
  if (!is.numeric(replicates) || length(replicates) != 1L || is.na(replicates) || replicates < 2) {
    stop("`replicates` must be a number of at least 2.", call. = FALSE)
  }
  k <- length(sets)
  if (type %in% c("bootstrap", "jackknife", "both") && k < 3L) {
    stop("Resampling loci needs at least 3 loci.", call. = FALSE)
  }
  local_seed(seed)
  args <- list(...)
  bad <- intersect(names(args), c("trees", "alleles", "outgroup", "jar", "workdir", "keep_files", "branch_lengths"))
  if (length(bad) || identical(args$engine, "phylonet")) {
    stop("homoeolog_support() uses the built-in engine; not allowed here: ",
         paste(c(bad, if (identical(args$engine, "phylonet")) "engine = \"phylonet\""), collapse = ", "),
         call. = FALSE)
  }
  opt <- run_options(args)
  validate_options(outgroup, opt)
  if (is.null(reference)) {
    reference <- do.call(assign_homoeologs, c(list(sets, alleles, outgroup, cores = cores, seed = seed), args))
  } else if (!inherits(reference, "polyploid_mdc")) {
    stop("`reference` must be a result of assign_homoeologs().", call. = FALSE)
  }

  # what every replicate uses, drawn beforehand so that the number of cores
  # does not matter
  n <- if (type == "jackknife") k else as.integer(replicates)
  design <- lapply(seq_len(n), function(r) {
    w <- switch(type, trees = rep(1L, k), jackknife = as.integer(seq_len(k) != r),
                tabulate(sample.int(k, k, replace = TRUE), k))
    pick <- vapply(lengths(sets), function(m) if (m > 1L && type %in% c("trees", "both")) sample.int(m, 1L) else NA_integer_, 1L)
    list(w = w, pick = pick, seed = sample.int(.Machine$integer.max, 1L))
  })
  a <- as.data.frame(alleles, stringsAsFactors = FALSE)
  opt$cores <- 1L
  one <- function(d) {
    use <- which(d$w > 0L)
    s <- structure(lapply(use, function(i) {
      if (is.na(d$pick[i])) sets[[i]] else sets[[i]][d$pick[i]]
    }), names = names(sets)[use], class = "tree_sets")
    set.seed(d$seed)
    tab <- a[a$locus %in% names(s), , drop = FALSE]
    r <- tryCatch(run_assignment(s, tab, outgroup, opt, weights = stats::setNames(d$w[use], names(s))),
                  error = function(e) conditionMessage(e))
    if (is.character(r)) return(r)
    r[c("pairings", "mul_tree", "extra_lineages")]
  }
  runs <- par_lapply(design, one, cores)
  failed <- vapply(runs, is.character, TRUE)
  if (all(failed)) stop("All replicates failed: ", runs[[1L]], call. = FALSE)
  if (any(failed)) {
    warning(sum(failed), " of ", n, " replicates failed and were left out: ",
            unique(unlist(runs[failed]))[1L], call. = FALSE)
    runs <- runs[!failed]
  }
  summarise_support(runs, reference, type)
}

# Alleles of a pairings table as one row per allele with a key.
long_pairings <- function(p) {
  al <- strsplit(p$alleles, ",", fixed = TRUE)
  n <- lengths(al)
  data.frame(polyploid = rep(p$polyploid, n), accession = rep(p$accession, n), locus = rep(p$locus, n),
             allele = unlist(al), subgenome = rep(p$subgenome, n), stringsAsFactors = FALSE)
}

summarise_support <- function(runs, reference, type) {
  ref <- long_pairings(reference$pairings)
  key <- function(x) paste(x$polyploid, x$accession, x$locus, x$allele, sep = "\r")
  rk <- key(ref)
  polys <- unique(ref$polyploid)
  p_of <- vapply(polys, function(p) length(subgenome_tips(reference$mul_tree$tip.label, p)), 1L)
  p_of <- pmax(p_of, vapply(polys, function(p) {
    max(ref$subgenome[ref$polyploid == p],
        vapply(runs, function(r) max(r$pairings$subgenome[r$pairings$polyploid == p]), 0))
  }, 0))
  # replicate labels -> reference labels
  aligned <- lapply(runs, function(r) {
    lp <- long_pairings(r$pairings); lk <- key(lp)
    lp$ref_row <- match(lk, rk)
    map <- character()
    for (p in polys) {
      w <- lp$polyploid == p
      P <- p_of[[p]]
      tab <- table(factor(ref$subgenome[lp$ref_row[w]], seq_len(P)), factor(lp$subgenome[w], seq_len(P)))
      m <- best_matching(t(matrix(as.numeric(tab), P, P)))     # replicate -> reference
      lp$subgenome[w] <- m[lp$subgenome[w]]
      map <- c(map, stats::setNames(paste0(p, "_", m), paste0(p, "_", seq_len(P))))
    }
    list(pairs = lp, tree = relabel_tips(r$mul_tree, map))
  })
  # allele membership
  P <- max(p_of)
  count <- matrix(0, nrow(ref), P)
  for (r in aligned) {
    i <- cbind(r$pairs$ref_row, r$pairs$subgenome)
    count[i] <- count[i] + 1
  }
  seen <- rowSums(count)
  membership <- rbind_all(lapply(seq_len(nrow(ref)), function(i) {
    g <- seq_len(p_of[[ref$polyploid[i]]])
    g <- g[count[i, g] > 0 | g == ref$subgenome[i]]
    data.frame(ref[rep(i, length(g)), c("polyploid", "accession", "locus", "allele")], subgenome = g,
               frequency = if (seen[i] > 0) count[i, g] / seen[i] else NA_real_,
               reference = g == ref$subgenome[i], stringsAsFactors = FALSE)
  }))
  # origins and closest diploids
  orig <- lapply(aligned, function(r) polyploid_origins(r$tree, polys))
  origins <- rbind_all(lapply(polys, function(p) {
    t <- table(unlist(lapply(orig, function(o) { k <- sum(o$polyploid == p); if (k) k })))
    data.frame(polyploid = p, parents = as.integer(names(t)),
               origin = ifelse(as.integer(names(t)) > 1L, "allo", "auto"),
               frequency = as.numeric(t) / sum(t), stringsAsFactors = FALSE)
  }))
  near <- rbind_all(lapply(orig, function(o) {
    g <- strsplit(o$subgenomes, ", ", fixed = TRUE)
    data.frame(subgenome = unlist(g), closest_diploids = rep(o$closest_diploids, lengths(g)),
               stringsAsFactors = FALSE)
  }))
  closest <- stats::aggregate(list(n = rep(1L, nrow(near))), near[c("subgenome", "closest_diploids")], sum)
  tot <- tapply(closest$n, closest$subgenome, sum)
  closest$frequency <- closest$n / as.numeric(tot[closest$subgenome])
  closest <- closest[order(closest$subgenome, -closest$frequency), c("subgenome", "closest_diploids", "frequency")]
  rownames(closest) <- NULL
  # clade frequencies; a clade of the reference counts for the replicates that
  # have all its tips
  trees <- structure(lapply(aligned, `[[`, "tree"), class = "multiPhylo")
  rep_cl <- lapply(trees, function(t) vapply(clades(t), paste, "", collapse = "\r"))
  ref_tree <- reference$mul_tree
  rc <- clades(ref_tree)
  freq <- vapply(rc, function(cl) {
    has <- vapply(trees, function(t) all(cl %in% t$tip.label), TRUE)
    if (!any(has)) return(NA_real_)
    mean(vapply(rep_cl[has], function(x) paste(cl, collapse = "\r") %in% x, TRUE))
  }, 0)
  ref_tree$node.label <- c("", ifelse(is.na(freq), "", format(round(freq, 2), nsmall = 2, trim = TRUE)))
  same <- vapply(trees, function(t) setequal(t$tip.label, trees[[1L]]$tip.label), TRUE)
  consensus <- if (all(same)) majority_consensus(trees) else NULL
  structure(list(membership = membership, origins = origins, closest = closest, mul_tree = ref_tree,
                 consensus = consensus, scores = vapply(runs, `[[`, 0, "extra_lineages"),
                 trees = trees, reference = reference, type = type, replicates = length(runs)),
            class = "homoeolog_support")
}

majority_consensus <- function(trees) {
  ct <- ape::consensus(trees, p = 0.5, rooted = TRUE)
  key <- vapply(clades(ct), paste, "", collapse = "\r")
  all_cl <- unlist(lapply(trees, function(t) vapply(clades(t), paste, "", collapse = "\r")))
  f <- vapply(key, function(x) sum(all_cl == x) / length(trees), 0)
  ct$node.label <- c("", format(round(unname(f), 2), nsmall = 2, trim = TRUE))
  ct
}

#' @export
print.homoeolog_support <- function(x, ...) {
  what <- c(trees = "gene trees drawn from the tree sets", bootstrap = "bootstrap of the loci",
            jackknife = "one locus left out at a time",
            both = "bootstrap of the loci and gene trees drawn from the tree sets")[[x$type]]
  cat("Support from ", x$replicates, " replicates (", what, ")\n", sep = "")
  cat("Extra lineages: reference ", fmt_num(x$reference$extra_lineages), "; replicates ",
      fmt_num(min(x$scores)), " to ", fmt_num(max(x$scores)), "\n", sep = "")
  m <- x$membership[x$membership$reference, , drop = FALSE]
  for (p in unique(m$polyploid)) {
    o <- x$origins[x$origins$polyploid == p, , drop = FALSE]
    cat("\n", p, ": ", paste0(o$parents, ifelse(o$parents == 1L, " parent (auto) ", " parents (allo) "),
                              sprintf("%.0f%%", 100 * o$frequency), collapse = "; "), "\n", sep = "")
    for (g in sort(unique(m$subgenome[m$polyploid == p]))) {
      mg <- m[m$polyploid == p & m$subgenome == g, , drop = FALSE]
      s <- x$closest[x$closest$subgenome == paste0(p, "_", g), , drop = FALSE]
      s <- utils::head(s, 3L)
      cat("  ", p, "_", g, ": mean allele support ", sprintf("%.0f%%", 100 * mean(mg$frequency, na.rm = TRUE)),
          "; closest diploids: ", paste0(trunc_line(s$closest_diploids, 50L), " ", sprintf("%.0f%%", 100 * s$frequency),
                                         collapse = "; "), "\n", sep = "")
    }
  }
  cat("\nMUL tree with clade support:\n", ape::write.tree(x$mul_tree), "\n", sep = "")
  invisible(x)
}

#' Plot the support for a MUL tree or for the alleles
#'
#' @param x A [homoeolog_support()] result.
#' @param what `"tree"`: the MUL tree of the reference analysis with clade
#'   support; `"consensus"`: the majority-rule consensus of the replicates;
#'   `"alleles"`: one bar per allele with the proportion of replicates in each
#'   subgenome.
#' @param polyploid For `"alleles"`: which polyploid (default: the first).
#' @param ... Passed to [ape::plot.phylo()] or [graphics::barplot()].
#' @return `x`, invisibly.
#' @export
plot.homoeolog_support <- function(x, what = c("tree", "consensus", "alleles"), polyploid = NULL, ...) {
  what <- match.arg(what)
  if (what == "alleles") {
    m <- x$membership
    if (is.null(polyploid)) polyploid <- m$polyploid[1L]
    m <- m[m$polyploid == polyploid, , drop = FALSE]
    if (!nrow(m)) stop("no such polyploid: ", polyploid, call. = FALSE)
    id <- paste(m$locus, m$allele)
    p <- max(m$subgenome)
    h <- matrix(0, p, length(unique(id)), dimnames = list(paste0(polyploid, "_", seq_len(p)), unique(id)))
    h[cbind(m$subgenome, match(id, unique(id)))] <- m$frequency
    ref <- m$subgenome[m$reference][match(unique(id), id[m$reference])]
    h <- h[, order(ref), drop = FALSE]
    args <- list(...)
    def <- list(col = grDevices::hcl.colors(p, "Dark 3"), border = NA, las = 2, cex.names = 0.6,
                ylab = "proportion of replicates", main = polyploid, legend.text = TRUE,
                args.legend = list(x = "topright", bty = "n", cex = 0.7), xlim = c(0, ncol(h) * 1.35))
    do.call(graphics::barplot, c(list(h), args, def[setdiff(names(def), names(args))]))
    return(invisible(x))
  }
  tree <- if (what == "tree") x$mul_tree else x$consensus
  if (is.null(tree)) stop("no consensus: the replicates do not all have the same tips", call. = FALSE)
  tree$edge.length <- NULL
  args <- list(...)
  if (!"tip.color" %in% names(args)) {
    y <- x$reference; y$mul_tree <- tree
    args$tip.color <- mul_tip_colors(y)
  }
  do.call(ape::plot.phylo, c(list(tree), args))
  lab <- suppressWarnings(round(100 * as.numeric(tree$node.label)))
  w <- which(!is.na(lab))
  ape::nodelabels(lab[w], node = length(tree$tip.label) + w, frame = "none", adj = c(1.2, -0.3), cex = 0.7)
  invisible(x)
}
