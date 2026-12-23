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
#' refer to the replicates in which they were present. Likewise, a replicate
#' in which the closest diploids of a polyploid are missing says nothing about
#' its origin and is not counted there (see the columns `replicates`).
#'
#' If several assignments are equally good in a replicate, one of them is drawn
#' at random, and equally good MUL trees share the weight of the replicate (up
#' to 10 of them are drawn). What the data do not resolve therefore gets a low
#' support.
#'
#' @param trees,alleles,outgroup As in [assign_homoeologs()].
#' @param type See below.
#' @param replicates Number of replicates (not used for the jackknife).
#' @param ... Further arguments for [assign_homoeologs()], such as `method` or
#'   `gene_trees`; they apply to the reference analysis and to every
#'   replicate.
#' @param reference Optional result of [assign_homoeologs()] for the same
#'   data, whose MUL tree gets the support values; the replicates then use its
#'   settings. Only `starts`, `iterations` and `max_ties` can be given anew, to
#'   search less in the replicates. By default the analysis of the full data (all trees of every
#'   locus together).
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
#'   * `parents`: how often each combination of parents was found, polyploid
#'     parents included (see [polyploid_parents()]);
#'   * `polyploid_parents`: how often each `parent` of lower ploidy was a parent
#'     of each `polyploid`, whatever the other parents were;
#'   * `mul_tree`: the MUL tree of the reference with the proportion of
#'     replicates in which each clade was found as node labels;
#'   * `consensus`: majority-rule consensus of the MUL trees of the replicates,
#'     with proportions as node labels;
#'   * `scores`, `trees`: score and (one) MUL tree of every replicate;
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
  a <- table_df(alleles)
  a <- a[a$locus %in% names(sets), , drop = FALSE]
  if (!is.null(reference)) args <- reference_args(reference, args, a, outgroup)
  opt <- run_options(args)
  validate_options(outgroup, opt)
  if (is.null(reference)) {
    reference <- do.call(assign_homoeologs, c(list(sets, alleles, outgroup, cores = cores, seed = seed), args))
  }
  # the same method in every replicate, whatever its number of loci
  opt$method <- reference$settings$method
  opt$refine <- reference$settings$refine
  opt$max_runs <- Inf
  opt$ties <- "random"
  opt$cores <- 1L

  # what every replicate uses, drawn beforehand so that the number of cores
  # does not matter
  n <- if (type == "jackknife") k else as.integer(replicates)
  design <- lapply(seq_len(n), function(r) {
    w <- switch(type, trees = rep(1L, k), jackknife = as.integer(seq_len(k) != r),
                tabulate(sample.int(k, k, replace = TRUE), k))
    pick <- vapply(lengths(sets), function(m) if (m > 1L && type %in% c("trees", "both")) sample.int(m, 1L) else NA_integer_, 1L)
    list(w = w, pick = pick, seed = sample.int(.Machine$integer.max, 1L))
  })
  one <- function(d) {
    use <- which(d$w > 0L)
    s <- structure(lapply(use, function(i) {
      if (is.na(d$pick[i])) sets[[i]] else sets[[i]][d$pick[i]]
    }), names = names(sets)[use], class = "tree_sets")
    set.seed(d$seed)
    tab <- a[a$locus %in% names(s), , drop = FALSE]
    o <- opt
    o$subgenomes <- opt$subgenomes[names(opt$subgenomes) %in% unit_names(tab, opt$pool_accessions)]
    r <- tryCatch(run_assignment(s, tab, outgroup, o, weights = stats::setNames(d$w[use], names(s))),
                  error = function(e) conditionMessage(e))
    if (is.character(r)) return(r)
    m <- length(r$equal_trees)
    list(pairings = r$pairings, extra_lineages = r$extra_lineages,
         trees = unclass(r$equal_trees)[sample.int(m, min(m, 10L))])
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

# Names of the polyploids of an allele table.
unit_names <- function(a, pool) {
  a <- a[!is.na(a$ploidy) & a$ploidy > 2L, , drop = FALSE]
  unique(if (pool) a$species else a$accession)
}

# Arguments for the replicates of a given reference analysis; errors if it
# does not belong to the data or to the other arguments.
reference_args <- function(reference, args, a, outgroup) {
  if (!inherits(reference, "polyploid_mdc")) {
    stop("`reference` must be a result of assign_homoeologs().", call. = FALSE)
  }
  s <- reference$settings
  has <- c(list(method = s$method, gene_trees = s$gene_trees, refine = s$refine), s$options)
  has <- has[!vapply(has, is.null, TRUE)]
  # how hard to search may differ, for example less in every replicate
  effort <- intersect(names(args), c("starts", "iterations", "max_ties"))
  has[effort] <- args[effort]
  for (x in setdiff(names(args), c("max_runs", "ties", "engine", "seed", effort))) {
    if (!isTRUE(all.equal(args[[x]], has[[x]], check.attributes = FALSE)) && !identical(args[[x]], "auto")) {
      stop("`reference` was made with a different `", x, "`.", call. = FALSE)
    }
  }
  if (!setequal(outgroup, s$outgroup)) stop("`reference` was made with a different `outgroup`.", call. = FALSE)
  r <- long_pairings(reference$pairings)
  a <- a[!is.na(a$ploidy) & a$ploidy > 2L, , drop = FALSE]
  if (!setequal(paste(r$accession, r$locus, r$allele, sep = "\r"), paste(a$accession, a$locus, a$allele, sep = "\r"))) {
    stop("`reference` was made with other loci or other polyploid alleles.", call. = FALSE)
  }
  has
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
  n_sub <- reference$settings$n_subgenomes
  polys <- names(n_sub)
  # replicate labels -> reference labels
  aligned <- lapply(runs, function(r) {
    lp <- long_pairings(r$pairings); lk <- key(lp)
    lp$ref_row <- match(lk, rk)
    map <- character()
    for (p in intersect(polys, lp$polyploid)) {
      w <- lp$polyploid == p
      P <- n_sub[[p]]
      tab <- table(factor(ref$subgenome[lp$ref_row[w]], seq_len(P)), factor(lp$subgenome[w], seq_len(P)))
      m <- best_matching(t(matrix(as.numeric(tab), P, P)))     # replicate -> reference
      lp$subgenome[w] <- m[lp$subgenome[w]]
      map <- c(map, stats::setNames(paste0(p, "_", m), paste0(p, "_", seq_len(P))))
    }
    list(pairs = lp, trees = lapply(r$trees, relabel_tips, map = map))
  })
  # allele membership
  P <- max(n_sub)
  count <- matrix(0, nrow(ref), P)
  for (r in aligned) {
    i <- cbind(r$pairs$ref_row, r$pairs$subgenome)
    count[i] <- count[i] + 1
  }
  seen <- rowSums(count)
  membership <- rbind_all(lapply(seq_len(nrow(ref)), function(i) {
    g <- seq_len(n_sub[[ref$polyploid[i]]])
    g <- g[count[i, g] > 0 | g == ref$subgenome[i]]
    data.frame(ref[rep(i, length(g)), c("polyploid", "accession", "locus", "allele")], subgenome = g,
               frequency = if (seen[i] > 0) count[i, g] / seen[i] else NA_real_,
               reference = g == ref$subgenome[i], stringsAsFactors = FALSE)
  }))
  # all trees of the replicates; the trees of a replicate share its weight
  trees <- unlist(lapply(aligned, `[[`, "trees"), recursive = FALSE)
  rep_of <- rep(seq_along(aligned), lengths(lapply(aligned, `[[`, "trees")))
  wt <- 1 / tabulate(rep_of)[rep_of]
  has <- function(tips) vapply(trees, function(t) all(tips %in% t$tip.label), TRUE)
  # origins and closest diploids, from the replicates that have the closest
  # diploids of the reference
  ref_or <- polyploid_origins(reference)
  orig <- lapply(trees, origins_table, n = n_sub)
  origins <- closest <- NULL
  for (p in polys) {
    ok <- which(has(unlist(attr(ref_or, "species")[ref_or$polyploid == p])) &
                  vapply(orig, function(o) p %in% o$polyploid, TRUE))
    o <- lapply(orig[ok], function(o) o[o$polyploid == p, , drop = FALSE])
    n_rep <- length(unique(rep_of[ok]))
    f <- if (length(ok)) tapply(wt[ok], vapply(o, nrow, 1L), sum) / n_rep
    origins <- rbind(origins, data.frame(
      polyploid = p, parents = if (length(ok)) as.integer(names(f)) else NA_integer_,
      origin = if (length(ok)) ifelse(as.integer(names(f)) > 1L, "allo", "auto") else NA_character_,
      frequency = if (length(ok)) as.numeric(f) else NA_real_, replicates = n_rep, stringsAsFactors = FALSE))
    if (!length(ok)) next
    g <- lapply(o, function(x) strsplit(x$subgenomes, ", ", fixed = TRUE))
    near <- data.frame(subgenome = unlist(g),
                       closest_diploids = unlist(Map(function(x, y) rep(x$closest_diploids, lengths(y)), o, g)),
                       frequency = rep(wt[ok] / n_rep, vapply(g, function(y) sum(lengths(y)), 1L)))
    near <- stats::aggregate(near["frequency"], near[c("subgenome", "closest_diploids")], sum)
    near$replicates <- n_rep
    closest <- rbind(closest, near[order(match(near$subgenome, paste0(p, "_", seq_len(n_sub[[p]]))), -near$frequency), ])
  }
  if (!is.null(closest)) rownames(closest) <- NULL
  # parents, counted in the replicates that have all species of the reference
  pl <- reference$settings$ploidy
  ok <- which(has(reference$mul_tree$tip.label))
  parents <- poly_parents <- NULL
  if (length(ok) && !is.null(pl)) {
    pt <- lapply(trees[ok], parents_table, n = n_sub, ploidy = pl)
    q <- lapply(pt, function(d) d[d$type == "polyploid", c("polyploid", "parent")])
    q <- cbind(rbind_all(q), frequency = rep(wt[ok], vapply(q, nrow, 1L)))
    if (nrow(q)) {
      q <- stats::aggregate(q["frequency"], q[c("polyploid", "parent")], sum)
      q$frequency <- q$frequency / length(unique(rep_of[ok]))
      poly_parents <- q[order(match(q$polyploid, polys), -q$frequency), ]
      rownames(poly_parents) <- NULL
    }
    tx <- lapply(pt, parents_text)
    parents <- data.frame(polyploid = unlist(lapply(tx, names)), parents = unlist(tx), frequency = rep(wt[ok], lengths(tx)))
    parents <- stats::aggregate(parents["frequency"], parents[c("polyploid", "parents")], sum)
    parents$frequency <- parents$frequency / length(unique(rep_of[ok]))
    parents <- parents[order(match(parents$polyploid, polys), -parents$frequency), ]
    rownames(parents) <- NULL
  }
  # clade frequencies; a clade of the reference counts for the replicates that
  # have all its tips
  tree_cl <- lapply(trees, function(t) vapply(clades(t), paste, "", collapse = "\r"))
  ref_tree <- reference$mul_tree
  freq <- vapply(clades(ref_tree), function(cl) {
    h <- has(cl)
    if (!any(h)) return(NA_real_)
    sum(wt[h & vapply(tree_cl, function(x) paste(cl, collapse = "\r") %in% x, TRUE)]) / sum(wt[h])
  }, 0)
  ref_tree$node.label <- c("", ifelse(is.na(freq), "", format_freq(freq)))
  tips <- trees[[1L]]$tip.label
  consensus <- if (all(vapply(trees, function(t) setequal(t$tip.label, tips), TRUE))) {
    f <- tapply(rep(wt, lengths(tree_cl)), unlist(tree_cl), sum) / length(aligned)
    f <- f[f > 0.5 + EPS]
    tree_from_clades(tips, strsplit(names(f), "\r", fixed = TRUE), format_freq(as.numeric(f)))
  }
  structure(list(membership = membership, origins = origins, closest = closest, parents = parents,
                 polyploid_parents = poly_parents, mul_tree = ref_tree,
                 consensus = consensus, scores = vapply(runs, `[[`, 0, "extra_lineages"),
                 trees = structure(trees[!duplicated(rep_of)], class = "multiPhylo"), reference = reference, type = type, replicates = length(runs)),
            class = "homoeolog_support")
}

format_freq <- function(x) format(round(x, 2), nsmall = 2, trim = TRUE)

# Rooted tree from compatible clades (sets of tips) with node labels.
tree_from_clades <- function(tips, clades, labels) {
  size <- lengths(clades)
  write <- function(set, label, inside) {
    inside <- inside[order(-size[inside])]
    out <- character(); left <- set
    for (k in inside) {
      if (!all(clades[[k]] %in% left)) next               # part of a larger one
      left <- setdiff(left, clades[[k]])
      sub <- inside[size[inside] < size[k] & vapply(clades[inside], function(x) all(x %in% clades[[k]]), TRUE)]
      out <- c(out, write(clades[[k]], labels[k], sub))
    }
    paste0("(", paste(c(out, paste0("t", match(left, tips))[seq_along(left)]), collapse = ","), ")", label)
  }
  tr <- ape::read.tree(text = paste0(write(tips, "", seq_along(clades)), ";"))
  tr$tip.label <- tips[as.integer(substring(tr$tip.label, 2L))]
  if (is.null(tr$node.label)) tr$node.label <- rep("", tr$Nnode)
  tr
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
    cat("\n", p, ": ", if (o$replicates[1L] == 0L) "origin unknown, its closest diploids are in no replicate" else
      paste0(o$parents, ifelse(o$parents == 1L, " parent (auto) ", " parents (allo) "),
             sprintf("%.0f%%", 100 * o$frequency), collapse = "; "),
      if (o$replicates[1L] < x$replicates) paste0(" (of ", o$replicates[1L], " replicates that have its closest diploids)"),
      "\n", sep = "")
    for (g in sort(unique(m$subgenome[m$polyploid == p]))) {
      mg <- m[m$polyploid == p & m$subgenome == g, , drop = FALSE]
      s <- x$closest[x$closest$subgenome == paste0(p, "_", g), , drop = FALSE]
      s <- utils::head(s, 3L)
      cat("  ", p, "_", g, ": mean allele support ", sprintf("%.0f%%", 100 * mean(mg$frequency, na.rm = TRUE)),
          if (nrow(s)) paste0("; closest diploids: ", paste0(trunc_line(s$closest_diploids, 50L), " ",
                                                             sprintf("%.0f%%", 100 * s$frequency), collapse = "; ")),
          "\n", sep = "")
    }
  }
  ref <- if (!is.null(x$parents)) polyploid_parents(x$reference)
  ref <- ref[ref$type == "polyploid", , drop = FALSE]
  key <- function(d) paste(d$polyploid, d$parent, sep = "\r")
  pp <- x$polyploid_parents
  if (length(new <- setdiff(key(ref), key(pp)))) {
    pp <- rbind(pp, cbind(ref[match(new, key(ref)), c("polyploid", "parent")], frequency = 0))
  }
  pp <- pp[key(pp) %in% key(ref) | pp$frequency >= 0.2, , drop = FALSE]
  if (NROW(pp)) {
    cat("\nPolyploids as parents of polyploids (* in the analysis of all data):\n")
    cat(paste0("  ", pp$parent, " of ", pp$polyploid, ": ", sprintf("%.0f%%", 100 * pp$frequency),
               ifelse(key(pp) %in% key(ref), " *", ""), "\n"), sep = "")
  }
  cat("\nMUL tree with clade support:\n", newick_text(x$mul_tree), "\n", sep = "")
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
  if (!"underscore" %in% names(args)) args$underscore <- TRUE
  do.call(ape::plot.phylo, c(list(tree), args))
  lab <- suppressWarnings(round(100 * as.numeric(tree$node.label)))
  w <- which(!is.na(lab))
  ape::nodelabels(lab[w], node = length(tree$tip.label) + w, frame = "none", adj = c(1.2, -0.3), cex = 0.7)
  invisible(x)
}
