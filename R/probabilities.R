# Posterior probabilities of the parents of polyploids: all species in one
# tree, sampled with src/coal_mcmc.cpp.

#' How probable is every possible parent of a polyploid?
#'
#' Puts all diploids and all polyploids into one species tree and visits
#' thousands of possible trees, each as often as it is probable. The share of the
#' trees in which something is true is its probability: that a polyploid is an
#' allopolyploid, that one of its parents is close to species X, that a tetraploid
#' is a parent of a hexaploid, that a parent was not sampled, or that a diploid is
#' a hybrid.
#'
#' [infer_parents()] looks for the single best tree, one polyploid at a time, and is
#' much faster. This function takes longer, but it also uses what the polyploids say
#' about each other, and it shows all alternatives with their probabilities.
#'
#' @section What the probabilities mean:
#' Before the data are seen, every number of parents is equally probable (from one up
#' to the number of genomes), and so are all places of a parental lineage in the tree.
#' The column `prior` of the tables shows the probability before the data. A
#' probability that is not clearly higher than `prior` means that the data say
#' nothing about it.
#'
#' Low probabilities are often spread over close relatives. If
#' two sister species have 0.5 each, the parent is almost certainly one of them:
#' look at `where`, which gives for each parent the smallest group of related species
#' that contains it with a probability of at least 0.9, and at `groups`.
#' `scenarios` lists whole combinations of parents; the first rows up to a
#' `cumulative` value of 0.95 together contain the truth with a probability of 95%.
#'
#' All this is true if the model is true: gene trees without errors, differences
#' between them by incomplete lineage sorting only, no selection. Errors in the gene
#' trees make the probabilities too extreme.
#'
#' @section How sure is the result?:
#' There are two more questions, and they have their own answers:
#' * *Did the calculation run long enough?* The column `error` is the standard error
#'   from the differences between the `chains`. If it is large, a note says so: use
#'   more `cycles`.
#' * *Does the result depend on a single locus?* `leave_out = TRUE` repeats the
#'   analysis without each of the loci in turn. The table `leave_out` shows the
#'   lowest and the highest probability, and which locus is responsible for the
#'   lowest. A probability of 0.95 that falls to 0.4 without one of the loci needs
#'   more data. This takes as many times longer as there are loci.
#'
#' [loci_needed()] estimates how many loci would give a clear answer.
#'
#' @section Polyploids as parents:
#' All polyploids are in the tree together, so nothing has to be decided in advance,
#' and every order of events is considered. A polyploid of *lower* ploidy counts as a
#' parent if each of its parental lineages is the closest relative of a lineage of the
#' other one. The table `polyploid_parents` gives the probability of this (`parent`)
#' and of sharing at least one lineage (`shares_lineage`), for example because both have a
#' parent in common. For polyploids with the same or a higher ploidy only the
#' latter is given: gene trees cannot tell which of the two is older.
#'
#' The column `cross` of `scenarios` says how the ploidy could have come about, e.g.
#' `"4x crossed with 2x, and doubling or unreduced gametes"` for a hexaploid. It is a
#' consequence of the ploidies, not a result of the analysis. If only one of
#' two subgenomes of a parent is found, because the other one was lost or not
#' sequenced, or if the parent is a close relative of the polyploid in the data set,
#' the same signal appears. Read "parent" as "this polyploid or a relative with the
#' same subgenomes".
#'
#' @section Parents that were not sampled or are extinct:
#' If the closest relative of a parental lineage is not a single species but a whole
#' group of them (`sampled = FALSE` in `parents`), the lineage branched off before
#' these species separated: it belongs to their ancestor, or to a relative that is
#' extinct or missing in the data. The column `unsampled` of `origin` is the
#' probability that there is at least one such parent. An unsampled parent that is
#' the sister of a sampled species cannot be recognised directly. The column `split` of
#' `parents` helps: it is the length of the branch between the species and
#' the point where the parental lineage joins it, in coalescent units. A
#' long branch (well above 1) means that the parent was
#' a relative of this species rather than the species itself. It needs at least two
#' alleles of the diploid at several loci.
#'
#' @section Hybrids among the diploids:
#' With `hybrids = TRUE`, or with the names of some species, a diploid can have two
#' parental lineages, too. Each of its alleles comes from one of them, with a share that
#' is estimated. The table `hybrids` gives the probability, the most probable
#' parents and the shares. `hybrid_prior` is the probability before the data are seen. This
#' covers hybrid species and strong recent introgression. It does not cover a single gene that moved
#' between species long ago. If a hybrid diploid was itself the parent of a polyploid,
#' the polyploid can show the lineages of both parents of the diploid.
#'
#' @section Time:
#' One cycle changes the lineages of every polyploid and the rest of the tree. Its
#' time grows with the number of alleles and species. The example takes a
#' few seconds; the five loci and 13 species of the *Leucanthemopsis* data about one
#' second per cycle and chain. Chains run in parallel with `cores`. Start
#' with 200 cycles to see how long it takes. For very high ploidies (above
#' 12x) use [infer_parents()].
#'
#' @param trees,alleles,outgroup As in [infer_parents()]: rooted gene trees, the
#'   allele table, and the outgroup species.
#' @param polyploids Names of the polyploids to include (default: all of them).
#' @param hybrids `TRUE`: every diploid of the ingroup may be a hybrid; or the names of
#'   the species that may be hybrids. Default: none.
#' @param sequences,pool_accessions,min_length As in [infer_parents()].
#' @param sets What to do with several gene trees per locus ([tree_sets()]): use their
#'   majority-rule consensus, or change between them while the calculation runs
#'   (`"average"`), so that the uncertainty of the gene trees is part of the result.
#'   For the latter, use many trees per locus.
#' @param cycles Length of each chain. The first quarter is not used.
#' @param chains Number of independent chains, with different first trees.
#' @param leave_out Repeat the analysis without each of the loci? See above.
#' @param hybrid_prior Probability that a diploid is a hybrid, before the data are seen.
#' @param cores Number of processor cores.
#' @param seed Random seed; the state of R's generator is not changed.
#' @return An object of class `parent_probabilities`, a list of tables. All have a
#'   column `polyploid`, and most of them `probability`, `error` and `prior`:
#'   * `origin`: one row per polyploid, with the probabilities of `auto` and `allo`,
#'     the most probable number of parents, and `unsampled`;
#'   * `n_parents`: the probability of every number of different parents;
#'   * `parents`: the probability that a parental lineage is closest to a species, or to a
#'     group of species; with `sets`, the mean number of chromosome sets from there if
#'     it is a parent, and `split`;
#'   * `groups`: the same for all groups of related diploids (at least one
#'     parent belongs to the group), and `where`, the smallest group for each parent;
#'   * `scenarios`: combinations of parents, with `cumulative` probabilities and the
#'     possible `cross`;
#'   * `polyploid_parents`, `hybrids` and `leave_out`: see above;
#'   * `alleles`: for every allele of a polyploid the most probable closest diploids of its
#'     parental lineage;
#'   * `tree`: a `phylo` that represents the sampled trees: the one with the most
#'     frequent clades. Node labels are the frequencies of the clades. Every parental
#'     lineage is a tip, `<name>_1`, `<name>_2`, ...; the attribute `genomes` has their
#'     numbers of genomes;
#'   * `loglik` (one vector per chain), `notes`, `settings`, and `model` (for
#'     [loci_needed()]).
#' @seealso [infer_parents()] for a quick answer; [loci_needed()].
#' @references Green PJ (1995) Reversible jump Markov chain Monte Carlo computation and
#'   Bayesian model determination. *Biometrika* 82: 711-732.
#'   \doi{10.1093/biomet/82.4.711}
#'
#'   Wu Y (2012) Coalescent-based species tree inference from gene tree topologies
#'   under incomplete lineage sorting by maximum likelihood. *Evolution* 66: 763-775.
#'   \doi{10.1111/j.1558-5646.2011.01476.x}
#' @examples
#' ex <- read_matlab_input(
#'   system.file("extdata", "example.txt", package = "PolyploidNet"),
#'   polyploids = c(T = 4L))
#' # (short chains, to save time; use at least the default for real data)
#' r <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 60, chains = 2)
#' r
#' r$scenarios
#' plot(r)
#' @export
parent_probabilities <- function(trees, alleles, outgroup, polyploids = NULL, hybrids = FALSE, sequences = NULL,
                                 pool_accessions = FALSE, sets = c("consensus", "average"), min_length = 1e-5,
                                 cycles = 1000, chains = 4, leave_out = FALSE, hybrid_prior = 0.1, cores = 1L, seed = 1L) {
  sets <- match.arg(sets)
  whole <- function(x, min) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= min && x %% 1 == 0
  if (!whole(cycles, 20)) stop("`cycles` must be a whole number of at least 20.", call. = FALSE)
  if (!whole(chains, 1)) stop("`chains` must be a whole number of at least 1.", call. = FALSE)
  if (!is.null(sequences) && !(whole(sequences, 1) && sequences <= 2)) stop("`sequences` must be 1, 2 or NULL.", call. = FALSE)
  if (!is.logical(leave_out) || length(leave_out) != 1L || is.na(leave_out)) stop("`leave_out` must be TRUE or FALSE.", call. = FALSE)
  if (!is.numeric(hybrid_prior) || length(hybrid_prior) != 1L || !is.finite(hybrid_prior) || hybrid_prior <= 0 || hybrid_prior >= 1) {
    stop("`hybrid_prior` must be a number between 0 and 1.", call. = FALSE)
  }
  if (!(is.logical(hybrids) && length(hybrids) == 1L && !is.na(hybrids)) && !(is.character(hybrids) && !anyNA(hybrids))) {
    stop("`hybrids` must be TRUE, FALSE or names of diploid species.", call. = FALSE)
  }
  opt <- run_options(list(pool_accessions = pool_accessions, cores = cores))
  validate_options(outgroup, opt)
  local_seed(seed)
  pre <- coal_prepare(trees, alleles, outgroup, opt, sets, min_length)
  dat <- joint_data(pre$ctx, polyploids, sequences, hybrids, sets == "consensus")
  con <- joint_control(dat, cycles, hybrid_prior)
  res <- joint_result(joint_run(dat, con, chains, cores), dat, pre$ctx)
  if (leave_out) {
    res$leave_out <- joint_leave_out(dat, con, chains, cores, res)
    res$leave_out$without <- pre$ctx$loci[dat$locus][res$leave_out$without]
  }
  res$notes <- c(pre$notes, res$notes)
  res$settings <- list(outgroup = outgroup, sets = sets, cycles = cycles, chains = chains, hybrid_prior = hybrid_prior,
                       hybrids = dat$names[dat$kind == 2L], loci = pre$ctx$loci[dat$locus],
                       ploidy = stats::setNames(dat$ploidy, dat$names)[dat$kind == 1L],
                       sequences = stats::setNames(dat$per, dat$names)[dat$kind == 1L])
  res$call <- match.call()
  structure(res, class = "parent_probabilities")
}

joint_control <- function(d, cycles, hybrid_prior = 0.1, every = 1, focal = 10, free = 30, eps = 0.1, max_states = 5e4, block = 5) {
  c(outgroup = d$outgroup - 1, eps = eps, max_states = max_states, longest = 8, hybrid = hybrid_prior, prior_only = 0,
    cycles = cycles, every = every, focal = focal, free = free, shake = 0, block = block)
}

# Gene trees with all species. Species: diploids first, then the polyploids.
joint_data <- function(ctx, polyploids, sequences, hybrids, consensus) {
  tab <- ctx$tab
  all_names <- vapply(ctx$plans, `[[`, "", "name")
  if (is.null(polyploids)) polyploids <- all_names
  bad <- setdiff(polyploids, all_names)
  if (length(bad)) stop("Not a polyploid of the allele table: ", paste(bad, collapse = ", "), call. = FALSE)
  plans <- ctx$plans[match(unique(polyploids), all_names)]
  dip <- unique(tab$species_id[tab$ploidy == 2L])
  sid <- c(dip, vapply(plans, `[[`, "", "sid"))
  names_ <- c(id_to_label(dip, ctx$ids), vapply(plans, `[[`, "", "name"))
  og <- match(unique(tab$species_id[tab$species %in% ctx$outgroup & tab$ploidy == 2L]), dip)
  ploidy <- c(rep(2L, length(dip)), vapply(plans, `[[`, 1L, "ploidy"))
  even <- ploidy %% 2L == 0L
  genomes <- ifelse(even, ploidy %/% 2L, ploidy)
  per <- rep(1L, length(sid))
  for (i in seq_along(plans)) {
    count <- max(vapply(plans[[i]]$groups, function(g) length(g$alleles), 1L))
    j <- length(dip) + i
    per[j] <- if (!is.null(sequences)) as.integer(sequences) else if (even[j] && count > genomes[j]) 2L else 1L
    if (count > genomes[j] * per[j]) {
      stop(names_[j], " (", ploidy[j], "x) has ", count, " alleles at a locus, more than ", genomes[j], " genomes with ",
           per[j], " sequence", if (per[j] > 1L) "s", " each.", call. = FALSE)
    }
  }
  # diploids that may be hybrids
  if (is.logical(hybrids)) hybrids <- if (isTRUE(hybrids)) names_[setdiff(seq_along(dip), og)] else character()
  bad <- setdiff(hybrids, names_[setdiff(seq_along(dip), og)])
  if (length(bad)) stop("Not a diploid species of the ingroup: ", paste(bad, collapse = ", "), call. = FALSE)
  kind <- ifelse(seq_along(sid) > length(dip), 1L, ifelse(names_ %in% hybrids, 2L, 0L))
  # several outgroups are free to move below an artificial root
  root <- length(og) > 1L
  if (root) { names_ <- c(names_, "(root)"); sid <- c(sid, NA); ploidy <- c(ploidy, 2L); genomes <- c(genomes, 1L); per <- c(per, 1L); kind <- c(kind, 0L) }
  species <- match(tab$species_id, sid)
  key <- ifelse(is.na(species) | kind[species] > 0L, NA, species)
  names(key) <- names(species) <- tab$allele_id
  accession <- stats::ave(match(tab$accession, unique(tab$accession)), tab$species_id, FUN = function(x) match(x, unique(x))) - 1L
  names(accession) <- tab$allele_id
  out <- tab$allele_id[is.na(species)]
  loci <- alleles <- list()
  used <- integer()
  for (i in seq_along(ctx$sets_by_locus)) {
    set <- unclass(ctx$sets_by_locus[[i]])
    if (length(setdiff(set[[1L]]$tip.label, out)) < 3L) next
    trees <- lapply(set, function(t) {
      x <- drop_tips(t, out)
      if (ape::is.rooted(t) && !ape::is.rooted(x)) x$root.edge <- 0
      x
    })
    if (consensus) trees <- unclass(consensus_gene_trees(structure(list(trees), class = "tree_sets")))
    trees <- lapply(trees, coal_tree)
    k <- vapply(trees, topology_key, "", species = key)
    first <- !duplicated(k)
    w <- as.numeric(table(factor(k, k[first]))) / length(k)
    al <- trees[[1L]]$tips
    loci[[length(loci) + 1L]] <- list(species[al] - 1L, as.integer(accession[al]),
                                      lapply(unname(trees[first]), function(t) list(t$parent, match(t$tips, al) - 1L)), w)
    alleles[[length(alleles) + 1L]] <- al
    used <- c(used, i)
  }
  absent <- setdiff(which(kind == 1L), unlist(lapply(loci, `[[`, 1L)) + 1L)
  if (length(absent)) stop(names_[absent[1L]], " has no alleles in a gene tree with at least 3 tips.", call. = FALSE)
  d <- list(names = names_, sid = sid, kind = kind, ploidy = as.integer(ploidy), genomes = as.integer(genomes), per = per,
            outgroup = if (root) length(sid) else og, root = root, loci = lapply(loci, unname), alleles = alleles, locus = used)
  d$slot <- cumsum(c(0L, ifelse(kind == 1L, genomes, ifelse(kind == 2L, 2L, 1L))))[seq_along(sid)]
  d$owner <- rep(seq_along(sid), ifelse(kind == 1L, genomes, ifelse(kind == 2L, 2L, 1L)))
  d$start <- joint_start(ctx, species, sid, og, root)
  d
}

# First tree: the one with the fewest extra lineages, every polyploid as one species
joint_start <- function(ctx, species, sid, og, root) {
  tab <- ctx$tab
  real <- sid[!is.na(sid)]
  gone <- tab$allele_id[is.na(species)]
  nt <- lengths(ctx$sets_by_locus)
  first <- lapply(ctx$sets_by_locus, function(s) drop_tips(unclass(s)[[1L]], gone))
  enc <- encode_trees(first, tab$allele_id, weights = rep(1, length(first)), locus = seq_along(first))
  tr <- engine_mdc(enc, species, real, og, FALSE, engine_control(12L, restarts = 20L), 1L)$tree
  if (length(og) == 1L) tr <- ape::root(ape::unroot(tr), real[og], resolve.root = TRUE)
  tr <- ape::multi2di(tr, random = FALSE)
  tr$edge.length <- rep(1, nrow(tr$edge))
  s <- phylo_to_coal(tr, real)
  if (root) {
    n <- length(s$left)
    s <- list(left = c(s$left, -1L, n - 1L), right = c(s$right, -1L, n), tip = c(s$tip, length(sid) - 1L, -1L), length = c(s$length[-n], 1, 1, 0))
  }
  s[c("left", "right", "tip", "length")]
}

joint_call <- function(d, control) {
  call_engine(C_coal_mcmc, d$loci, unname(d[c("kind", "genomes", "ploidy", "per")]), unname(d$start), control)
}

joint_run <- function(d, control, chains, cores, prior = TRUE) {
  seeds <- sample.int(.Machine$integer.max, chains + 1L)
  jobs <- seq_len(chains + prior)
  out <- par_lapply(jobs, function(i) {
    local_seed(seeds[i])
    con <- control
    if (i > chains) con[c("prior_only", "cycles", "every", "focal", "free")] <- c(1, 20000, 1, 10, 20)
    else if (i > 1L) con["shake"] <- 1
    joint_call(d, con)
  }, cores)
  list(chains = out[seq_len(chains)], prior = if (prior) out[[chains + 1L]])
}

# ---- from samples to probabilities ----

# One table of all lineages of all samples. `burnin`: share of every chain that
# is left out.
joint_samples <- function(chains, burnin = 0.25) {
  n <- length(chains[[1L]]$loglik)
  skip <- floor(n * burnin)
  rows <- lapply(seq_along(chains), function(i) {
    x <- chains[[i]]
    k <- x$sample > skip
    data.frame(sample = x$sample[k] - skip + (i - 1L) * (n - skip), species = x$species[k] + 1L, source = x$source[k] + 1L,
               amount = x$amount[k], own = x$own[k], other = x$other[k], diploids = x$diploids[k], parents = x$parents[k],
               any = x$any[k], stringsAsFactors = FALSE)
  })
  later <- function(name) unlist(lapply(chains, function(x) x[[name]][-seq_len(skip)]))
  if (!skip) later <- function(name) unlist(lapply(chains, `[[`, name))
  list(table = do.call(rbind, rows), n = (n - skip) * length(chains), chain = rep(seq_along(chains), each = n - skip),
       tree = later("tree"), backbone = later("backbone"), loglik = later("loglik"),
       origin = do.call(cbind, lapply(chains, function(x) {
         m <- matrix(x$origin, ncol = n)
         m[, seq_len(n) > skip, drop = FALSE]
       })) + 1L)
}

split_ids <- function(x) lapply(strsplit(x, "+", fixed = TRUE), as.integer)

# "1+3" (numbers of species, from 0) -> names
species_text <- function(x, d) {
  u <- unique(x)
  vapply(split_ids(u), function(i) paste(sort(d$names[i + 1L]), collapse = " + "), "")[match(x, u)]
}

# Everything about polyploid j in every sample
polyploid_draws <- function(s, d, j) {
  t <- s$table[s$table$species == j, , drop = FALSE]
  t$sets <- t$amount * if (d$ploidy[j] %% 2L == 0L) 2 else 1
  # closest polyploids of lower ploidy: number of the species, or 0
  u <- unique(t$parents)
  ids <- split_ids(u)
  sp <- vapply(ids, function(i) { o <- unique(d$owner[i + 1L]); if (length(o) == 1L && d$kind[o] == 1L) o else 0L }, 1L)
  t$near <- sp[match(t$parents, u)]
  # is the polyploid a parent as a whole? All its lineages must be there.
  w <- which(t$near > 0L)
  t$whole <- FALSE
  if (length(w)) {
    slots <- ids[match(t$parents[w], u)]
    k <- unique(data.frame(sample = rep(t$sample[w], lengths(slots)), species = rep(t$near[w], lengths(slots)), slot = unlist(slots)))
    have <- table(factor(k$sample, seq_len(s$n)), factor(k$species, seq_along(d$names)))
    need <- table(factor(s$table$sample, seq_len(s$n)), factor(s$table$species, seq_along(d$names)))
    i <- cbind(t$sample[w], t$near[w])
    t$whole[w] <- have[i] == need[i]
  }
  t$label <- ifelse(t$whole, d$names[pmax(t$near, 1L)], species_text(t$diploids, d))
  one <- !duplicated(t[c("sample", "diploids")])
  list(table = t, n_parents = tabulate(t$sample[one], s$n))
}

# Weighted share of the samples that contain a row, with the standard error from
# the differences between the chains
share_of <- function(sample, weight, chain) {
  hit <- logical(length(weight))
  hit[sample] <- TRUE
  p <- tapply(weight * hit, chain, sum) / tapply(weight, chain, sum)
  c(sum(weight[hit]) / sum(weight), if (length(p) > 1L) stats::sd(p) / sqrt(length(p)) else NA)
}

# All tables for one polyploid. The prior is that every number of parents is
# equally probable; `prior` are samples without data.
polyploid_tables <- function(s, prior, d, j, clades) {
  x <- polyploid_draws(s, d, j)
  p0 <- polyploid_draws(prior, d, j)
  G <- d$genomes[j]
  before <- pmax(tabulate(p0$n_parents, G), 1) / prior$n
  w <- 1 / before[x$n_parents]
  w0 <- 1 / before[p0$n_parents]
  t <- x$table
  name <- d$names[j]
  get <- function(sample) share_of(sample, w, s$chain)
  prior_of <- function(sample) { hit <- logical(prior$n); hit[sample] <- TRUE; sum(w0[hit]) / sum(w0) }
  # number of parents
  models <- do.call(rbind, lapply(seq_len(G), function(k) {
    q <- get(which(x$n_parents == k))
    data.frame(polyploid = name, n_parents = k, origin = if (k == 1L) "auto" else "allo", probability = q[1L], error = q[2L], prior = 1 / G)
  }))
  # species, or groups of species, that are closest to a parental lineage
  key <- species_text(t$diploids, d)
  key0 <- species_text(p0$table$diploids, d)
  parents <- do.call(rbind, lapply(split(seq_along(key), key), function(i) {
    q <- get(t$sample[i])
    size <- length(split_ids(t$diploids[i[1L]])[[1L]])
    data.frame(polyploid = name, closest_diploids = key[i[1L]], sampled = size == 1L, probability = q[1L], error = q[2L],
               prior = prior_of(p0$table$sample[key0 == key[i[1L]]]),
               sets = sum(w[t$sample[i]] * t$sets[i]) / sum(w[unique(t$sample[i])]),
               split = if (size == 1L) weighted_median(t$other[i], w[t$sample[i]]) else NA_real_)
  }))
  parents <- parents[order(-parents$probability, parents$closest_diploids), ]
  # at least one parent of which no close relative was sampled
  missing <- get(t$sample[grepl("+", t$diploids, fixed = TRUE)])
  # groups of related species
  ids <- split_ids(t$diploids)
  ids0 <- split_ids(p0$table$diploids)
  u <- unique(t$diploids); u0 <- unique(p0$table$diploids)
  inside <- function(tab, u, set) { ok <- vapply(split_ids(u), function(i) all(i %in% set), TRUE); ok[match(tab$diploids, u)] }
  groups <- do.call(rbind, lapply(clades, function(set) {
    q <- get(t$sample[inside(t, u, set)])
    data.frame(polyploid = name, group = paste(sort(d$names[set + 1L]), collapse = " + "), species = length(set), probability = q[1L], error = q[2L],
               prior = prior_of(p0$table$sample[inside(p0$table, u0, set)]))
  }))
  # one parent after the other: the smallest group that contains it
  found <- list()
  out <- logical(nrow(t))
  repeat {
    best <- NULL
    for (set in clades[order(lengths(clades))]) {
      i <- inside(t, u, set) & !out
      q <- get(t$sample[i])
      if (q[1L] >= 0.9 && (is.null(best) || (length(set) == length(best$set) && q[1L] > best$p))) best <- list(set = set, p = q[1L], i = inside(t, u, set))
      if (!is.null(best) && length(set) > length(best$set)) break
    }
    if (is.null(best)) break
    found[[length(found) + 1L]] <- best
    out <- out | best$i
  }
  where <- do.call(rbind, lapply(seq_along(found), function(k) {
    f <- found[[k]]
    data.frame(polyploid = name, parent = k, group = paste(sort(d$names[f$set + 1L]), collapse = " + "), species = length(f$set), probability = f$p)
  }))
  # whole combinations, with polyploids as parents
  comb <- combinations_of(t$sample, t$label, s$n)
  comb0 <- combinations_of(p0$table$sample, p0$table$label, prior$n)
  scenarios <- do.call(rbind, lapply(split(seq_len(s$n), comb$text), function(i) {
    q <- get(i)
    data.frame(polyploid = name, parents = comb$text[i[1L]], probability = q[1L], error = q[2L], prior = prior_of(which(comb0$text == comb$text[i[1L]])))
  }))
  scenarios <- scenarios[order(-scenarios$probability, scenarios$parents), ]
  scenarios$cumulative <- cumsum(scenarios$probability)
  scenarios$cross <- vapply(comb$parts[match(scenarios$parents, comb$text)], cross_text, "", ploidy = d$ploidy[j], d = d)
  # other polyploids
  a <- unique(t$any)
  who <- lapply(split_ids(a), function(i) { o <- unique(d$owner[i + 1L]); if (all(d$kind[o] == 1L)) o else integer() })
  others <- setdiff(which(d$kind == 1L), j)
  related <- do.call(rbind, lapply(others, function(q) {
    lower <- d$ploidy[q] < d$ploidy[j]
    sh <- get(t$sample[vapply(who, function(o) q %in% o, TRUE)[match(t$any, a)]])
    pa <- if (lower) get(t$sample[t$whole & t$near == q]) else c(NA, NA)
    data.frame(polyploid = name, other = d$names[q], ploidy = d$ploidy[q], parent = pa[1L], error = pa[2L],
               prior = if (lower) prior_of(p0$table$sample[p0$table$whole & p0$table$near == q]) else NA_real_, shares_lineage = sh[1L])
  }))
  list(models = models, parents = parents, groups = groups, where = where, scenarios = scenarios, related = related,
       missing = data.frame(polyploid = name, probability = missing[1L], error = missing[2L]), weight = w, label = t$label, table = t)
}

weighted_median <- function(x, w) {
  ok <- is.finite(x)
  if (!any(ok)) return(NA_real_)
  o <- order(x[ok])
  x <- x[ok][o]
  x[which(cumsum(w[ok][o]) >= sum(w[ok]) / 2)[1L]]
}

# The different parents of every sample as text
combinations_of <- function(sample, label, n) {
  k <- unique(data.frame(sample = sample, label = label, stringsAsFactors = FALSE))
  k <- k[order(k$sample, k$label, method = "radix"), ]
  parts <- unname(split(k$label, factor(k$sample, seq_len(n))))
  text <- vapply(parts, function(x) paste(ifelse(grepl(" + ", x, fixed = TRUE), paste0("(", x, ")"), x), collapse = " x "), "")
  list(text = text, parts = parts)
}

# How can a polyploid come from these parents?
cross_text <- function(parts, ploidy, d) {
  known <- match(parts, d$names)
  p <- ifelse(is.na(known), 2L, d$ploidy[known])
  if (length(p) == 1L) {
    return(if (p == ploidy) "the same ploidy" else if (2L * p == ploidy) paste0(p, "x doubled")
           else if (3L * p == 2L * ploidy) paste0(p, "x, one unreduced gamete") else paste0("several steps from ", p, "x"))
  }
  if (length(p) == 2L) {
    x <- paste0(max(p), "x crossed with ", min(p), "x")
    if (sum(p) == 2L * ploidy) return(x)
    if (sum(p) == ploidy) return(paste0(x, ", and doubling or unreduced gametes"))
    if (any(p + rev(p) / 2 == ploidy)) return(paste0(x, ", one unreduced gamete"))
    return(paste0("several steps from ", x))
  }
  paste0(length(p), " parents: at least one more polyploid in between")
}

# Clades of the tree of the diploids that are in more than half of the samples,
# and all single species. Species that were hybrids are missing in some samples.
backbone_clades <- function(s, d) {
  u <- table(s$backbone)
  w <- as.numeric(u) / sum(u)
  sets <- lapply(names(u), function(x) {
    if (!grepl("(", x, fixed = TRUE)) return(list())
    t <- ape::read.tree(text = paste0(x, ";"))
    lapply(ape::prop.part(t), function(i) sort(d$owner[as.integer(t$tip.label[i]) + 1L]) - 1L)
  })
  key <- unlist(lapply(sets, function(x) vapply(x, paste, "", collapse = "+")))
  p <- tapply(rep(w, lengths(sets)), key, sum)
  p <- p[p > 0.5]
  dip <- which(d$kind != 1L & !(d$root & seq_along(d$kind) == length(d$kind))) - 1L
  # (hybrids are in no clade, so the two largest groups could be missing)
  big <- vapply(list(setdiff(dip, d$outgroup - 1L), dip), paste, "", collapse = "+")
  c(as.list(dip), split_ids(unique(c(names(p)[grepl("+", names(p), fixed = TRUE)], big[grepl("+", big, fixed = TRUE)]))))
}

# A diploid that may be a hybrid: its probability, and the parents if it is one
hybrid_tables <- function(s, d, j) {
  t <- s$table[s$table$species == j, , drop = FALSE]
  one <- rep(1, s$n)
  two <- t[t$sample %in% which(tabulate(t$sample, s$n) == 2L), , drop = FALSE]
  q <- share_of(unique(two$sample), one, s$chain)
  out <- data.frame(species = d$names[j], hybrid = q[1L], error = q[2L], parents = "", probability = NA_real_, share = "", stringsAsFactors = FALSE)
  if (!nrow(two)) return(out)
  two$text <- species_text(two$diploids, d)
  two <- two[order(two$sample, two$text, method = "radix"), ]
  a <- two[c(TRUE, FALSE), ]
  b <- two[c(FALSE, TRUE), ]
  key <- paste0(a$text, "\r", b$text)
  best <- names(which.max(table(key)))
  i <- key == best
  out$parents <- paste0(a$text[i][1L], " x ", b$text[i][1L])
  out$probability <- sum(i) / s$n
  out$share <- sprintf("%.2f : %.2f", mean(a$amount[i]), mean(b$amount[i]))
  out
}

# For every allele of a polyploid: from which parent does it come?
joint_alleles <- function(s, d, ctx, results, pol) {
  sp <- unlist(lapply(d$loci, `[[`, 1L)) + 1L
  id <- unlist(d$alleles)
  k <- d$kind[sp] != 0L
  sp <- sp[k]
  id <- id[k]
  rbind_all(lapply(seq_along(pol), function(p) {
    r <- results[[p]]
    lab <- species_text(r$table$diploids, d)
    u <- unique(lab)
    m <- matrix(0L, s$n, max(r$table$source))
    m[cbind(r$table$sample, r$table$source)] <- match(lab, u)
    rows <- which(sp == pol[p])
    best <- lapply(rows, function(i) {
      w <- tapply(r$weight, factor(m[cbind(seq_len(s$n), s$origin[i, ])], seq_along(u)), sum, default = 0) / sum(r$weight)
      c(which.max(w), max(w))
    })
    row <- match(id[rows], ctx$tab$allele_id)
    x <- data.frame(polyploid = d$names[pol[p]], locus = ctx$tab$locus[row], accession = ctx$tab$accession[row], allele = ctx$tab$allele[row],
                    closest_diploids = u[vapply(best, `[`, 0, 1L)], probability = vapply(best, `[`, 0, 2L), stringsAsFactors = FALSE)
    x[order(match(x$locus, ctx$loci), x$accession, x$allele), ]
  }))
}

# One tree to show: the sampled tree whose clades are the most frequent ones.
# Lineages of a polyploid have no identity, so clades are compared by species.
summary_tree <- function(s, d, most = 400L) {
  pick <- unique(round(seq(1, s$n, length.out = min(most, s$n))))
  keys <- lapply(pick, function(i) {
    t <- ape::read.tree(text = s$tree[i])
    sp <- d$owner[as.integer(t$tip.label) + 1L]
    list(tree = t, key = vapply(ape::prop.part(t), function(x) paste(sort(unique(sp[x])), collapse = "+"), ""))
  })
  freq <- table(unlist(lapply(keys, function(x) unique(x$key)))) / length(pick)
  score <- vapply(keys, function(x) sum(log(freq[x$key])), 0)
  b <- which.max(score)
  t <- keys[[b]]$tree
  slot <- as.integer(t$tip.label) + 1L
  sp <- d$owner[slot]
  row <- s$table[s$table$sample == pick[b], ]
  amount <- row$amount[match(paste(sp, slot - d$slot[sp]), paste(row$species, row$source))]
  t$tip.label <- d$names[sp]
  for (j in which(d$kind != 0L)) {
    i <- which(sp == j)
    if (d$kind[j] == 2L && length(i) < 2L) next
    i <- i[order(-amount[i])]
    t$tip.label[i] <- paste0(d$names[j], "_", seq_along(i))
  }
  t$node.label <- sprintf("%.2f", as.numeric(freq[keys[[b]]$key]))
  names(amount) <- t$tip.label
  amount <- amount[!is.na(amount)]
  if (d$root) t <- ape::drop.tip(t, "(root)")
  attr(t, "genomes") <- amount
  t
}

joint_result <- function(run, d, ctx = NULL) {
  s <- joint_samples(run$chains)
  prior <- joint_samples(list(run$prior), 0.01)
  clades <- backbone_clades(s, d)
  pol <- which(d$kind == 1L)
  out <- lapply(pol, function(j) polyploid_tables(s, prior, d, j, clades))
  part <- function(x) { r <- do.call(rbind, lapply(out, `[[`, x)); rownames(r) <- NULL; r }
  models <- part("models")
  origin <- do.call(rbind, lapply(split(models, factor(models$polyploid, unique(models$polyploid))), function(m) {
    b <- which.max(m$probability)
    data.frame(polyploid = m$polyploid[1L], ploidy = d$ploidy[match(m$polyploid[1L], d$names)], auto = m$probability[1L],
               allo = sum(m$probability[-1L]), error = m$error[1L], n_parents = m$n_parents[b], n_probability = m$probability[b])
  }))
  origin$unsampled <- part("missing")$probability
  rownames(origin) <- NULL
  hyb <- which(d$kind == 2L)
  notes <- character()
  if (length(run$chains) > 1L) {
    big <- max(origin$error, part("parents")$error, na.rm = TRUE)
    if (big > 0.05) notes <- c(notes, sprintf("the chains do not agree well yet (standard error up to %.2f): use more `cycles`", big))
  } else notes <- "only one chain: nothing is known about the sampling error"
  res <- list(origin = origin, n_parents = models, parents = part("parents"), groups = part("groups"), where = part("where"),
              scenarios = part("scenarios"), polyploid_parents = part("related"),
              hybrids = if (length(hyb)) do.call(rbind, lapply(hyb, function(j) hybrid_tables(s, d, j))),
              alleles = if (!is.null(ctx)) joint_alleles(s, d, ctx, out, pol), tree = summary_tree(s, d), notes = notes,
              loglik = split(s$loglik, s$chain))
  rownames(res$hybrids) <- NULL
  if (!is.null(ctx)) res$model <- list(data = d, samples = thin_samples(s, 500L))
  res
}

# Fewer samples, without the origins of the alleles
thin_samples <- function(s, most) {
  pick <- unique(round(seq(1, s$n, length.out = min(most, s$n))))
  t <- s$table[s$table$sample %in% pick, ]
  t$sample <- match(t$sample, pick)
  list(table = t, n = length(pick), chain = s$chain[pick], tree = s$tree[pick])
}

# Gene trees of `n` new loci on the species tree of sample i. Every new locus has
# the same alleles as one of the real loci.
joint_simulate <- function(d, s, i, n) {
  tree <- ape::read.tree(text = s$tree[i])
  row <- s$table[s$table$sample == i, ]
  lapply(seq_len(n), function(l) {
    real <- d$loci[[sample.int(length(d$loci), 1L)]]
    sp <- real[[1L]] + 1L
    slot <- d$slot[sp]
    for (j in unique(sp[d$kind[sp] != 0L])) {
      w <- which(sp == j)
      q <- row[row$species == j, ]
      if (d$kind[j] == 2L) slot[w] <- slot[w] + q$source[sample.int(nrow(q), length(w), TRUE, q$amount)] - 1L
      else for (a in unique(real[[2L]][w])) {
        v <- w[real[[2L]][w] == a]
        places <- rep(q$source, q$amount * d$per[j])
        slot[v] <- slot[v] + places[sample.int(length(places), length(v))] - 1L
      }
    }
    tips <- as.integer(tree$tip.label)
    count <- stats::setNames(vapply(tips, function(k) sum(slot == k), 1L), tree$tip.label)
    t <- coal_tree(unclass(simulate_gene_trees(tree, 1L, count))[[1L]])
    number <- match(t$tips, paste0(slot, "_a", stats::ave(slot, slot, FUN = seq_along)))
    list(real[[1L]], real[[2L]], list(list(t$parent, number - 1L)), 1)
  })
}

#' How many loci are needed for a clear answer?
#'
#' Simulates new data sets with different numbers of loci, on species trees that
#' are probable according to your data, and analyses them in the same way. The result
#' shows how probable the truth would become. The simulated loci have the same
#' numbers of alleles per species as your loci.
#'
#' The simulated gene trees have no errors, so real data need somewhat more loci. The
#' trees come from the result `x`: if this result is uncertain, some of the simulated
#' polyploids are autopolyploids and others are allopolyploids.
#'
#' @param x A result of [parent_probabilities()].
#' @param loci Numbers of loci to try.
#' @param replicates Simulated data sets for each number of loci.
#' @param cycles Length of the chain for each data set.
#' @param cores Number of processor cores. This function repeats the analysis
#'   `length(loci) * replicates` times, so use as many as you have.
#' @param seed Random seed; the state of R's generator is not changed.
#' @return A data frame with one row per polyploid and number of loci: `type`, the mean
#'   probability of the true type (auto- or allopolyploid), and `type_right`, how
#'   often the more probable type was the true one; `parents` and `parents_right`,
#'   the same for the exact combination of parents.
#' @seealso [parent_probabilities()]
#' @examples
#' \donttest{
#' ex <- read_matlab_input(
#'   system.file("extdata", "example.txt", package = "PolyploidNet"),
#'   polyploids = c(T = 4L))
#' r <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 60, chains = 2)
#' loci_needed(r, loci = c(3, 10), replicates = 3, cycles = 60)
#' }
#' @export
loci_needed <- function(x, loci = c(5, 10, 20, 40), replicates = 10, cycles = 300, cores = 1L, seed = 1L) {
  if (!inherits(x, "parent_probabilities")) stop("`x` must be a result of parent_probabilities().", call. = FALSE)
  whole <- function(x, min, n = 1L) is.numeric(x) && length(x) >= 1L && length(x) <= n && all(is.finite(x) & x >= min & x %% 1 == 0)
  if (!whole(loci, 1, Inf)) stop("`loci` must be whole numbers of at least 1.", call. = FALSE)
  if (!whole(replicates, 1)) stop("`replicates` must be a whole number of at least 1.", call. = FALSE)
  if (!whole(cycles, 20)) stop("`cycles` must be a whole number of at least 20.", call. = FALSE)
  if (!whole(cores, 1)) stop("`cores` must be a whole number of at least 1.", call. = FALSE)
  local_seed(seed)
  d <- x$model$data
  s <- x$model$samples
  loci <- sort(unique(as.integer(loci)))
  pol <- which(d$kind == 1L)
  from <- sample.int(s$n, replicates, replace = replicates > s$n)
  jobs <- expand.grid(replicate = seq_len(replicates), loci = loci)
  seeds <- sample.int(.Machine$integer.max, nrow(jobs) + 1L)
  control <- joint_control(d, cycles, x$settings$hybrid_prior)
  prior <- joint_call(d, replace(control, c("prior_only", "cycles", "focal", "free"), c(1, 20000, 10, 20)))
  # (the longest first, so that no core has to wait at the end)
  order_ <- order(-jobs$loci)
  runs <- par_lapply(order_, function(k) {
    local_seed(seeds[k])
    y <- d
    y$loci <- joint_simulate(d, s, from[jobs$replicate[k]], jobs$loci[k])
    e <- joint_samples(list(joint_call(y, control)))
    p <- joint_samples(list(prior), 0.01)
    clades <- backbone_clades(e, d)
    do.call(rbind, lapply(pol, function(j) {
      r <- polyploid_tables(e, p, d, j, clades)
      true <- polyploid_draws(s, d, j)
      i <- from[jobs$replicate[k]]
      kind <- if (true$n_parents[i] == 1L) "auto" else "allo"
      # (a species without alleles at these loci cannot be found; that is part of the answer)
      comb <- combinations_of(true$table$sample, true$table$label, s$n)$text[i]
      type <- sum(r$models$probability[r$models$origin == kind])
      data.frame(polyploid = d$names[j], loci = jobs$loci[k], type = type, type_right = type > 0.5,
                 parents = sum(r$scenarios$probability[r$scenarios$parents == comb]), parents_right = r$scenarios$parents[1L] == comb)
    }))
  }, cores)
  all <- do.call(rbind, runs)
  out <- stats::aggregate(all[c("type", "type_right", "parents", "parents_right")], all[c("loci", "polyploid")], mean)
  out <- out[order(match(out$polyploid, d$names), out$loci), c("polyploid", "loci", "type", "type_right", "parents", "parents_right")]
  rownames(out) <- NULL
  out
}

# How much does the result depend on a single locus?
joint_leave_out <- function(d, control, chains, cores, all) {
  n <- length(d$loci)
  if (n < 2L) stop("`leave_out = TRUE` needs at least two loci.", call. = FALSE)
  jobs <- expand.grid(chain = seq_len(chains), locus = seq_len(n))
  seeds <- sample.int(.Machine$integer.max, nrow(jobs) + 1L)
  runs <- par_lapply(seq_len(nrow(jobs)), function(i) {
    local_seed(seeds[i])
    x <- d
    x$loci <- d$loci[-jobs$locus[i]]
    joint_call(x, replace(control, "shake", as.numeric(jobs$chain[i] > 1L)))
  }, cores)
  local_seed(seeds[nrow(jobs) + 1L])
  prior <- joint_call(d, replace(control, c("prior_only", "cycles", "focal", "free"), c(1, 20000, 10, 20)))
  each <- lapply(seq_len(n), function(l) joint_result(list(chains = runs[jobs$locus == l], prior = prior), d))
  value <- function(tab, what, name, key) { i <- tab$polyploid == name & tab[[what]] == key; if (any(i)) tab$probability[i] else 0 }
  row <- function(name, result, p, q) {
    data.frame(polyploid = name, result = result, probability = p, lowest = min(q), without = which.min(q), highest = max(q), stringsAsFactors = FALSE)
  }
  do.call(rbind, lapply(seq_len(nrow(all$origin)), function(i) {
    o <- all$origin[i, ]
    allo <- o$allo >= o$auto
    a <- row(o$polyploid, if (allo) "allopolyploid" else "autopolyploid", max(o$allo, o$auto),
             vapply(each, function(e) e$origin[[if (allo) "allo" else "auto"]][i], 0))
    g <- all$where[all$where$polyploid == o$polyploid, ]
    p <- all$parents[all$parents$polyploid == o$polyploid & all$parents$probability >= 0.1, ]
    key <- unique(c(g$group, p$closest_diploids))
    b <- lapply(key, function(k) row(o$polyploid, paste0("a parent near ", k), value(all$groups, "group", o$polyploid, k),
                                     vapply(each, function(e) value(e$groups, "group", o$polyploid, k), 0)))
    do.call(rbind, c(list(a), b))
  }))
}

#' @export
print.parent_probabilities <- function(x, ...) {
  pr <- function(p) ifelse(p > 0.995, ">0.99", ifelse(p < 0.005, "<0.01", sprintf("%.2f", p)))
  cat("Probable parents of polyploids (all species in one tree, multispecies coalescent)\n")
  cat(length(x$settings$loci), " loci, ", x$settings$chains, " chains of ", x$settings$cycles, " cycles\n", sep = "")
  for (i in seq_len(nrow(x$origin))) {
    o <- x$origin[i, ]
    p <- o$polyploid
    of <- function(tab) tab[tab$polyploid == p, , drop = FALSE]
    cat("\n", p, " (", o$ploidy, "x): allopolyploid ", pr(o$allo), ", autopolyploid ", pr(o$auto), "\n", sep = "")
    w <- of(x$where)
    for (k in seq_len(NROW(w))) {
      cat("  parent ", k, ": ", if (w$species[k] > 1L) "one of, or a relative of, " else "near ", trunc_line(w$group[k], 70L), "  ", pr(w$probability[k]), "\n", sep = "")
    }
    s <- utils::head(of(x$parents), 5L)
    s <- s[s$probability >= 0.05, , drop = FALSE]
    cat("  closest to a parental genome:\n")
    cat(sprintf("    %-5s %s%s\n", pr(s$probability), trunc_line(s$closest_diploids, 70L),
                ifelse(s$sampled, "", "  (their ancestor, or a relative that was not sampled)")), sep = "")
    r <- x$polyploid_parents
    r <- if (is.null(r)) r else of(r)
    r <- r[!is.na(r$parent) & r$parent >= 0.05, , drop = FALSE]
    if (NROW(r)) {
      r <- r[order(-r$parent), ]
      cat("  polyploids as a parent:\n")
      cat(sprintf("    %-5s %s (%dx)\n", pr(r$parent), r$other, r$ploidy), sep = "")
    }
    b <- utils::head(of(x$scenarios), 3L)
    cat("  most probable combinations:\n")
    cat(sprintf("    %-5s %s\n", pr(b$probability), trunc_line(b$parents, 90L)), sep = "")
    if (!is.null(x$leave_out)) {
      l <- of(x$leave_out)[1L, ]
      cat(sprintf("  without any one of the loci: %s from %s to %s (lowest without %s)\n", l$result, pr(l$lowest), pr(l$highest), l$without))
    }
  }
  if (!is.null(x$hybrids)) {
    cat("\nDiploids that may be hybrids:\n")
    h <- x$hybrids[order(-x$hybrids$hybrid), ]
    cat(sprintf("  %-5s %s%s\n", pr(h$hybrid), h$species, ifelse(h$hybrid >= 0.1, paste0(": ", h$parents, " (shares ", h$share, ")"), "")), sep = "")
  }
  if (length(x$notes)) cat("\n", paste0("Note: ", utils::head(x$notes, 5L), "\n"),
                           if (length(x$notes) > 5L) paste0("... and ", length(x$notes) - 5L, " more notes ($notes)\n"), sep = "")
  invisible(x)
}

#' Plot the probabilities of the parents
#'
#' @param x A result of [parent_probabilities()].
#' @param what `"parents"`: bars with the probability that a parental lineage is closest to
#'   a species. Pale bars stand for the ancestor of several species, or a relative
#'   that was not sampled. `"tree"`: the tree that represents the
#'   sampled trees, with the frequencies of its clades.
#' @param polyploid Name of one polyploid (default: all; only for `"parents"`).
#' @param ... Passed on to [graphics::plot()] or [ape::plot.phylo()].
#' @return `x`, invisibly.
#' @examples
#' ex <- read_matlab_input(
#'   system.file("extdata", "example.txt", package = "PolyploidNet"),
#'   polyploids = c(T = 4L))
#' r <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 60, chains = 2)
#' plot(r)
#' plot(r, "tree")
#' @export
plot.parent_probabilities <- function(x, what = c("parents", "tree"), polyploid = NULL, ...) {
  what <- match.arg(what)
  args <- list(...)
  draw <- function(f, first, def) do.call(f, c(first, args, def[setdiff(names(def), names(args))]))
  names_ <- x$origin$polyploid
  if (!is.null(polyploid) && (length(polyploid) != 1L || !polyploid %in% names_)) {
    stop("`polyploid` must be one of: ", paste(names_, collapse = ", "), call. = FALSE)
  }
  pal <- stats::setNames(grDevices::hcl.colors(max(2L, length(names_)), "Dark 3")[seq_along(names_)], names_)
  if (what == "tree") {
    tr <- x$tree
    own <- names_[match(sub("_[0-9]+$", "", tr$tip.label), names_)]
    own[tr$tip.label %in% setdiff(tr$tip.label, names(attr(tr, "genomes")))] <- NA
    col <- ifelse(is.na(own), "black", pal[own])
    draw(ape::plot.phylo, list(tr), list(tip.color = col, use.edge.length = FALSE, show.node.label = TRUE, cex = 0.9))
    return(invisible(x))
  }
  p <- x$parents[x$parents$probability >= 0.02, , drop = FALSE]
  if (!is.null(polyploid)) p <- p[p$polyploid == polyploid, , drop = FALSE]
  p <- p[order(match(p$polyploid, names_), -p$probability), ]
  p <- p[rev(seq_len(nrow(p))), ]
  y <- seq_len(nrow(p)) + 1.6 * (match(p$polyploid, names_) - 1L) * -1
  y <- y - min(y) + 1
  lab <- trunc_line(p$closest_diploids, 34L)
  old <- graphics::par(mar = c(4.2, 0.62 * max(nchar(lab)) + 1, 2, 3.5))
  on.exit(graphics::par(old), add = TRUE)
  draw(graphics::plot, list(NA, xlim = c(0, 1), ylim = c(0.4, max(y) + 1.4)),
       list(xlab = "probability that a parent is closest to", ylab = "", axes = FALSE, main = "", xaxs = "i"))
  graphics::abline(v = c(0.25, 0.5, 0.75, 1), col = "grey88")
  graphics::axis(1, c(0, 0.25, 0.5, 0.75, 1), col = NA, col.ticks = "grey60")
  graphics::rect(0, y - 0.36, p$probability, y + 0.36, col = ifelse(p$sampled, pal[p$polyploid], grDevices::adjustcolor(pal[p$polyploid], 0.4)), border = NA)
  graphics::text(-0.015, y, lab, adj = 1, xpd = NA, cex = 0.85)
  graphics::text(p$probability + 0.015, y, sprintf("%.2f", p$probability), adj = 0, xpd = NA, cex = 0.8, col = "grey30")
  for (n in unique(p$polyploid)) {
    o <- x$origin[x$origin$polyploid == n, ]
    graphics::text(0, max(y[p$polyploid == n]) + 0.85, sprintf("%s (%dx): allopolyploid %.2f", n, o$ploidy, o$allo), adj = 0, xpd = NA, font = 2, col = pal[[n]])
  }
  invisible(x)
}
