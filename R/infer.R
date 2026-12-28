# Number of parents, their contributions and the origin of every allele, by
# maximum likelihood under the multispecies coalescent (src/coal.h).

#' Infer the parents of polyploids from gene trees
#'
#' Finds out from how many different parents the genomes of a polyploid come
#' (one: autopolyploid; two or more: allopolyploid), which diploids are closest
#' to them, how many chromosome sets each of them contributed, and from which
#' parent every allele comes. In simulations this is much more reliable than
#' [compare_subgenomes()], above all if the parents are close relatives, if there
#' is only one sequence per genome, or for high ploidies (tested up to 22x).
#'
#' @section How it works:
#' Gene trees differ from the species tree by chance, because lineages do not
#' always coalesce in the species in which they meet (incomplete lineage
#' sorting). The multispecies coalescent describes how often this happens. The
#' function calculates how probable all gene trees are if the genomes of the
#' polyploid come from one parent, from two, and so on. For each number of
#' parents it looks for the best species tree, branch lengths, positions of the
#' parental lineages in the tree and numbers of genomes from each of them. The
#' probability of a gene tree is summed over *all* ways in which the alleles can
#' be distributed over the parental lineages, so nothing depends on a single
#' "best" assignment.
#'
#' Extra lineages ([assign_homoeologs()]) only count how much a gene tree
#' disagrees with the species tree. The likelihood also uses where and how often
#' it does so, which is why it can tell close parents apart.
#'
#' Parents are *different* if their closest diploids are different: the diploids
#' in the smallest clade that contains the parental lineage and any diploid.
#' Genomes that come from the same parent but separated long ago (an old
#' autopolyploid, or a cross between populations) may form two or more lineages in
#' the tree; they count as one parent.
#'
#' @section How sure is the result?:
#' The column `support` of `models` compares the numbers of parents: 1 means that
#' all others are much less probable, 0.5 that two of them explain the gene trees
#' equally well. It is the share of `exp(score)` of each model. The best model is
#' the result, but look at `support`. In simulations with 5 or 10 loci and possible
#' parents that are sister species, 11% of the autopolyploids looked like
#' allopolyploids, mostly with low support; of hexaploids with missing alleles it
#' was up to a third. Of the results with a support above 0.8, 99% were right.
#'
#' The number of parents can be clear although it is not clear *who* they are, e.g.
#' which of two sister species is closest to a parental genome. The column
#' `support` of `parents` shows this. It compares the best tree in which these
#' diploids are the closest to a parental genome with the best tree in which they are
#' not (both with any number of parents up to `max_parents`). The trees are found step by step, not by trying all of them, so a support
#' value can be a little too high if a better alternative was missed (usually by less
#' than 0.01); `thorough = TRUE` looks further.
#'
#' `bootstrap` tests the number of parents with data that are simulated under the
#' model with one parent less, for the same loci and numbers of alleles. The p-value is the
#' share of simulated data sets in which one more parent improves the score as
#' much as in the real data. This is slow, because the whole analysis is repeated
#' for each of them. The simulated gene trees have no errors; if yours have (short
#' sequences), the p-values are too small.
#'
#' Neither can find a parent that has no living close relative in the data set.
#' Such a parent appears at the place in the tree where its lineage branched off.
#' Genes that moved between species after the polyploid formed (introgression)
#' can look like a further parent.
#'
#' @section Gene trees:
#' The gene trees must be rooted (see [root_gene_trees()]). Only their shape is
#' used, not their branch lengths. Unsupported branches do harm, because the
#' method takes every branch for real: zero-length branches are therefore
#' collapsed first (`min_length`). Collapsing all weak branches with
#' [collapse_branches()] is safe too. Polytomies are treated as what they are:
#' the probability is summed over all ways to resolve them.
#'
#' With several trees per locus ([tree_sets()]), the majority-rule consensus of each
#' locus is used (`sets = "consensus"`, see [consensus_gene_trees()]). With
#' `sets = "average"`, the probability of a locus is the mean over its trees. This
#' needs many trees per locus: if the sequences are short, almost every tree of a
#' sample is different, a few of them say little about the others, and the result
#' can be wrong with high support. The time grows with the number of different
#' trees.
#'
#' @section Sequences per genome:
#' A tetraploid can have two different sequences because it has two genomes, or
#' because it is heterozygous in one of them. If no accession of a polyploid has
#' more sequences at a locus than genomes (ploidy / 2), the function takes every
#' sequence for a different genome (`sequences = 1`), which gives the clearest
#' answer. If a homoeolog may have been lost or missed at several loci, use
#' `sequences = 2`: this finds more of the allopolyploids, but also takes more
#' autopolyploids for allopolyploids. If any locus has more sequences than genomes, two per
#' genome are allowed at all loci. In polyploids with an odd ploidy
#' the chromosome sets are treated one by one. Pooled accessions
#' (`pool_accessions = TRUE`) share the parents, but every accession has its own copy
#' of each genome.
#'
#' @section High ploidies:
#' All alleles of a locus are analysed together, up to `max_alleles`. More than
#' that (several accessions, or two sequences per genome at 14x and above) are
#' divided at random into parts, which are analysed as separate gene trees and
#' share the weight of the locus. A 12x with one sequence per genome takes about
#' 20 seconds, a 22x about 13 minutes. Many diploid species (2.5 minutes for a
#' tetraploid with 25 of them and ten loci) and gene trees with many polytomies take
#' longer.
#'
#' @param trees,alleles,outgroup As in [assign_homoeologs()]: rooted gene trees,
#'   the allele table, and the outgroup species. Each polyploid is analysed with
#'   all diploids, but without the other polyploids.
#' @param polyploids Names of the polyploids to analyse (default: all).
#' @param max_parents Largest number of different parents to try. One more is only
#'   tried if the last one made the result better or not much worse.
#' @param sequences Sequences per genome that an accession can have at a locus: 1,
#'   2, or `NULL` (default) to decide by the data; see below.
#' @param pool_accessions Analyse all accessions of a polyploid species together?
#'   By default each accession is analysed on its own. Can also be the names of the species whose
#'   accessions are pooled. Accessions with different ploidies are never pooled.
#' @param sets What to do with several gene trees per locus: use their consensus,
#'   or the average probability of all of them; see below.
#' @param min_length Internal branches of the gene trees that are not longer than
#'   this are collapsed; `NULL` keeps them.
#' @param bootstrap Number of simulated data sets for the test of every further
#'   parent, e.g. 100. 0: no test.
#' @param thorough Search more thoroughly (2 to 5 times slower).
#' @param max_alleles Alleles of a polyploid that are analysed together at a locus.
#' @param cores Number of processor cores.
#' @param seed Random seed; the state of R's generator is not changed.
#' @return An object of class `parent_inference`, a list with
#'   * `parents`: one row per polyploid and parent of the best model:
#'     `closest_diploids`, `sets` (chromosome sets from this parent), `support` for
#'     this parent, and `lineages` (names of its tips in the tree);
#'   * `models`: one row per polyploid and number of parents: `score`
#'     (log-likelihood minus a small penalty for long branches), `support`,
#'     `best`, `parents` (as text) and, with `bootstrap`, `p_value` (are more
#'     parents needed than in the row before?);
#'   * `alleles`: for every allele of a polyploid the most probable `parent`, its
#'     `probability`, and the most probable `lineage`;
#'   * `trees`: the best tree for every polyploid, a `phylo` with branch lengths in
#'     coalescent units (`NA`: the data say nothing about this branch). Each
#'     parental lineage is one tip, `<name>_1`, `<name>_2`, ...;
#'   * `all_trees`: the same for every number of parents;
#'   * `notes` and `settings`.
#' @seealso [compare_subgenomes()] for the same question with extra lineages;
#'   [polyploid_origins()] and [mul_to_network()], which accept the trees.
#' @references Wu Y (2012) Coalescent-based species tree inference from gene tree
#'   topologies under incomplete lineage sorting by maximum likelihood.
#'   *Evolution* 66: 763-775. \doi{10.1111/j.1558-5646.2011.01476.x}
#' @examples
#' ex <- read_matlab_input(
#'   system.file("extdata", "example.txt", package = "PolyploidNet"),
#'   polyploids = c(T = 4L))
#' r <- infer_parents(ex$trees, ex$alleles, outgroup = "O")
#' r
#' head(r$alleles)
#' plot(r)
#' @export
infer_parents <- function(trees, alleles, outgroup, polyploids = NULL, max_parents = 6, sequences = NULL,
                          pool_accessions = FALSE, sets = c("consensus", "average"), min_length = 1e-5, bootstrap = 0, thorough = FALSE,
                          max_alleles = 12, cores = 1L, seed = 1L) {
  sets <- match.arg(sets)
  whole <- function(x, min) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= min && x %% 1 == 0
  flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!whole(max_parents, 1)) stop("`max_parents` must be a whole number of at least 1.", call. = FALSE)
  if (!is.null(sequences) && !(whole(sequences, 1) && sequences <= 2)) stop("`sequences` must be 1, 2 or NULL.", call. = FALSE)
  if (!whole(bootstrap, 0)) stop("`bootstrap` must be 0 or a whole number, e.g. 100.", call. = FALSE)
  if (!whole(max_alleles, 2) || max_alleles > 20) stop("`max_alleles` must be a whole number from 2 to 20.", call. = FALSE)
  if (!flag(thorough)) stop("`thorough` must be TRUE or FALSE.", call. = FALSE)
  opt <- run_options(list(pool_accessions = pool_accessions, cores = cores))
  validate_options(outgroup, opt)
  local_seed(seed)

  pre <- coal_prepare(trees, alleles, outgroup, opt, sets, min_length)
  ctx <- pre$ctx
  notes <- pre$notes
  all_names <- vapply(ctx$plans, `[[`, "", "name")
  if (is.null(polyploids)) polyploids <- all_names
  bad <- setdiff(polyploids, all_names)
  if (length(bad)) stop("Not a polyploid of the allele table: ", paste(bad, collapse = ", "), call. = FALSE)
  polyploids <- unique(polyploids)
  if (!length(polyploids)) stop("There is no polyploid to analyse.", call. = FALSE)

  dat <- lapply(polyploids, function(p) coal_data(ctx, ctx$plans[[match(p, all_names)]], sequences, max_alleles, sets == "consensus"))
  control <- function(d) coal_control(d, thorough)
  one <- function(d) too_large(d$name, coal_analysis(d, control(d), max_parents))
  fits <- par_lapply(dat, one, cores)
  tests <- lapply(seq_along(dat), function(i) {
    if (!bootstrap) return(NULL)
    coal_bootstrap(dat[[i]], fits[[i]], control(dat[[i]]), bootstrap, cores)
  })
  out <- lapply(seq_along(dat), function(i) too_large(dat[[i]]$name, coal_result(dat[[i]], fits[[i]], control(dat[[i]]), tests[[i]], ctx)))
  part <- function(x) rbind_all(lapply(out, `[[`, x))
  structure(list(parents = part("parents"), models = part("models"), alleles = part("alleles"),
                 trees = structure(lapply(out, `[[`, "tree"), names = polyploids, class = "multiPhylo"),
                 all_trees = stats::setNames(lapply(out, `[[`, "all_trees"), polyploids),
                 notes = c(notes, unlist(lapply(dat, `[[`, "notes"))),
                 settings = list(outgroup = outgroup, max_parents = max_parents, sets = sets, bootstrap = bootstrap, thorough = thorough,
                                 sequences = stats::setNames(vapply(dat, `[[`, 1, "sequences"), polyploids),
                                 ploidy = stats::setNames(vapply(dat, `[[`, 1L, "ploidy"), polyploids), call = match.call())),
            class = "parent_inference")
}

# Gene trees and alleles as the likelihood methods need them: zero-length
# branches collapsed, internal names (prepare_input()), and notes for the user.
coal_prepare <- function(trees, alleles, outgroup, opt, sets, min_length) {
  trees <- as_tree_sets(trees)
  notes <- character()
  if (!is.null(min_length)) {
    has <- vapply(unclass(trees), function(s) all(vapply(s, function(t) !is.null(t$edge.length), TRUE)), TRUE)
    if (any(has)) {
      cut <- collapse_branches(trees[has], length = min_length)
      trees[has] <- cut
      n <- sum(attr(cut, "collapsed")$collapsed)
      if (n) notes <- c(notes, paste0(n, " internal branches of the gene trees with (almost) zero length were collapsed"))
    }
  }
  warn_gene_trees(structure(lapply(unclass(trees), lapply, function(t) { t$edge.length <- NULL; t }), class = "tree_sets"),
                  "rooted", unrooted_ok = FALSE)
  several <- sum(lengths(unclass(trees)) > 1L)
  if (sets == "consensus" && several) {
    notes <- c(notes, paste0("the majority-rule consensus of the trees of each locus was used (loci with several trees: ", several, ")"))
  }
  ctx <- prepare_input(trees, alleles, outgroup, opt)
  if (!all(is.na(ctx$tab$known))) {
    notes <- c(notes, "the column `subgenome` of the allele table was not used (assign_homoeologs() uses it)")
  }
  list(ctx = ctx, notes = notes)
}

# Errors of the engine about the size of the data, in the user's terms.
too_large <- function(name, expr) {
  tryCatch(expr, error = function(e) {
    if (!grepl("too many states|gene tree is too large|too many alleles of", conditionMessage(e))) stop(e)
    stop(name, ": the gene trees are too large for an exact calculation. Use a smaller `max_alleles`, fewer alleles ",
         "per diploid species, or only the diploids that may be parents.", call. = FALSE)
  })
}

# Everything the engine needs for one polyploid: gene trees without the other
# polyploids, as parent vectors (leaves first), with equal topologies counted once.
coal_data <- function(ctx, pl, sequences, max_alleles, consensus) {
  tab <- ctx$tab
  dip_id <- unique(tab$species_id[tab$ploidy == 2L])
  mine <- tab$allele_id[tab$species_id == pl$sid]
  other <- tab$allele_id[tab$ploidy > 2L & tab$species_id != pl$sid]
  even <- pl$ploidy %% 2L == 0L
  genomes <- if (even) pl$ploidy %/% 2L else pl$ploidy
  count <- vapply(pl$groups, function(g) length(g$alleles), 1L)
  notes <- character()
  if (is.null(sequences)) sequences <- if (even && any(count > genomes)) 2 else 1
  if (any(count > genomes * sequences)) {
    stop(pl$name, " (", pl$ploidy, "x) has ", max(count), " alleles at a locus, more than ", genomes, " genomes with ",
         sequences, " sequence", if (sequences > 1) "s", " each.", call. = FALSE)
  }
  species <- match(tab$species_id, dip_id)                      # NA: polyploid
  names(species) <- tab$allele_id
  # names of the parental lineages in the trees
  taken <- intersect(paste0(pl$name, "_", seq_len(genomes)), id_to_label(dip_id, ctx$ids))
  if (length(taken)) {
    stop("The species ", taken[1L], " has a name that is needed for a parental lineage of ", pl$name,
         ". Please give one of them another name.", call. = FALSE)
  }
  # every accession of a pooled polyploid has its own copies: -1, -2, ...
  acc <- unique(tab$accession[tab$species_id == pl$sid])
  code <- ifelse(is.na(species), -match(tab$accession, acc), species - 1L)
  names(code) <- tab$allele_id
  parent <- group <- names_ <- list()
  locus <- weight <- locus_weight <- NULL
  used <- integer()
  id <- 0L
  for (i in seq_along(ctx$sets_by_locus)) {
    set <- unclass(ctx$sets_by_locus[[i]])
    here <- intersect(set[[1L]]$tip.label, mine)
    if (length(setdiff(set[[1L]]$tip.label, other)) < 3L) {
      if (length(here)) notes <- c(notes, paste0(pl$name, ": locus ", ctx$loci[i], " was not used, because it has fewer than 3 alleles without the other polyploids"))
      next
    }
    # more alleles than can be analysed together: random parts
    n_parts <- max(1L, ceiling(length(here) / max_alleles))
    part <- if (n_parts > 1L) split(sample(here), rep_len(seq_len(n_parts), length(here))) else list(here)
    # a single allele without diploids says nothing
    part <- part[lengths(part) + length(setdiff(set[[1L]]$tip.label, c(other, here))) > 1L]
    for (a in part) {
      id <- id + 1L
      trees <- lapply(set, function(t) {
        x <- drop_tips(t, c(other, setdiff(here, a)))
        if (ape::is.rooted(t) && !ape::is.rooted(x)) x$root.edge <- 0     # still rooted, with a polytomy at the root
        x
      })
      if (consensus) trees <- unclass(consensus_gene_trees(structure(list(trees), class = "tree_sets")))
      trees <- lapply(trees, coal_tree)
      key <- vapply(trees, function(t) topology_key(t, species), "")
      first <- !duplicated(key)
      w <- as.numeric(table(factor(key, key[first]))) / length(key)
      for (t in trees[first]) {
        parent[[length(parent) + 1L]] <- t$parent
        group[[length(group) + 1L]] <- code[t$tips]
        names_[[length(names_) + 1L]] <- t$tips
      }
      locus <- c(locus, rep(id, sum(first)))
      weight <- c(weight, w)
      locus_weight <- c(locus_weight, rep(1 / n_parts, sum(first)))
      used[id] <- i
    }
    if (n_parts > 1L) notes <- c(notes, paste0(pl$name, ": the ", length(here), " alleles at locus ", ctx$loci[i], " were analysed in ", n_parts, " parts"))
  }
  if (!any(vapply(group, function(g) any(g < 0L), TRUE))) {
    stop(pl$name, " has no alleles in a gene tree with at least 3 tips.", call. = FALSE)
  }
  list(name = pl$name, sid = pl$sid, ploidy = pl$ploidy, genomes = genomes, sets = if (even) 2L else 1L,
       sequences = sequences, accessions = length(acc), diploids = id_to_label(dip_id, ctx$ids),
       outgroup = match(unique(tab$species_id[tab$species %in% ctx$outgroup & tab$ploidy == 2L]), dip_id),
       trees = list(parent, lapply(group, as.integer), as.integer(locus - 1L), as.numeric(weight), as.numeric(locus_weight)),
       tips = names_, locus = used, notes = notes,
       start = coal_start(ctx, pl, dip_id))
}

drop_tips <- function(tr, tips) {
  tips <- intersect(tips, tr$tip.label)
  if (length(tips)) ape::drop.tip(tr, tips) else tr
}

# Parent of every node (0-based, leaves first, -1 for the root)
coal_tree <- function(tr) {
  if (any(tabulate(tr$edge[, 1L])[-seq_along(tr$tip.label)] == 1L)) tr <- ape::collapse.singles(tr, root.edge = TRUE)
  p <- integer(length(tr$tip.label) + tr$Nnode)
  p[tr$edge[, 2L]] <- tr$edge[, 1L]
  list(parent = p - 1L, tips = tr$tip.label)
}

# Equal for trees that differ only by the alleles of a diploid species or by the
# order of their branches
topology_key <- function(t, species) {
  n <- length(t$tips)
  lab <- ifelse(is.na(species[t$tips]), t$tips, as.character(species[t$tips]))
  kids <- split(seq_along(t$parent), t$parent + 1L)
  go <- function(v) if (v <= n) lab[v] else paste0("(", paste(sort(vapply(kids[[as.character(v)]], go, ""), method = "radix"), collapse = ","), ")")
  go(which(t$parent < 0L))
}

# First tree of the diploids: the one with the fewest extra lineages. The
# likelihood search improves it.
coal_start <- function(ctx, pl, dip_id) {
  tab <- ctx$tab
  sp <- match(tab$species_id, dip_id)
  og <- match(unique(tab$species_id[tab$species %in% ctx$outgroup & tab$ploidy == 2L]), dip_id)
  if (length(dip_id) < 2L) stop("At least two diploid species are needed, one of them the outgroup.", call. = FALSE)
  nt <- lengths(ctx$sets_by_locus)
  locus <- rep(seq_along(nt), nt)
  trees <- unlist(lapply(ctx$sets_by_locus, unclass), recursive = FALSE, use.names = FALSE)
  enc <- encode_trees(trees, tab$allele_id, weights = (1 / nt)[locus], locus = locus)
  tr <- engine_mdc(enc, sp, dip_id, og, FALSE, engine_control(12L, restarts = 20L), 1L)$tree
  if (length(og) < length(dip_id) && !ape::is.rooted(tr)) tr <- ape::root(tr, dip_id[og], resolve.root = TRUE)
  tr <- ape::multi2di(tr, random = FALSE)
  tr$edge.length <- rep(1, nrow(tr$edge))
  phylo_to_coal(tr, dip_id)
}

# phylo -> list(left, right, tip, length, genomes) in postorder (0-based)
phylo_to_coal <- function(tr, tips) {
  tr <- ape::reorder.phylo(tr, "postorder")
  n <- length(tr$tip.label)
  o <- c(tr$edge[, 2L], n + 1L)
  id <- match(seq_len(n + tr$Nnode), o)
  left <- right <- rep(-1L, length(o))
  for (v in which(o > n)) {
    k <- id[tr$edge[tr$edge[, 1L] == o[v], 2L]]
    left[v] <- k[1L] - 1L; right[v] <- k[2L] - 1L
  }
  tip <- rep(-1L, length(o))
  tip[o <= n] <- match(tr$tip.label[o[o <= n]], tips) - 1L
  list(left = left, right = right, tip = tip, length = c(tr$edge.length, 0), genomes = integer())
}

# Settings of the engine, see read_control() in src/coal_search.cpp. Several
# outgroups can change places; a single one stays at the root.
coal_control <- function(d, thorough = FALSE) {
  og <- if (length(d$outgroup) == 1L) d$outgroup - 1L else -1L
  c(eps = 1e-4, ref = -1, prior = 0.05, longest = 8, per = d$sequences, outgroup = og,
    top = if (thorough) 30 else 8, keep = if (thorough) 8 else 3, move = 1, max_states = 2e6)
}

COAL_STOP <- -1     # a parent more is tried if the last one was at most this much worse

coal_analysis <- function(d, control, max_parents) {
  no <- function(tr) {                                          # without the polyploid
    for (i in seq_along(tr[[1L]])) {
      x <- drop_leaves(tr[[1L]][[i]], tr[[2L]][[i]], tr[[2L]][[i]] < 0L)
      tr[[1L]][[i]] <- x$parent; tr[[2L]][[i]] <- x$group
    }
    ok <- lengths(tr[[2L]]) > 1L
    lapply(tr, `[`, ok)
  }
  s <- call_engine(C_coal_search, no(d$trees), length(d$diploids), d$start, 1L, 0L, 0, control)[[1L]]
  call_engine(C_coal_search, d$trees, length(d$diploids), s[c("left", "right", "tip", "length", "genomes")],
              as.integer(d$genomes), as.integer(min(max_parents, d$genomes)), COAL_STOP, control)
}

# Removes leaves from a tree given by its parent vector.
drop_leaves <- function(parent, group, drop) {
  n <- length(group)
  alive <- c(!drop, rep(TRUE, length(parent) - n))
  repeat {
    kids <- tabulate(parent[alive & parent >= 0L] + 1L, length(parent))
    gone <- alive & seq_along(parent) > n & kids == 0L
    if (!any(gone)) break
    alive[gone] <- FALSE
  }
  single <- alive & seq_along(parent) > n & kids == 1L
  up <- parent
  repeat {                                                      # skip nodes with one branch
    w <- which(up >= 0L)
    w <- w[single[up[w] + 1L]]
    if (!length(w)) break
    up[w] <- up[up[w] + 1L]
  }
  keep <- alive & !single
  id <- cumsum(keep) - 1L
  p <- up[keep]
  p[p >= 0L] <- id[p[p >= 0L] + 1L]
  list(parent = as.integer(p), group = group[!drop])
}

# p-value of every further parent: how often does it improve the score as much
# if it is not there?
coal_bootstrap <- function(d, fits, control, n, cores) {
  score <- vapply(fits, `[[`, 0, "score")
  tr <- d$trees
  nd <- length(d$diploids)
  first <- !duplicated(tr[[3L]])
  design <- do.call(rbind, lapply(which(first), function(i) {
    g <- tr[[2L]][[i]]
    c(tabulate(g[g >= 0L] + 1L, nd), tabulate(-g[g < 0L], d$accessions), length(tr[[1L]][[i]]) - length(g))
  }))
  storage.mode(design) <- "integer"
  steps <- seq_len(length(score) - 1L)
  # tests up to the best model, and whether it needs one more
  steps <- steps[steps <= which.max(score)]
  p <- rep(NA_real_, length(score))
  seeds <- matrix(sample.int(.Machine$integer.max, n * length(steps)), n)
  for (k in steps) {
    f <- fits[[k]]
    null <- f[c("left", "right", "tip", "length", "genomes")]
    gain <- unlist(par_lapply(seq_len(n), function(j) {
      local_seed(seeds[j, k])
      s <- .Call(C_coal_simulate, null, nd, as.integer(d$sequences), design)
      x <- d
      x$trees <- list(s$parent, s$group, seq_along(s$parent) - 1L, rep(1, length(s$parent)), tr[[5L]][first])
      z <- vapply(coal_analysis(x, control, k + 1L), `[[`, 0, "score")
      if (length(z) > k) z[k + 1L] - max(z[seq_len(k)]) else -Inf
    }, cores))
    p[k + 1L] <- (1 + sum(gain >= score[k + 1L] - max(score[seq_len(k)]))) / (n + 1)
  }
  p
}

# ---- from the numbers of the engine to tables and trees ----

coal_result <- function(d, fits, control, p_value, ctx) {
  score <- vapply(fits, `[[`, 0, "score")
  best <- which.max(score)
  trees <- lapply(fits, coal_phylo, d = d)
  tables <- lapply(trees, coal_parents, d = d)
  w <- exp(score - max(score))
  text <- vapply(tables, function(t) paste0(t$closest_diploids, " (", t$sets, "x)", collapse = "; "), "")
  models <- data.frame(polyploid = d$name, n_parents = seq_along(score), score = score, support = w / sum(w),
                       best = seq_along(score) == best, parents = text, stringsAsFactors = FALSE)
  if (!is.null(p_value)) models$p_value <- p_value
  # where every allele comes from, under the best model
  f <- fits[[best]]
  a <- call_engine(C_coal_tree, d$trees, length(d$diploids), f[c("left", "right", "tip", "length", "genomes")], FALSE,
                   replace(control, c("eps", "ref", "max_states"), c(1e-5, 0, 8e6)))
  tip <- paste0(d$name, "_", seq_along(f$genomes))
  new <- attr(trees[[best]], "lineages")                         # source -> number of the lineage
  tb <- tables[[best]]
  lead <- vapply(tb$tips, function(x) f$lead[match(match(x[1L], tip), new)], 0)
  tb$support <- 1 / (1 + exp(-pmin(pmax(lead, -700), 700)))
  parent_of <- rep(seq_len(nrow(tb)), lengths(tb$tips))[match(tip, unlist(tb$tips))]
  alleles <- rbind_all(lapply(unique(d$trees[[3L]]), function(l) {
    i <- which(d$trees[[3L]] == l)
    ids <- sort(d$tips[[i[1L]]][d$trees[[2L]][[i[1L]]] < 0L])
    if (!length(ids)) return(NULL)
    p <- matrix(0, length(ids), length(tip))
    for (j in i) {
      own <- d$tips[[j]][d$trees[[2L]][[j]] < 0L]
      p <- p + a$share[j] * a$posterior[[j]][match(ids, own), , drop = FALSE]
    }
    p[, new] <- p
    q <- t(rowsum(t(p), parent_of))
    k <- max.col(q, "first")
    inside <- p * outer(k, parent_of, `==`)
    row <- match(ids, ctx$tab$allele_id)
    data.frame(polyploid = d$name, locus = ctx$tab$locus[row], accession = ctx$tab$accession[row], allele = ctx$tab$allele[row],
               parent = tb$closest_diploids[k], probability = q[cbind(seq_along(k), k)],
               lineage = tip[max.col(inside, "first")], stringsAsFactors = FALSE)
  }))
  alleles <- alleles[order(match(alleles$locus, ctx$loci), alleles$accession, alleles$allele), ]
  rownames(alleles) <- NULL
  tb <- tb[c("parent", "closest_diploids", "sets", "support", "lineages")]
  strip <- function(t) { attr(t, "lineages") <- NULL; t }
  list(parents = data.frame(polyploid = d$name, origin = if (nrow(tb) > 1L) "allo" else "auto", tb, stringsAsFactors = FALSE),
       models = models, alleles = alleles, tree = strip(trees[[best]]),
       all_trees = structure(lapply(trees, strip), names = paste(seq_along(trees), ifelse(seq_along(trees) > 1L, "parents", "parent")), class = "multiPhylo"))
}

# The lineages are numbered from the parent with the most genomes to that with
# the fewest.
coal_phylo <- function(f, d) {
  n <- length(f$left)
  tips <- which(f$left < 0L)
  inner <- rev(which(f$left >= 0L))                              # the root first
  id <- integer(n)
  id[tips] <- seq_along(tips)
  id[inner] <- length(tips) + seq_along(inner)
  edge <- len <- NULL
  for (v in inner) for (k in c(f$left[v], f$right[v]) + 1L) { edge <- rbind(edge, c(id[v], id[k])); len <- c(len, f$length[k]) }
  src <- -1L - f$tip[tips]                                       # number of the source, or <= 0
  lab <- ifelse(src > 0L, paste0(d$name, "_", src), d$diploids[pmax(f$tip[tips], 0L) + 1L])
  tr <- structure(list(edge = edge, edge.length = len, tip.label = lab, Nnode = length(inner)), class = "phylo")
  storage.mode(tr$edge) <- "integer"
  tr <- ape::reorder.phylo(tr, "cladewise")
  # number the lineages
  or <- origins_table(tr, stats::setNames(length(f$genomes), d$name))
  g <- lapply(attr(or, "tips"), function(x) as.integer(substring(x, nchar(d$name) + 2L)))
  total <- vapply(g, function(i) sum(f$genomes[i]), 1)
  by <- order(-total, or$closest_diploids, method = "radix")
  new <- integer(length(f$genomes))
  new[unlist(lapply(g[by], function(i) i[order(-f$genomes[i])]))] <- seq_along(new)
  k <- match(tr$tip.label, paste0(d$name, "_", seq_along(new)))
  own <- !is.na(k) & !(tr$tip.label %in% d$diploids)
  tr$tip.label[own] <- paste0(d$name, "_", new[k[own]])
  attr(tr, "lineages") <- new
  attr(tr, "genomes") <- f$genomes[order(new)]
  tr
}

coal_parents <- function(tr, d) {
  g <- attr(tr, "genomes")
  or <- origins_table(tr, stats::setNames(length(g), d$name))
  tips <- attr(or, "tips")
  first <- vapply(tips, function(x) min(as.integer(substring(x, nchar(d$name) + 2L))), 1L)
  sets <- vapply(tips, function(x) sum(g[as.integer(substring(x, nchar(d$name) + 2L))]) * d$sets, 1)
  o <- order(first)
  data.frame(parent = seq_along(o), closest_diploids = or$closest_diploids[o], sets = as.integer(sets[o]),
             lineages = or$subgenomes[o], tips = I(tips[o]), stringsAsFactors = FALSE)
}

#' @export
print.parent_inference <- function(x, ...) {
  cat("Parents of polyploids (maximum likelihood, multispecies coalescent)\n")
  for (p in unique(x$models$polyploid)) {
    m <- x$models[x$models$polyploid == p, , drop = FALSE]
    b <- which(m$best)
    kind <- function(i) paste0(m$n_parents[i], if (m$n_parents[i] == 1L) " parent (autopolyploid)" else " parents (allopolyploid)")
    near <- which(m$support > 0.2 & !m$best)
    cat("\n", p, " (", x$settings$ploidy[[p]], "x): ",
        if (length(near)) paste0("not decided: ", paste0(c(kind(b), vapply(near, kind, "")), ", support ",
                                                         sprintf("%.2f", m$support[c(b, near)]), collapse = ", or "))
        else paste0(kind(b), ", support ", sprintf("%.2f", m$support[b])), "\n", sep = "")
    if (length(near)) cat("  The best, by a small margin:\n")
    r <- x$parents[x$parents$polyploid == p, , drop = FALSE]
    cat(sprintf("  %d of %d chromosome sets near %s, support %.2f\n", r$sets, x$settings$ploidy[[p]], trunc_line(r$closest_diploids, 60L), r$support), sep = "")
    d <- data.frame(parents = m$n_parents, score = sprintf("%.2f", m$score), support = sprintf("%.2f", m$support))
    if (!is.null(m$p_value)) d$p_value <- ifelse(is.na(m$p_value), "", sprintf("%.3f", m$p_value))
    d$closest_diploids <- trunc_line(m$parents, 60L)
    cat(paste0("  ", utils::capture.output(print(d, row.names = FALSE, right = FALSE))), sep = "\n")
  }
  if (length(x$notes)) cat("\n", paste0("Note: ", utils::head(x$notes, 5L), "\n"),
                           if (length(x$notes) > 5L) paste0("... and ", length(x$notes) - 5L, " more notes ($notes)\n"), sep = "")
  invisible(x)
}

#' Plot the tree of a parent inference
#'
#' Draws the best tree with the parental lineages of the polyploid in colour, one
#' colour per parent.
#'
#' @param x A result of [infer_parents()].
#' @param polyploid Name of the polyploid (default: the first).
#' @param n_parents Number of parents (default: that of the best model).
#' @param ... Passed to [ape::plot.phylo()].
#' @return `x`, invisibly.
#' @export
plot.parent_inference <- function(x, polyploid = NULL, n_parents = NULL, ...) {
  if (is.null(polyploid)) polyploid <- names(x$trees)[1L]
  if (!polyploid %in% names(x$trees)) stop("Not a polyploid of this result: ", polyploid, call. = FALSE)
  all <- x$all_trees[[polyploid]]
  if (is.null(n_parents)) n_parents <- x$models$n_parents[x$models$polyploid == polyploid & x$models$best]
  if (!is.numeric(n_parents) || length(n_parents) != 1L || !n_parents %in% seq_along(all)) {
    stop("`n_parents` must be a number from 1 to ", length(all), " (the numbers that were tried).", call. = FALSE)
  }
  tr <- all[[n_parents]]
  or <- origins_table(tr, stats::setNames(length(attr(tr, "genomes")), polyploid))
  tips <- attr(or, "tips")
  col <- rep("black", length(tr$tip.label))
  parent <- rep(seq_along(tips), lengths(tips))[match(tr$tip.label, unlist(tips))]
  pal <- grDevices::hcl.colors(max(2L, length(tips)), "Dark 3")
  col[!is.na(parent)] <- pal[parent[!is.na(parent)]]
  args <- list(...)
  def <- list(tip.color = col, use.edge.length = FALSE, no.margin = FALSE, cex = 0.9,
              main = paste0(polyploid, ": ", n_parents, if (n_parents > 1L) " parents" else " parent"))
  do.call(ape::plot.phylo, c(list(tr), args, def[setdiff(names(def), names(args))]))
  invisible(x)
}
