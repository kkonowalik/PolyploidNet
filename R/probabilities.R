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
#' Two more assumptions can be changed: that a polyploid descends from one
#' of the other polyploids that could be its parents has the probability `polyploid_prior`,
#' and that an accession has the same origin as another one of its species has
#' the probability `origin_prior`.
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
#' trees make the probabilities too extreme. To save time, ways to divide the alleles that are much
#' less probable than others are left out; this can change the probabilities by a few hundredths.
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
#' and every order of events is considered. Which polyploids are possible parents depends on
#' the ploidy only. A parent with an even ploidy gives half of its chromosomes, or all
#' of them in an unreduced gamete: a hexaploid can come from a tetraploid (4x crossed with 2x,
#' then doubling), and a triploid from a tetraploid (4x crossed with 2x),
#' too. A parent with an odd ploidy has to double its chromosomes (a hexaploid from a triploid).
#' Possible parents always have fewer chromosome sets, except in the
#' case of odd ploidies. A polyploid counts as a
#' parent if each of its parental lineages is the closest relative of a lineage of the
#' other one. The table `polyploid_parents` gives the probability of this (`parent`)
#' and of sharing at least one lineage (`shares_lineage`), for example because both have a
#' parent in common. For polyploids that cannot be parents (with the same or a higher ploidy)
#' only the latter is given: gene trees cannot tell which of the two is older.
#'
#' The column `cross` of `scenarios` says how the ploidy could have come about, e.g.
#' `"4x crossed with 2x, and doubling or unreduced gametes"` for a hexaploid. It is a
#' consequence of the ploidies, not a result of the analysis. If only one of
#' two subgenomes of a parent is found, because the other one was lost or not
#' sequenced, or if the parent is a close relative of the polyploid in the data set,
#' the same signal appears. Read "parent" as "this polyploid or a relative with the
#' same subgenomes".
#'
#' @section Several accessions of a species:
#' Accessions of a polyploid species can have different origins, or the species can
#' be more complicated than its name suggests. Therefore every accession is a
#' polyploid of its own by default, but all are in the same tree and have the same name in
#' the column `species` of the allele table. The result has three more tables:
#' * `taxa`, one row per species: the probability that all accessions have a common
#'   origin (`one_origin`: each lineage of one accession has its closest relative in the
#'   others, with no other species in between), and that all have the `same_parents`. The
#'   second without the first means that the same cross happened more than once.
#' * `accessions`, the same for every pair. It shows which accessions belong together.
#' * `taxon_parents`, a summary for the species: the mean probability of every direct
#'   parent, the lowest (`from`) and the highest (`to`) of the accessions, and the
#'   probability that it is a parent of `all` or of `any` of them.
#'
#' If the accessions have a common origin, repeat the analysis with `pool_accessions =
#' TRUE`: they become one polyploid with more alleles, which gives a clearer answer.
#' If not, keep them apart: the name stands for several origins, or for
#' several species. A polyploid species with several accessions counts as a parent of another
#' polyploid if one of the accessions does.
#'
#' Alleles of a diploid species always belong together, because more alleles per species show better how old
#' they are. To see whether the accessions of a diploid species differ as parents, give each of them a name of its
#' own in the column `species`.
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
#' is estimated. The table `hybrids` gives the probability that these two lineages have different closest
#' species, the most probable
#' parents and the shares. `hybrid_prior` is the probability of two lineages before the data are
#' seen. By chance both can have the same closest species, so the column `prior` is lower. At least
#' three diploid species are needed besides the outgroup. This covers hybrid species and strong recent introgression. It does not cover a single gene that moved
#' between species long ago. If a hybrid diploid was itself the parent of a polyploid,
#' the polyploid can show the lineages of both parents of the diploid.
#'
#' @section Time:
#' One cycle changes the lineages of every polyploid and the rest of the tree. Its
#' time grows with the number of alleles and species. The example takes a
#' few seconds; the five loci and 13 species of the *Leucanthemopsis* data about one
#' second per cycle and chain. Chains run in parallel with `cores`. Before
#' them, a calculation without data finds the balance of the prior. It takes a few seconds, or some
#' minutes with 20 polyploids or accessions, whatever the number of `cycles` and `cores`. Start
#' with 200 cycles to see how long it takes. For very high ploidies (above
#' 12x) use [infer_parents()].
#'
#' Species with many alleles per locus need most of the time and memory (up to about 1 GB for each
#' of the `cores`). Trees that need too large a calculation are not examined. If this happens
#' often for a species, a note says so, and its origins with more parents can seem less probable
#' than they are.
#'
#' @param trees,alleles,outgroup As in [infer_parents()]: rooted gene trees, the
#'   allele table, and the outgroup species.
#' @param polyploids Names of the polyploids to include (default: all of them).
#' @param hybrids `TRUE`: every diploid of the ingroup may be a hybrid; or the names of
#'   the species that may be hybrids. Default: none.
#' @param sequences,min_length As in [infer_parents()].
#' @param pool_accessions `FALSE`: every accession of a polyploid species is analysed separately
#'   and compared with the others, see above. `TRUE`: they are one polyploid.
#' @param sets What to do with several gene trees per locus ([tree_sets()]): use their
#'   majority-rule consensus, or change between them while the calculation runs
#'   (`"average"`), so that the uncertainty of the gene trees is part of the result.
#'   For the latter, use many trees per locus.
#' @param cycles Length of each chain. The first quarter is not used.
#' @param chains Number of independent chains, with different first trees.
#' @param leave_out Repeat the analysis without each of the loci? See above.
#' @param polyploid_prior Probability that a polyploid descends from at least one of the other polyploids
#'   that could be its parents, before the data are seen.
#' @param origin_prior Probability that an accession has the same origin as one of the
#'   other accessions of its species, before the data are seen.
#' @param hybrid_prior Probability that a diploid has two parental lineages, before the data are seen.
#' @param cores Number of processor cores.
#' @param seed Random seed; the state of R's generator is not changed.
#' @return An object of class `parent_probabilities`, a list of tables. Most of them have the
#'   columns `polyploid`, `probability`, `error` and `prior`:
#'   * `origin`: one row per polyploid, with the probabilities of `auto` and `allo`,
#'     the most probable number of parents, `unsampled`, and `from_polyploid`, the probability that
#'     one of the other polyploids, or a relative of several of them, is a parent;
#'   * `n_parents`: the probability of every number of different parents;
#'   * `parents`: the probability that a parental lineage is closest to a species, or to a
#'     group of species; with `sets`, the mean number of chromosome sets from there if
#'     it is a parent, and `split`;
#'   * `groups`: the same for all groups of related diploids (at least one
#'     parent belongs to the group), and `where`, the smallest group for each parent;
#'   * `scenarios`: combinations of parents, with the most probable chromosome `sets` from
#'     each of them (in the same order), `cumulative` probabilities and the possible `cross`;
#'   * `links`: the *direct* parents (`type`): a `"species"`, an `"unsampled"` relative of a group of
#'     species, another `"polyploid"`, or a relative of several `"polyploids"`, with the mean number of
#'     chromosome `sets` from them. If `leave_out = TRUE`, `lowest` and `highest` are the range
#'     without any one of the loci. For a relative of several species, the list `groups_of` has
#'     their names;
#'   * `polyploid_parents`, `taxa`, `accessions`, `taxon_parents`, `hybrids` and `leave_out`: see
#'     above. (`taxa`, `accessions` and `taxon_parents` have the species in the column `taxon`,
#'     `hybrids` in the column `species`);
#'   * `alleles`: for every allele of a polyploid the most probable closest diploids of its
#'     parental lineage;
#'   * `tree`: a `phylo` that represents the sampled trees: among those with the most
#'     probable parents, the one with the most frequent clades. Node labels are the
#'     frequencies of the clades. Every parental lineage is a tip, `<name>_1`,
#'     `<name>_2`, ...; the attribute `genomes` has their numbers of genomes;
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
                                 cycles = 1000, chains = 4, leave_out = FALSE, polyploid_prior = 0.5, origin_prior = 0.5, hybrid_prior = 0.1, cores = 1L,
                                 seed = 1L) {
  sets <- match.arg(sets)
  whole <- function(x, min) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= min && x %% 1 == 0
  if (!whole(cycles, 20)) stop("`cycles` must be a whole number of at least 20.", call. = FALSE)
  if (!whole(chains, 1)) stop("`chains` must be a whole number of at least 1.", call. = FALSE)
  if (!is.null(sequences) && !(whole(sequences, 1) && sequences <= 2)) stop("`sequences` must be 1, 2 or NULL.", call. = FALSE)
  if (!is.logical(leave_out) || length(leave_out) != 1L || is.na(leave_out)) stop("`leave_out` must be TRUE or FALSE.", call. = FALSE)
  share <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0 && x < 1
  if (!share(polyploid_prior)) stop("`polyploid_prior` must be a number between 0 and 1.", call. = FALSE)
  if (!share(origin_prior)) stop("`origin_prior` must be a number between 0 and 1.", call. = FALSE)
  if (!share(hybrid_prior)) stop("`hybrid_prior` must be a number between 0 and 1.", call. = FALSE)
  if (!(is.logical(hybrids) && length(hybrids) == 1L && !is.na(hybrids)) && !(is.character(hybrids) && !anyNA(hybrids))) {
    stop("`hybrids` must be TRUE, FALSE or names of diploid species.", call. = FALSE)
  }
  opt <- run_options(list(pool_accessions = pool_accessions, cores = cores))
  validate_options(outgroup, opt)
  local_seed(seed)
  pre <- coal_prepare(trees, alleles, outgroup, opt, sets, min_length)
  dat <- joint_data(pre$ctx, polyploids, sequences, hybrids, sets == "consensus")
  con <- joint_control(dat, cycles, hybrid_prior)
  dat$belief <- joint_belief(dat, con, polyploid_prior, origin_prior)
  res <- joint_result(joint_run(dat, con, chains, cores), dat, pre$ctx)
  if (leave_out) {
    without <- joint_leave_out(dat, con, chains, cores, res)
    res$leave_out <- without$table
    for (tab in c("links", "taxon_parents")) res[[tab]] <- cbind(res[[tab]], without[[tab]])
    res$notes <- c(res$notes, without$notes)
    res$leave_out$without <- pre$ctx$loci[dat$locus][res$leave_out$without]
  }
  res$near <- NULL
  res$notes <- c(pre$notes, res$notes)
  res$settings <- list(outgroup = outgroup, sets = sets, cycles = cycles, chains = chains, polyploid_prior = polyploid_prior, origin_prior = origin_prior, hybrid_prior = hybrid_prior,
                       hybrids = dat$names[dat$kind == 2L], loci = pre$ctx$loci[dat$locus],
                       ploidy = stats::setNames(dat$ploidy, dat$names)[dat$kind == 1L],
                       sequences = stats::setNames(dat$per, dat$names)[dat$kind == 1L],
                       taxon = stats::setNames(dat$taxa[dat$taxon], dat$names)[dat$kind == 1L])
  res$call <- match.call()
  structure(res, class = "parent_probabilities")
}

# `warm`: in the first cycles, the gene trees have a lower weight (from `first` up to 1), so that
# the chain does not stay in the first good tree that it finds. The first quarter of a chain is
# not used, and the warm-up is shorter than that.
# `max_states`: a tree that needs more than this for a locus and a branch is not examined. With 5e4,
# a third of the changes in the lineages of a hexaploid with 6 alleles were lost; with 1e6 none.
joint_control <- function(d, cycles, hybrid_prior = 0.1, every = 1, focal = 10, free = 30, eps = 0.1, max_states = 1e6, block = 5,
                          warm = floor(0.15 * cycles), first = 0.2) {
  c(outgroup = d$outgroup - 1, eps = eps, max_states = max_states, longest = 8, hybrid = hybrid_prior, prior_only = 0,
    cycles = cycles, every = every, focal = focal, free = free, shake = 0, block = block, warm = warm, first = first)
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
  if (length(dip) - length(og) < 2L) stop("At least two diploid species are needed besides the outgroup: with fewer, the parents cannot differ.", call. = FALSE)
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
  if (length(hybrids) && length(dip) - length(og) < 3L) stop("`hybrids` needs at least three diploid species besides the outgroup: a hybrid and two different parents.", call. = FALSE)
  clash <- intersect(outer(hybrids, 1:2, paste, sep = "_"), names_)
  if (length(clash)) stop("The parental lineages of a possible hybrid get the names <name>_1 and <name>_2, but there is a species called ", clash[1L], ": rename it.", call. = FALSE)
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
  # accessions of the same species and ploidy are a taxon
  label <- tab$species[match(sid, tab$species_id)]
  label <- ifelse(is.na(label) | !nzchar(label) | kind != 1L, names_, label)
  key <- paste(kind == 1L, label, ploidy)
  d$taxon <- match(key, unique(key))
  first <- !duplicated(d$taxon)
  several <- tabulate(d$taxon) > 1L
  d$taxa <- ifelse(several, label[first], names_[first])
  clash <- d$taxa %in% d$taxa[duplicated(d$taxa)] & (kind == 1L)[first]
  d$taxa[clash] <- paste0(d$taxa[clash], " ", ploidy[first][clash], "x")
  d$relations <- joint_relations(d)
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
  call_engine(C_coal_mcmc, d$loci, c(unname(d[c("kind", "genomes", "ploidy", "per")]), list(d$taxon - 1L, engine_relations(d$relations)), list(d$belief)), unname(d$start), control)
}

# The same without data
joint_prior <- function(d, control, cycles = 20000) {
  d$loci <- list()
  joint_call(d, replace(control, c("prior_only", "cycles", "focal", "free", "shake"), c(1, cycles, 10, 20, 0)))
}

# Factors that turn the prior of the sampler (all trees equally probable) into the one
# that we want: for every polyploid, every number of different parents has the same
# probability, and the polyploid comes from at least one of the other polyploids that
# can be its parents with probability `share`, whatever their numbers of lineages are.
# (Without the latter, a parent with three different genomes would be much less probable
# than one with a single genome, only because three lineages have to be in the right
# place.) For the same reason, another accession of a species has the same origin as one
# of the others with probability `origin`. The sampler finds the factors itself in a chain
# without data (Relations::learn).
joint_belief <- function(d, control, share, origin, cycles = 30000) {
  r <- d$relations
  # (with several candidates, a relative of several of them is one more possibility)
  parents <- tabulate(r$child[r$what %in% c("parent", "any")], length(d$kind))[r$child]
  aim <- c(parent = -1, any = share, origin = origin, pair = -1)[r$what]
  aim[r$what == "parent"] <- (1 - (1 - share)^(1 / parents))[r$what == "parent"]
  pol <- d$kind == 1L
  most <- possible_parents(d)
  number <- lapply(seq_along(d$kind), function(j) if (pol[j]) (seq_len(d$genomes[j]) <= most) / min(d$genomes[j], most) else numeric())
  rows <- ifelse(aim >= 0, vapply(r$of, function(i) max(d$genomes[i]), 1), 0)
  d$belief <- list(lapply(number, function(v) 0 * v), lapply(rows, function(n) if (n > 0) matrix(0, n, 2L) else numeric()), number, as.numeric(aim))
  f <- joint_prior(d, replace(control, "every", cycles), cycles)$factors
  k <- rep(seq_len(length(number) + length(rows)), c(lengths(number), rows))
  f <- unname(split(f, factor(k, seq_len(length(number) + length(rows)))))
  # (only differences between the factors of one polyploid matter)
  list(lapply(f[seq_along(number)], function(v) if (length(v)) v - max(v) else v),
       lapply(f[-seq_along(number)], function(v) if (length(v)) cbind(0, v, deparse.level = 0) else v))
}
# A tree with n diploids has only 2n - 1 groups that can be closest to a lineage. (Possible
# hybrids have two leaves, but there are not more groups than combinations of species.)
possible_parents <- function(d) {
  n <- sum(d$kind == 0L) - 1L
  h <- sum(d$kind == 2L)
  as.integer(min(2 * (n + 2 * h) - 1, 2^(n + h) - 1))
}

# Number of different groups of closest diploids of polyploid j in every sample
different_parents <- function(s, j) {
  t <- s$table[s$table$species == j, c("sample", "diploids")]
  tabulate(t$sample[!duplicated(t)], s$n)
}

joint_run <- function(d, control, chains, cores, prior = TRUE) {
  seeds <- sample.int(.Machine$integer.max, chains + 1L)
  jobs <- seq_len(chains + prior)
  out <- par_lapply(jobs, function(i) {
    local_seed(seeds[i])
    con <- control
    if (i > chains) return(joint_prior(d, con))
    if (i > 1L) con["shake"] <- 1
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
               amount = x$amount[k], own = x$own[k], other = x$other[k], diploids = x$diploids[k], direct = x$direct[k],
               any = x$any[k], stringsAsFactors = FALSE)
  })
  later <- function(name) unlist(lapply(chains, function(x) x[[name]][-seq_len(skip)]))
  if (!skip) later <- function(name) unlist(lapply(chains, `[[`, name))
  pairs_matrix <- function(name) do.call(rbind, lapply(chains, function(x) {
    m <- matrix(x[[name]], n, byrow = TRUE)
    m[seq_len(n) > skip, , drop = FALSE]
  }))
  list(table = do.call(rbind, rows), n = (n - skip) * length(chains), chain = rep(seq_along(chains), each = n - skip),
       tree = later("tree"), backbone = later("backbone"), loglik = later("loglik"),
       origin = do.call(cbind, lapply(chains, function(x) {
         m <- matrix(x$origin, ncol = n)
         m[, seq_len(n) > skip, drop = FALSE]
       })) + 1L,
       whole = pairs_matrix("whole"), size = pairs_matrix("size"))
}

split_ids <- function(x) lapply(strsplit(x, "+", fixed = TRUE), as.integer)

# "1+3" (numbers of species, from 0) -> names
species_text <- function(x, d) {
  u <- unique(x)
  vapply(split_ids(u), function(i) paste(sort(d$names[i + 1L]), collapse = " + "), "")[match(x, u)]
}

# Questions about pairs of polyploids that the engine answers for every sample
# (class Relations in coal_mcmc.cpp):
# "parent": is a taxon a parent of polyploid `child`?
# "any": does it descend from any polyploid, or from a relative of several of them?
# "origin": does an accession have the same origin as one of the accessions of its
#   species before it in the list? "pair": the same for each pair.
joint_relations <- function(d) {
  pol <- which(d$kind == 1L)
  out <- list()
  for (j in pol) {
    can <- pol[may_descend(d$ploidy[pol], d$ploidy[j]) & d$taxon[pol] != d$taxon[j]]
    q <- unique(d$taxon[can])
    if (length(q) > 1L) out[[length(out) + 1L]] <- list(what = "any", child = j, taxon = 0L, of = can)
    for (t in q) out[[length(out) + 1L]] <- list(what = "parent", child = j, taxon = t, of = pol[d$taxon[pol] == t])
    before <- pol[d$taxon[pol] == d$taxon[j] & pol < j]
    if (length(before)) out[[length(out) + 1L]] <- list(what = "origin", child = j, taxon = d$taxon[j], of = before)
    if (length(before) > 1L) for (b in before) out[[length(out) + 1L]] <- list(what = "pair", child = j, taxon = d$taxon[j], of = b)
  }
  get <- function(x, type) vapply(out, `[[`, type, x)
  r <- data.frame(what = get("what", ""), child = get("child", 1L), taxon = get("taxon", 1L), stringsAsFactors = FALSE)
  r$of <- lapply(out, `[[`, "of")
  r
}
engine_relations <- function(r) list(unname(c(parent = 0L, origin = 1L, pair = 1L, any = 2L)[r$what]), r$child - 1L, lapply(r$of, function(x) x - 1L))

# Can a polyploid be a parent of another one? (the same rule as in coal_mcmc.cpp)
may_descend <- function(parent, child) {
  odd <- parent %% 2L == 1L
  uneven <- child %% 2L == 1L
  (odd & 2L * parent <= child) | (!odd & uneven & parent < 2L * child) | (!odd & !uneven & parent < child)
}

# Everything about polyploid j in every sample
polyploid_draws <- function(s, d, j) {
  t <- s$table[s$table$species == j, , drop = FALSE]
  t$sets <- t$amount * if (d$ploidy[j] %% 2L == 0L) 2 else 1
  # the parent: a species, a relative of several species, a polyploid (with all of its
  # lineages), or a relative of several polyploids
  u <- unique(t$direct)
  taxa <- lapply(split_ids(u), function(q) q + 1L)
  text <- vapply(taxa, function(q) paste(sort(d$taxa[q]), collapse = " + "), "")
  k <- match(t$direct, u)
  several <- lengths(taxa)[k]
  t$label <- ifelse(several > 0L, text[k], species_text(t$diploids, d))
  t$type <- ifelse(several > 1L, "polyploids", ifelse(several == 1L, "polyploid", ifelse(grepl("+", t$diploids, fixed = TRUE), "unsampled", "species")))
  members <- stats::setNames(taxa, text)[lengths(taxa) > 1L]
  list(table = t, n_parents = different_parents(s, j), members = members)
}

# Share of the samples that contain a row, with the standard error from the
# differences between the chains
share_of <- function(sample, chain) {
  hit <- logical(length(chain))
  hit[sample] <- TRUE
  p <- tapply(hit, chain, mean)
  c(mean(hit), if (length(p) > 1L) stats::sd(p) / sqrt(length(p)) else NA)
}

# The results for polyploid j. `prior`: samples without data. `clades`: groups of species.
polyploid_tables <- function(s, prior, d, j, clades) {
  x <- polyploid_draws(s, d, j)
  p0 <- polyploid_draws(prior, d, j)
  d$members <- x$members
  G <- d$genomes[j]
  t <- x$table
  name <- d$names[j]
  get <- function(sample) share_of(sample, s$chain)
  prior_of <- function(sample) length(unique(sample)) / prior$n
  # number of parents
  models <- do.call(rbind, lapply(seq_len(G), function(k) {
    q <- get(which(x$n_parents == k))
    data.frame(polyploid = name, n_parents = k, origin = if (k == 1L) "auto" else "allo", probability = q[1L], error = q[2L], prior = mean(p0$n_parents == k))
  }))
  # species, or groups of species, that are closest to a parental lineage
  key <- species_text(t$diploids, d)
  key0 <- species_text(p0$table$diploids, d)
  parents <- do.call(rbind, lapply(split(seq_along(key), key), function(i) {
    q <- get(t$sample[i])
    size <- length(split_ids(t$diploids[i[1L]])[[1L]])
    data.frame(polyploid = name, closest_diploids = key[i[1L]], sampled = size == 1L, probability = q[1L], error = q[2L],
               prior = prior_of(p0$table$sample[key0 == key[i[1L]]]),
               sets = sum(t$sets[i]) / length(unique(t$sample[i])),
               split = if (size == 1L) stats::median(t$other[i], na.rm = TRUE) else NA_real_)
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
  # chromosome sets from each parent, in the order of their names
  k <- order(t$sample, t$label, method = "radix")
  new <- !duplicated(data.frame(t$sample, t$label)[k, ])
  sets <- vapply(split(rowsum(t$sets[k], cumsum(new))[, 1L], factor(t$sample[k][new], seq_len(s$n))), paste, "", collapse = " + ")
  usual <- function(i) { m <- table(sets[i]); names(m)[which.max(m)] }
  scenarios <- do.call(rbind, lapply(split(seq_len(s$n), comb$text), function(i) {
    q <- get(i)
    data.frame(polyploid = name, parents = comb$text[i[1L]], sets = usual(i), probability = q[1L], error = q[2L],
               prior = prior_of(which(comb0$text == comb$text[i[1L]])))
  }))
  scenarios <- scenarios[order(-scenarios$probability, scenarios$parents), ]
  scenarios$cumulative <- cumsum(scenarios$probability)
  scenarios$cross <- vapply(comb$parts[match(scenarios$parents, comb$text)], cross_text, "", ploidy = d$ploidy[j], d = d)
  # direct parents: a species or an unsampled relative, or a polyploid with all of its lineages
  links <- do.call(rbind, lapply(split(seq_len(nrow(t)), t$label), function(i) {
    q <- get(t$sample[i])
    data.frame(polyploid = name, parent = t$label[i[1L]], type = t$type[i[1L]],
               probability = q[1L], error = q[2L], prior = prior_of(p0$table$sample[p0$table$label == t$label[i[1L]]]),
               sets = sum(t$sets[i]) / length(unique(t$sample[i])))
  }))
  links <- links[order(-links$probability, links$parent), ]
  # other polyploids
  a <- unique(t$any)
  who <- lapply(split_ids(a), function(i) { o <- unique(d$owner[i + 1L]); if (all(d$kind[o] == 1L)) unique(d$taxon[o]) else integer() })
  others <- setdiff(unique(d$taxon[d$kind == 1L]), d$taxon[j])
  related <- do.call(rbind, lapply(others, function(q) {
    r <- which(d$relations$what == "parent" & d$relations$child == j & d$relations$taxon == q)
    can <- length(r) == 1L
    sh <- get(t$sample[vapply(who, function(o) q %in% o, TRUE)[match(t$any, a)]])
    pa <- if (can) get(which(s$whole[, r] == 1L)) else c(NA, NA)
    data.frame(polyploid = name, other = d$taxa[q], ploidy = d$ploidy[match(q, d$taxon)], parent = pa[1L], error = pa[2L],
               prior = if (can) mean(prior$whole[, r]) else NA_real_, shares_lineage = sh[1L])
  }))
  list(models = models, parents = parents, groups = groups, where = where, scenarios = scenarios, related = related, links = links, members = x$members,
       near = function(set) get(t$sample[inside(t, u, set)])[1L],
       descends = if (length(r <- which(d$relations$child == j & d$relations$what %in% c("any", "parent")))) mean(s$whole[, r[1L]]) else 0,
       missing = data.frame(polyploid = name, probability = missing[1L], error = missing[2L]), table = t,
       best = comb$text == scenarios$parents[1L], best_sets = comb$text == scenarios$parents[1L] & sets == scenarios$sets[1L])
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
  known <- match(match(parts, d$taxa), d$taxon)
  p <- ifelse(is.na(known), 2L, d$ploidy[known])
  for (i in which(parts %in% names(d$members))) p[i] <- min(d$ploidy[match(d$members[[parts[i]]], d$taxon)])
  if (length(p) == 1L) {
    return(if (p == ploidy) "the same ploidy" else if (2L * p == ploidy) paste0(p, "x doubled")
           else if (3L * p == 2L * ploidy) paste0(p, "x, one unreduced gamete")
           else if (p > ploidy && p < 2L * ploidy) paste0(p, "x crossed with ", 2L * ploidy - p, "x of the same origin") else paste0("several steps from ", p, "x"))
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
  p <- p[!vapply(split_ids(names(p)), function(i) d$root && (length(d$kind) - 1L) %in% i, TRUE)]
  dip <- which(d$kind != 1L & !(d$root & seq_along(d$kind) == length(d$kind))) - 1L
  # (hybrids are in no clade, so the two largest groups could be missing)
  big <- vapply(list(setdiff(dip, d$outgroup - 1L), dip), paste, "", collapse = "+")
  c(as.list(dip), split_ids(unique(c(names(p)[grepl("+", names(p), fixed = TRUE)], big[grepl("+", big, fixed = TRUE)]))))
}

# A diploid that may be a hybrid: its probability, and the parents if it is one. (Two lineages
# with the same closest species are a divided population, but not a hybrid.)
hybrid_tables <- function(s, prior, d, j) {
  lineages <- function(s) {
    t <- s$table[s$table$species == j, , drop = FALSE]
    t[t$sample %in% which(different_parents(s, j) == 2L), , drop = FALSE]
  }
  two <- lineages(s)
  q <- share_of(unique(two$sample), s$chain)
  out <- data.frame(species = d$names[j], hybrid = q[1L], error = q[2L], prior = length(unique(lineages(prior)$sample)) / prior$n, parents = "", probability = NA_real_, share = "", stringsAsFactors = FALSE)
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
      w <- tabulate(m[cbind(seq_len(s$n), s$origin[i, ])], length(u)) / s$n
      c(which.max(w), max(w))
    })
    row <- match(id[rows], ctx$tab$allele_id)
    x <- data.frame(polyploid = d$names[pol[p]], locus = ctx$tab$locus[row], accession = ctx$tab$accession[row], allele = ctx$tab$allele[row],
                    closest_diploids = u[vapply(best, `[`, 0, 1L)], probability = vapply(best, `[`, 0, 2L), stringsAsFactors = FALSE)
    x[order(match(x$locus, ctx$loci), x$accession, x$allele), ]
  }))
}

# One tree to show: the sampled tree whose clades are the most frequent ones,
# among those with the most probable parents of all polyploids (if there are any).
# Lineages of a polyploid have no identity, so clades are compared by species.
summary_tree <- function(s, d, results, most = 400L) {
  some <- function(i) i[unique(round(seq(1, length(i), length.out = min(most, length(i)))))]
  agree <- lapply(c("best_sets", "best"), function(x) which(Reduce(`&`, lapply(results, `[[`, x))))
  agree <- c(agree[lengths(agree) > 0L], list(seq_len(s$n)))[[1L]]
  pick <- some(seq_len(s$n))
  all <- length(pick)
  pick <- c(pick, some(agree))
  keys <- lapply(pick, function(i) {
    t <- ape::read.tree(text = s$tree[i])
    sp <- d$owner[as.integer(t$tip.label) + 1L]
    list(tree = t, key = vapply(ape::prop.part(t), function(x) paste(sort(unique(sp[x])), collapse = "+"), ""))
  })
  freq <- table(factor(unlist(lapply(keys[seq_len(all)], function(x) unique(x$key))), unique(unlist(lapply(keys, `[[`, "key"))))) / all
  score <- vapply(keys, function(x) sum(log(pmax(freq[x$key], 0.5 / all))), 0)
  b <- all + which.max(score[-seq_len(all)])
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

# The species (or polyploids) of every group that is a direct parent ("A + B": its ancestor, or a relative)
group_members <- function(results, d) {
  t <- unique(do.call(rbind, lapply(results, function(r) r$table[r$table$type == "unsampled", c("label", "diploids")])))
  several <- do.call(c, unname(lapply(results, `[[`, "members")))
  c(stats::setNames(lapply(split_ids(t$diploids), function(i) d$names[i + 1L]), t$label), lapply(several[!duplicated(names(several))], function(q) d$taxa[q]))
}

# Several accessions of a species: do they have a common origin, and the same parents?
# `taxa`: one row per species (and ploidy); `accessions`: one per pair of accessions;
# `taxon_parents`: the direct parents, averaged over the accessions.
accession_tables <- function(s, prior, d, results, pol) {
  r <- d$relations
  sets <- function(s, j) { t <- s$table[s$table$species == j, ]; combinations_of(t$sample, t$diploids, s$n)$text }
  groups <- split(pol, factor(d$taxon[pol], unique(d$taxon[pol])))
  all_true <- function(x) { x <- as.matrix(x); which(rowSums(x) == ncol(x)) }
  taxa <- pairs <- parents <- list()
  for (u in groups) {
    name <- d$taxa[d$taxon[u[1L]]]
    now <- lapply(u, function(j) sets(s, j))
    row <- data.frame(taxon = name, ploidy = d$ploidy[u[1L]], accessions = length(u), one_origin = NA_real_, error = NA_real_, prior = NA_real_, same_parents = NA_real_)
    if (length(u) > 1L) {
      before <- lapply(u, function(j) sets(prior, j))
      o <- which(r$what == "origin" & r$child %in% u)
      q <- share_of(all_true(s$whole[, o]), s$chain)
      same <- all_true(vapply(now[-1L], function(x) x == now[[1L]], logical(s$n)))
      row[4:7] <- list(q[1L], q[2L], length(all_true(prior$whole[, o])) / prior$n, length(same) / s$n)
      for (k in seq_along(u)[-1L]) for (i in seq_len(k - 1L)) {
        o <- which(r$what != "parent" & r$child == u[k] & vapply(r$of, identical, TRUE, u[i]))[1L]
        q <- share_of(which(s$whole[, o] == 1L), s$chain)
        pairs[[length(pairs) + 1L]] <- data.frame(taxon = name, accession_1 = d$names[u[i]], accession_2 = d$names[u[k]], one_origin = q[1L], error = q[2L],
                                                  prior = mean(prior$whole[, o]), same_parents = mean(now[[i]] == now[[k]]), prior_same = mean(before[[i]] == before[[k]]))
      }
    }
    taxa[[length(taxa) + 1L]] <- row
    x <- lapply(results[match(u, pol)], `[[`, "table")
    for (l in unique(unlist(lapply(x, `[[`, "label")))) {
      hit <- vapply(x, function(t) { h <- logical(s$n); h[t$sample[t$label == l]] <- TRUE; h }, logical(s$n))
      hit <- matrix(hit, s$n)
      e <- tapply(rowMeans(hit), s$chain, mean)
      type <- unlist(lapply(results[match(u, pol)], function(y) y$links$type[y$links$parent == l]))[1L]
      parents[[length(parents) + 1L]] <- data.frame(taxon = name, parent = l, type = type, probability = mean(hit), error = if (length(e) > 1L) stats::sd(e) / sqrt(length(e)) else NA_real_,
                                                    from = min(colMeans(hit)), to = max(colMeans(hit)), all = mean(rowSums(hit) == length(u)), any = mean(rowSums(hit) > 0))
    }
  }
  parents <- do.call(rbind, parents)
  list(taxa = do.call(rbind, taxa), accessions = do.call(rbind, pairs),
       taxon_parents = parents[order(match(parents$taxon, unique(parents$taxon)), -parents$probability, parents$parent), ])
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
  origin$from_polyploid <- vapply(out, `[[`, 0, "descends")
  rownames(origin) <- NULL
  hybrids <- do.call(rbind, lapply(which(d$kind == 2L), function(j) hybrid_tables(s, prior, d, j)))
  rownames(hybrids) <- NULL
  acc <- accession_tables(s, prior, d, out, pol)
  rownames(acc$taxon_parents) <- NULL
  notes <- character()
  if (length(run$chains) > 1L) {
    notes <- c(notes, agreement_note(origin, part("parents"), hybrids))
  } else notes <- "only one chain: nothing is known about the sampling error"
  notes <- c(notes, skipped_note(lost_changes(run$chains, d$names)))
  res <- list(origin = origin, n_parents = models, parents = part("parents"), groups = part("groups"), where = part("where"),
              scenarios = part("scenarios"), links = part("links"), polyploid_parents = part("related"),
              taxa = acc$taxa, accessions = acc$accessions, taxon_parents = acc$taxon_parents,
              groups_of = group_members(out, d), hybrids = hybrids,
              alleles = if (!is.null(ctx)) joint_alleles(s, d, ctx, out, pol), tree = summary_tree(s, d, out), notes = notes,
              loglik = split(s$loglik, s$chain), near = lapply(out, `[[`, "near"))
  if (!is.null(ctx)) res$model <- list(data = d, samples = thin_samples(s, 500L))
  res
}

# Changes that were not possible, because there were too many ways to divide the alleles.
# For every species, and in the last row for all other changes of the tree: the share that was
# lost in the worst chain. (Not all together: the changes of the whole tree are more, and
# are hardly ever too large, so they would hide a polyploid with a problem.)
lost_changes <- function(chains, names) {
  share <- function(a, b) ifelse(b > 0, a / pmax(b, 1), 0)
  x <- Reduce(pmax, lapply(chains, function(x) {
    m <- matrix(x$limits, 4L)                      # tried, waited; examined, refused (see coal_mcmc.cpp)
    waited <- share(m[2L, ], m[1L, ])
    cbind(waited = waited, lost = 1 - (1 - waited) * (1 - share(m[4L, ], m[3L, ])))
  }))
  data.frame(what = c(names, "the tree as a whole"), x)
}

skipped_note <- function(x) {
  if (any(x$waited > 0.9)) {
    stop("This analysis is too large for `parent_probabilities()`: there are too many ways in which the alleles can belong to the lineages (",
         paste(x$what[x$waited > 0.9], collapse = ", "), "). Use fewer alleles per species, or `infer_parents()`.", call. = FALSE)
  }
  x <- x[x$lost > 0.05, ]
  if (nrow(x)) sprintf("%s: %.0f%% of the changes were too large to calculate, because there are many alleles. Origins with more parents can seem less probable than they are: use fewer alleles per species",
                       x$what, 100 * x$lost)
}

# The largest standard error
chain_error <- function(origin, parents) max(origin$error, parents$error, na.rm = TRUE)

agreement_note <- function(origin, parents, hybrids) {
  big <- chain_error(origin, parents)
  h <- hybrids[!is.na(hybrids$error) & hybrids$error > 0.05, ]
  c(if (big > 0.05) sprintf("the chains do not agree well yet (standard error up to %.2f): use more `cycles`", big),
    if (NROW(h)) sprintf("hybrids: the chains do not agree well yet for %s (standard error up to %.2f): use more `cycles`", paste(h$species, collapse = ", "), max(h$error)))
}

# Fewer samples, without the origins of the alleles
thin_samples <- function(s, most) {
  pick <- unique(round(seq(1, s$n, length.out = min(most, s$n))))
  t <- s$table[s$table$sample %in% pick, ]
  t$sample <- match(t$sample, pick)
  list(table = t, n = length(pick), chain = s$chain[pick], tree = s$tree[pick], whole = s$whole[pick, , drop = FALSE],
       size = s$size[pick, , drop = FALSE])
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
  prior <- joint_prior(d, control)
  # (the longest first, so that no core has to wait at the end)
  order_ <- order(-jobs$loci)
  runs <- par_lapply(order_, function(k) {
    local_seed(seeds[k])
    y <- d
    y$loci <- joint_simulate(d, s, from[jobs$replicate[k]], jobs$loci[k])
    chain <- joint_call(y, control)
    lost <- max(lost_changes(list(chain), d$names)$lost)
    e <- joint_samples(list(chain))
    p <- joint_samples(list(prior), 0.01)
    clades <- backbone_clades(e, d)
    out <- do.call(rbind, lapply(pol, function(j) {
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
    list(out = out, lost = lost)
  }, cores)
  lost <- vapply(runs, `[[`, 0, "lost")
  if (any(lost > 0.05)) {
    warning(sprintf("%d of %d simulated data sets were too large for %.0f%% or more of the changes, because there are many alleles: the results can be too bad.",
                    sum(lost > 0.05), length(lost), 100 * min(lost[lost > 0.05])), call. = FALSE)
  }
  all <- do.call(rbind, lapply(runs, `[[`, "out"))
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
  prior <- joint_prior(d, control)
  each <- lapply(seq_len(n), function(l) joint_result(list(chains = runs[jobs$locus == l], prior = prior), d))
  range_of <- function(tab, id) {
    x <- vapply(each, function(e) {
      i <- match(paste(all[[tab]][[id]], all[[tab]]$parent, sep = "\r"), paste(e[[tab]][[id]], e[[tab]]$parent, sep = "\r"))
      ifelse(is.na(i), 0, e[[tab]]$probability[i])
    }, numeric(nrow(all[[tab]])))
    x <- matrix(x, nrow(all[[tab]]))
    data.frame(lowest = apply(x, 1L, min), highest = apply(x, 1L, max))
  }
  row <- function(name, result, p, q) {
    data.frame(polyploid = name, result = result, probability = p, lowest = min(q), without = which.min(q), highest = max(q), stringsAsFactors = FALSE)
  }
  table <- do.call(rbind, lapply(seq_len(nrow(all$origin)), function(i) {
    o <- all$origin[i, ]
    allo <- o$allo >= o$auto
    a <- row(o$polyploid, if (allo) "allopolyploid" else "autopolyploid", max(o$allo, o$auto),
             vapply(each, function(e) e$origin[[if (allo) "allo" else "auto"]][i], 0))
    g <- all$where[all$where$polyploid == o$polyploid, ]
    p <- all$parents[all$parents$polyploid == o$polyploid & all$parents$probability >= 0.1, ]
    key <- unique(c(g$group, p$closest_diploids))
    b <- lapply(key, function(k) {
      set <- which(d$names %in% strsplit(k, " + ", fixed = TRUE)[[1L]] & d$kind != 1L) - 1L
      row(o$polyploid, paste0("a parent near ", k), all$near[[i]](set), vapply(each, function(e) e$near[[i]](set), 0))
    })
    do.call(rbind, c(list(a), b))
  }))
  error <- if (chains > 1L) vapply(each, function(e) chain_error(e$origin, e$parents), 0) else 0
  worst <- which.max(error)
  lost <- lost_changes(runs, d$names)
  notes <- c(if (max(error) > 0.1) sprintf("`leave_out`: the chains do not agree well without locus %d of %d (standard error up to %.2f): use more `cycles`", worst, n, error[worst]),
             if (any(lost$lost > 0.05)) paste0("`leave_out`: ", skipped_note(lost)))
  list(table = table, links = range_of("links", "polyploid"), taxon_parents = range_of("taxon_parents", "taxon"), notes = notes)
}

#' @export
print.parent_probabilities <- function(x, ...) {
  pr <- number_text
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
    cat("  most probable combinations [chromosome sets from each]:\n")
    cat(sprintf("    %-5s %s  [%s]\n", pr(b$probability), trunc_line(b$parents, 90L), b$sets), sep = "")
    if (!is.null(x$leave_out)) {
      l <- of(x$leave_out)[1L, ]
      cat(sprintf("  without any one of the loci: %s from %s to %s (lowest without %s)\n", l$result, pr(l$lowest), pr(l$highest), l$without))
    }
  }
  t <- x$taxa[x$taxa$accessions > 1L, , drop = FALSE]
  if (nrow(t)) {
    cat("\nSpecies with several accessions:\n")
    for (i in seq_len(nrow(t))) {
      cat("  ", t$taxon[i], " (", t$ploidy[i], "x, ", t$accessions[i], " accessions): common origin ", pr(t$one_origin[i]),
          ", the same parents ", pr(t$same_parents[i]), "\n", sep = "")
      a <- x$accessions[x$accessions$taxon == t$taxon[i], ]
      if (t$accessions[i] > 2L && t$one_origin[i] < 0.9) {
        a <- utils::head(a[order(-a$one_origin), ], 10L)
        cat(sprintf("    %-5s %s and %s\n", pr(a$one_origin), a$accession_1, a$accession_2), sep = "")
      }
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
#' @param what One of these charts:
#'   * `"floors"`: a flow chart. The diploids are at the top, with their tree, and every
#'     ploidy has a floor of its own below. Lines connect the polyploids with
#'     their probable *direct* parents, diploids or other polyploids; their width is the
#'     probability. Dashed lines come from relatives that were not sampled or are extinct;
#'     a `?` in the tree shows whose relatives they are.
#'   * `"parents"`: bars for every polyploid with the probability that a parental lineage
#'     is closest to a diploid species. Pale bars stand for the ancestor of several
#'     species, or a relative that was not sampled. (If a polyploid comes from
#'     another one, the diploid parents of the latter are shown here, too.)
#'   * `"network"`: the most probable species tree, with curves that join the
#'     parental lineages of every polyploid. For other programs, save it with
#'     `write_network(mul_to_network(x$tree, x$origin$polyploid), file)`.
#'   * `"tree"`: the same tree with every parental lineage as a tip, and the frequencies of
#'     the clades.
#' @param polyploid Name of one polyploid or species (default: all; for `"floors"` and
#'   `"parents"`). `"floors"` also shows the polyploids that are its parents.
#' @param by For `"floors"`, if there are several accessions of a species: one box per
#'   `"species"`, with the mean of the accessions, or one per `"accession"`.
#' @param min For `"floors"`: lines below this probability are left out.
#' @param numbers For `"floors"`: write the probabilities on the lines? In brackets there is
#'   the range without any one of the loci (after `leave_out = TRUE`) or, for species with several
#'   accessions, the range of the accessions.
#' @param main Title of the charts `"floors"` and `"network"`.
#' @param ... Passed on to [graphics::plot()] (`"parents"`) or [ape::plot.phylo()] (`"tree"`).
#' @return `x`, invisibly.
#' @examples
#' ex <- read_matlab_input(
#'   system.file("extdata", "example.txt", package = "PolyploidNet"),
#'   polyploids = c(T = 4L))
#' r <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 60, chains = 2)
#' plot(r)
#' plot(r, "parents")
#' plot(r, "tree")
#' @export
plot.parent_probabilities <- function(x, what = c("floors", "parents", "network", "tree"), polyploid = NULL, by = c("species", "accession"),
                                      min = 0.1, numbers = TRUE, main = NULL, ...) {
  what <- match.arg(what)
  by <- match.arg(by)
  args <- list(...)
  draw <- function(f, first, def) do.call(f, c(first, args, def[setdiff(names(def), names(args))]))
  names_ <- x$origin$polyploid
  known <- if (what == "floors") unique(c(x$taxa$taxon, if (by == "accession") names_)) else names_
  if (!is.null(polyploid) && (length(polyploid) != 1L || !polyploid %in% known)) {
    stop("`polyploid` must be one of: ", paste(known, collapse = ", "), call. = FALSE)
  }
  if (what == "floors") {
    if (!is.numeric(min) || length(min) != 1L || !is.finite(min) || min < 0 || min > 1) stop("`min` must be a number between 0 and 1.", call. = FALSE)
    draw_floors(x, by, polyploid, min, isTRUE(numbers), main)
    return(invisible(x))
  }
  if (what == "network") {
    draw_network(x, main)
    return(invisible(x))
  }
  pal <- stats::setNames(species_colours(x$settings$taxon[names_], x$origin$ploidy), names_)
  if (what == "tree") {
    tr <- x$tree
    own <- lineage_owner(x, tr$tip.label)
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
  old <- graphics::par(mar = c(4.2, 0.42 * max(nchar(lab)) + 1, 2, 3.5))
  on.exit(graphics::par(old), add = TRUE)
  draw(graphics::plot, list(NA, xlim = c(0, 1), ylim = c(0.4, max(y) + 1.4)),
       list(xlab = "probability that a parent is closest to", ylab = "", axes = FALSE, main = "", xaxs = "i"))
  graphics::abline(v = c(0.25, 0.5, 0.75, 1), col = "grey88")
  graphics::axis(1, c(0, 0.25, 0.5, 0.75, 1), col = NA, col.ticks = "grey60")
  graphics::rect(0, y - 0.3, p$probability, y + 0.3, col = ifelse(p$sampled, pal[p$polyploid], grDevices::adjustcolor(pal[p$polyploid], 0.4)), border = NA)
  graphics::text(-0.015, y, lab, adj = 1, xpd = NA, cex = 0.85)
  graphics::text(p$probability + 0.015, y, number_text(p$probability), adj = 0, xpd = NA, cex = 0.8, col = "grey30")
  for (n in unique(p$polyploid)) {
    o <- x$origin[x$origin$polyploid == n, ]
    graphics::text(0, max(y[p$polyploid == n]) + 0.85, paste0(n, " (", o$ploidy, "x): ", if (o$allo >= 0.5) "allopolyploid " else "autopolyploid ", number_text(max(o$allo, o$auto))), adj = 0, xpd = NA, font = 2)
  }
  invisible(x)
}
