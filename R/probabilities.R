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
#' Three more assumptions can be changed: that a polyploid descends from one
#' of the other polyploids that could be its parents has the probability `polyploid_prior`; that in this case one
#' cross explains all its lineages, if it has more than three genomes, has the probability `cross_prior`;
#' and that an accession has the same origin as another one of its species has
#' the probability `origin_prior`.
#'
#' The assumption about one cross is a strong one, and only polyploids with many genomes need it. The eleven genomes of a 22x can have
#' more than 1e13 times as many different origins as crosses such as 12x with 10x that explain all of them.
#' If all origins were equally probable, a few loci could never show such a cross, even if it is the
#' simplest explanation by far. With `cross_prior`, one cross as a whole competes with all other origins as a whole.
#' Its price: if an octoploid comes from a tetraploid P and the diploids C and D, and another tetraploid R in the data also comes
#' from C and D, then P x R is the simpler explanation, and it can be preferred although it is wrong. Only
#' clearly different ages of the lineages (about one coalescent unit) or many loci show the difference. To see how much
#' a result depends on this assumption, repeat the analysis with `cross_prior = 0`. How many chromosome sets
#' came from each parent is not part of the rule: the table `crosses` shows whether they fit, too. The columns `prior`
#' show what was assumed.
#'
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
#' * *Did the calculation run long enough?* The column `error` is the standard error of the
#'   probability: how much it would change if you repeated the analysis with another `seed`. In 19 of 20
#'   cases the difference to an endless calculation is below twice this value.
#'   The chains continue until the error of the most uncertain result is not above `precision`, or up
#'   to `max_cycles`. If they stop before they are precise enough, a note says so. Then
#'   continue with a higher `max_cycles` and the same `file`: nothing is calculated twice.
#' * *Does the result depend on a single locus?* `leave_out = TRUE` repeats the
#'   analysis without each of the loci in turn. The table `leave_out` shows the
#'   lowest and the highest probability, and which locus is responsible for the
#'   lowest. A probability of 0.95 that falls to 0.4 without one of the loci needs
#'   more data. This takes as many times longer as there are loci.
#'
#' The error says nothing about the data: a probability of 0.60 with an error of 0.01 means that
#' the data leave the question open, and that a longer calculation would not change this.
#' [loci_needed()] estimates how many loci would give a clear answer.
#'
#' @section Polyploids as parents:
#' All polyploids are in the tree together, so nothing has to be decided in advance,
#' and every order of events is considered. Which polyploids are possible parents depends on
#' the ploidy only. A parent with an even ploidy gives half of its chromosomes, or all
#' of them in an unreduced gamete: a hexaploid can come from a tetraploid (4x crossed with 2x,
#' then doubling), and a triploid from a tetraploid (4x crossed with 2x),
#' too. A parent with an odd ploidy can only be recognised if the offspring has at least twice as many
#' chromosome sets (a hexaploid from a triploid). So a "triploid bridge" (3x crossed with 2x gives 4x) is not
#' recognised, and the result can be misleading; if the data have such ploidies, a note says so.
#' Possible parents always have fewer chromosome sets, except in the
#' case of odd ploidies ([possible_crosses()] lists what is considered). A polyploid counts as a
#' parent if each of its parental lineages is the closest relative of a lineage of the
#' other one. The table `polyploid_parents` gives the probability of this (`parent`)
#' and of sharing at least one lineage (`shares_lineage`), for example because both have a
#' parent in common. For polyploids that cannot be parents (with the same or a higher ploidy)
#' only the latter is given: gene trees cannot tell which of the two is older.
#'
#' For a parent with many genomes, `parent` is a strict measure: if one of the eight lineages of a 16x is
#' found in a slightly different place, it is not a parent as a whole. The column `part`
#' is the mean share of its lineages that are the closest relatives of a lineage of the other
#' polyploid. A high `part` with a low `parent` means: a large part of its genomes is there,
#' but the position of some of them is open. If several related polyploids are possible, the
#' table `links` names them together, for example "P12 + P16".
#'
#' The scenarios come from the ploidy levels by themselves: the table `crosses` gives for every
#' polyploid the probabilities of the crosses that its ploidy allows, for example a hexaploid from a
#' tetraploid and a diploid or from three diploids, and [possible_crosses()] lists all of them before
#' the analysis. The column `cross` of `scenarios` says the same for every combination of
#' parents. The ploidies of the parents are a result of the analysis; the way (unreduced
#' gametes or doubling) only follows from the ploidies. If only one of
#' two subgenomes of a parent is found, because the other one was lost or not
#' sequenced, or if the parent is a close relative of the polyploid in the data set,
#' the same signal appears. Read "parent" as "this polyploid or a relative with the
#' same subgenomes".
#'
#' @section Chloroplast trees:
#' A chloroplast tree can be one of the loci: give every polyploid its one allele. It is
#' treated like a nuclear locus, although its effective population size is smaller. In simulations with
#' nine other loci, this made no difference. A captured chloroplast can point to a species that is not a parent: if the
#' tree contradicts the others, compare the results with and without it.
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
#' several species. Accessions with different ploidies are never pooled, they become `"<species> 4x"`,
#' `"<species> 6x"` and so on.
#'
#' With many accessions of many species, the calculation has to be divided. First, all species are
#' pooled (this is the default if there are many). Then every species in question is analysed with
#' separate accessions, while the others stay pooled, for example for species X:
#' `pool_accessions = setdiff(unique(alleles$species), "X")`.
#'
#' A polyploid species with several accessions counts as a parent of another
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
#' If hybrids are possible among your diploids, use `hybrids = TRUE`, even if you do not know which species they are.
#' It takes about twice the time. A hybrid that the analysis is not told of does not fit any place in the tree, and then the
#' polyploids can get wrong parents to make up for it. In a simulation like the *Leucanthemum* data (nine
#' polyploids, three of 19 diploids hybrids), the most probable origin was right for seven of nine polyploids without
#' `hybrids`, and for all nine with it (sister species of the same origin count as one parent).
#'
#' With `hybrids = TRUE`, or with the names of some species, a diploid can have two
#' parental lineages, too. Each of its alleles comes from one of them, with a share that
#' is estimated. The table `hybrids` gives the probability that these two lineages have different closest
#' species, the most probable
#' parents, the shares, and at how many loci alleles come from each of the two. `hybrid_prior` is the probability of two lineages before the data are
#' seen. By chance both can have the same closest species, so the column `prior` is lower. At least
#' three diploid species are needed besides the outgroup. If only few alleles come from the second parent (below
#' about 15%), or alleles at only one or two loci, errors in the gene trees can be the reason: a single wrong branch can move a few alleles to another species. If two species are hybrids and each is a parent of the
#' other, perhaps only one of them is a hybrid. Notes name both cases. This covers hybrid species and strong recent introgression. It does not cover a single gene that moved
#' between species long ago. If a hybrid diploid was itself the parent of a polyploid,
#' the polyploid can show the lineages of both parents of the diploid. The table
#' `hybrid_parents` has the direct parents of every possible hybrid. Both charts of
#' [plot.parent_probabilities()] show the hybrids: two coloured lines connect them with their parents.
#'
#' @section Time and large data sets:
#' One cycle changes the lineages of every polyploid and the rest of the tree. Its
#' time grows with the number of alleles and species. Four chains on four cores took
#'
#' * about 20 seconds for a complete analysis of one tetraploid with four diploid species, ten loci and one
#'   sequence per genome,
#' * a bit more than three hours for four polyploids up to 6x with 13 species, five loci and up to six
#'   alleles per polyploid (1900 cycles, standard errors below 0.02),
#' * about nine hours for 600 cycles with nine polyploids from 4x to 10x, 20 diploid species, nine loci and 120 alleles
#'   per locus (on two cores),
#' * about half a day for 200 cycles with 14 polyploids from 4x to 22x, 20 diploid species, nine loci and 190
#'   alleles per locus; more than half of it for the search for good first trees.
#'
#' The last two were measured with `hybrids = TRUE`, while other calculations were running on the same computer.
#'
#' So plan a night or more for data with many polyploids. For a first impression, set a limit with
#' `max_cycles`, or choose some of the `polyploids`.
#'
#' Nothing is excluded to save time: every place in the tree is possible for every parental
#' lineage, whatever the size of the data. The first tree is built step by step, from the
#' diploids to the highest ploidy, and every chain builds its own one. From there, all changes
#' are possible again. Only the accuracy of the likelihood depends on the size: with more than 24
#' polyploid genomes in total, improbable ways to divide the alleles are left out earlier. In
#' the large data set above, this changed the differences between the log-likelihoods of probable
#' trees by about 1.6.
#'
#' If the polyploids have more than 24 genomes in total, the chains first search for good
#' trees with a quicker calculation. A chain that stays behind continues from the best one, and the search ends
#' when the chains do not get any better. This part does not count for the probabilities. If it was necessary,
#' a note says so: then the chains agree more easily, and only a second run with another
#' `seed` shows whether the same trees are found again. With `leave_out`, the runs without a
#' locus start from the trees of the full run, and not from the beginning.
#'
#' For long calculations, give a `file` and use as many `cores` as `chains`. The state of the
#' calculation is saved there regularly: after the preparation, after the first trees of all chains, and then mostly after
#' every few cycles, also during the search. Messages show how far it is. If it is interrupted, the same call continues
#' from there. Only the first trees of very large data sets take longer in one piece (47 minutes with 38 polyploids
#' and 412 alleles per locus).
#'
#' @param trees,alleles,outgroup As in [infer_parents()]: rooted gene trees, the
#'   allele table, and the outgroup species.
#' @param polyploids Names of the polyploids to include (default: all of them). The name of a
#'   species stands for all its accessions. A polyploid that is left out cannot be found as a parent.
#' @param hybrids `TRUE`: every diploid of the ingroup may be a hybrid; or the names of
#'   the species that may be hybrids. Default: none.
#' @param sequences,min_length As in [infer_parents()].
#' @param pool_accessions `FALSE`: every accession of a polyploid species is analysed separately
#'   and compared with the others, see above. `TRUE`: those with the same species and ploidy are one
#'   polyploid. Names of species: only the accessions of these species are pooled. Default (`NULL`): `FALSE`,
#'   but `TRUE` if the polyploid accessions have more than 40 genomes in total; a message says so.
#' @param sets What to do with several gene trees per locus ([tree_sets()]): use their
#'   majority-rule consensus, or change between them while the calculation runs
#'   (`"average"`), so that the uncertainty of the gene trees is part of the result.
#'   For the latter, use many trees per locus.
#' @param precision Largest standard error of the main results: auto- or allopolyploid, every parent
#'   with a probability of at least 0.05, and hybrids. The chains continue until it is reached. Half
#'   the error needs four times the time. `NULL`: no goal, the chains have `cycles` cycles. (The runs of
#'   `leave_out` stop at twice this error, because only their range is of interest.)
#' @param cycles Length of each chain in the first round. Later rounds follow if `precision` is not
#'   reached. The first quarter of all cycles is not used, or more (up to 70%) if the chains needed
#'   longer to find good trees (see `settings$start`).
#' @param max_cycles Stop after so many cycles, even if `precision` is not reached.
#' @param chains Number of independent chains, with different first trees.
#' @param leave_out Repeat the analysis without each of the loci? See above.
#' @param polyploid_prior Probability that a polyploid descends from at least one of the other polyploids
#'   that could be its parents, before the data are seen. (It can be higher for a polyploid with many
#'   possible parents, because each of them keeps a probability of at least a few percent.)
#' @param cross_prior If a polyploid with more than three genomes (8x and higher, or uneven from 5x) descends from
#'   another one: probability that one cross explains all its lineages, before the data are seen. `0`: no such rule. See the
#'   section "What the probabilities mean".
#' @param origin_prior Probability that an accession has the same origin as one of the
#'   other accessions of its species, before the data are seen.
#' @param hybrid_prior Probability that a diploid has two parental lineages, before the data are seen.
#' @param cores Number of processor cores.
#' @param seed Random seed; the state of R's generator is not changed.
#' @param file Name of a file (`.rds`) for the state of a long calculation. If it exists, the
#'   calculation continues from there. It must belong to the same data and settings (only `precision`,
#'   `cycles` and `max_cycles` can be changed). To see the result so far, use the same `file`,
#'   `precision = NULL` and a small number of `cycles`.
#' @param progress Show after every round how precise the result is, and how long the rest will
#'   probably take?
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
#'     parent belongs to the group), and `where`, the smallest group for each parent. A possible hybrid is also
#'     in a group with the closest relatives of its two lineages: a polyploid can be next to the hybrid in some trees and next
#'     to the other species in others, although it always comes from the same lineage;
#'   * `scenarios`: combinations of parents, with the most probable chromosome `sets` from
#'     each of them (in the same order), `cumulative` probabilities and the possible `cross`;
#'   * `crosses`: the probability of every kind of cross that the ploidy allows, see above;
#'   * `links`: the *direct* parents (`type`): a `"species"`, an `"unsampled"` relative of a group of
#'     species, another `"polyploid"`, or a relative of several `"polyploids"`, with the mean number of
#'     chromosome `sets` from them. If `leave_out = TRUE`, `lowest` and `highest` are the range
#'     without any one of the loci. For a relative of several species, the list `groups_of` has
#'     their names. "P + Q" stands for an ancestor of both, and "relative of P" for a parent with a
#'     genome that among the related polyploids only P has (it was not P itself in these trees, but the difference can be small);
#'   * `polyploid_groups`: the same for all members of a group of related polyploids and their ancestor together, if the
#'     data cannot tell which of them was the parent (empty if there is no such group);
#'   * `polyploid_parents`, `taxa`, `accessions`, `taxon_parents`, `hybrids`, `hybrid_parents` and `leave_out`: see
#'     above. (`taxa`, `accessions` and `taxon_parents` have the species in the column `taxon`,
#'     `hybrids` in the column `species`);
#'   * `alleles`: for every allele of a polyploid the most probable closest diploids of its
#'     parental lineage;
#'   * `tree`: a `phylo` that represents the sampled trees: among those with the most
#'     probable parents (and the more probable state of every possible hybrid), the one with the most frequent
#'     clades. Node labels are the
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
#' # (short chains, to save time; use the default `precision` for real data)
#' r <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 60, chains = 2,
#'   precision = NULL)
#' r
#' r$scenarios
#' plot(r)
#' @export
parent_probabilities <- function(trees, alleles, outgroup, polyploids = NULL, hybrids = FALSE, sequences = NULL,
                                 pool_accessions = NULL, sets = c("consensus", "average"), min_length = 1e-5,
                                 precision = 0.02, cycles = 300, max_cycles = 20 * cycles, chains = 4, leave_out = FALSE, polyploid_prior = 0.5, cross_prior = 0.75, origin_prior = 0.5,
                                 hybrid_prior = 0.1, cores = 1L, seed = 1L, file = NULL, progress = interactive()) {
  sets <- match.arg(sets)
  whole <- function(x, min) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= min && x %% 1 == 0
  if (!whole(cycles, 20)) stop("`cycles` must be a whole number of at least 20.", call. = FALSE)
  if (!is.null(precision) && !(is.numeric(precision) && length(precision) == 1L && is.finite(precision) && precision > 0)) stop("`precision` must be a positive number, or NULL.", call. = FALSE)
  if (!is.null(precision) && !whole(max_cycles, cycles)) stop("`max_cycles` must be a whole number, and not smaller than `cycles`.", call. = FALSE)
  if (!whole(chains, 1)) stop("`chains` must be a whole number of at least 1.", call. = FALSE)
  if (!is.null(file) && !(is.character(file) && length(file) == 1L && !is.na(file) && nzchar(file))) stop("`file` must be the name of a file, or NULL.", call. = FALSE)
  if (!is.null(file) && !dir.exists(dirname(file))) stop("There is no folder ", dirname(file), " for `file`.", call. = FALSE)
  if (!is.null(sequences) && !(whole(sequences, 1) && sequences <= 2)) stop("`sequences` must be 1, 2 or NULL.", call. = FALSE)
  if (!is.logical(leave_out) || length(leave_out) != 1L || is.na(leave_out)) stop("`leave_out` must be TRUE or FALSE.", call. = FALSE)
  share <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0 && x < 1
  if (!share(polyploid_prior)) stop("`polyploid_prior` must be a number between 0 and 1.", call. = FALSE)
  if (!share(cross_prior) && !identical(as.numeric(cross_prior), 0)) stop("`cross_prior` must be a number from 0 to below 1.", call. = FALSE)
  if (!share(origin_prior)) stop("`origin_prior` must be a number between 0 and 1.", call. = FALSE)
  if (!share(hybrid_prior)) stop("`hybrid_prior` must be a number between 0 and 1.", call. = FALSE)
  if (!(is.logical(hybrids) && length(hybrids) == 1L && !is.na(hybrids)) && !(is.character(hybrids) && !anyNA(hybrids))) {
    stop("`hybrids` must be TRUE, FALSE or names of diploid species.", call. = FALSE)
  }
  opt <- run_options(list(pool_accessions = if (is.null(pool_accessions)) FALSE else pool_accessions, cores = cores))
  validate_options(outgroup, opt)
  local_seed(seed)
  if (is.null(pool_accessions)) opt$pool_accessions <- many_lineages(alleles, polyploids)
  pre <- coal_prepare(trees, alleles, outgroup, opt, sets, min_length)
  if (isTRUE(opt$pool_accessions) && is.null(pool_accessions)) {
    pre$notes <- c(pre$notes, paste0("with this many polyploid accessions, those of the same species and ploidy were analysed as one polyploid. ",
                                     "To compare the accessions of a species, give the names of all other species as `pool_accessions`"))
    message("Note: the accessions of every polyploid species are analysed together (see `pool_accessions`).")
  }
  dat <- joint_data(pre$ctx, polyploids, sequences, hybrids, sets == "consensus")
  con <- joint_control(dat, cycles, hybrid_prior)
  dat$asked <- list(dat[c("names", "kind", "genomes", "ploidy", "per", "relations")], con[setdiff(names(con), c("cycles", "warm"))],
                    c(polyploid_prior, origin_prior, cross_prior), as.character(utils::packageVersion("PolyploidNet")))
  dat$belief <- saved_belief(file, dat$asked)   # (stops if the file belongs to something else)
  if (is.null(dat$belief)) dat$belief <- joint_belief(dat, con, polyploid_prior, origin_prior, cross_prior, cores = cores)
  say <- function(...) if (isTRUE(progress)) message(...)
  run <- joint_run(dat, con, chains, cores, NULL, precision, max_cycles, file, say)
  res <- joint_result(run, dat, pre$ctx, precision)
  if (leave_out) {
    without <- joint_leave_out(dat, con, chains, cores, res, run$prior, precision, max_cycles, file, say, run$chains)
    res$leave_out <- without$table
    for (tab in c("links", "taxon_parents")) res[[tab]] <- cbind(res[[tab]], without[[tab]])
    res$notes <- c(res$notes, without$notes)
    res$leave_out$without <- pre$ctx$loci[dat$locus][res$leave_out$without]
  }
  res$near <- NULL
  res$notes <- c(pre$notes, res$notes, bridge_note(dat$ploidy[dat$kind == 1L]))
  begin <- res$start
  res$start <- NULL
  res$settings <- list(outgroup = outgroup, sets = sets, cycles = run$cycles, start = begin, chains = chains, precision = precision, polyploid_prior = polyploid_prior, cross_prior = cross_prior, origin_prior = origin_prior, hybrid_prior = hybrid_prior,
                       hybrids = dat$names[dat$kind == 2L], loci = pre$ctx$loci[dat$locus],
                       ploidy = stats::setNames(dat$ploidy, dat$names)[dat$kind == 1L],
                       sequences = stats::setNames(dat$per, dat$names)[dat$kind == 1L],
                       taxon = stats::setNames(dat$taxa[dat$taxon], dat$names)[dat$kind == 1L])
  res$call <- match.call()
  structure(res, class = "parent_probabilities")
}

# Are there so many polyploid accessions that those of a species should be pooled? The accessions
# of a species hold each other in their places: if all have the same parents, none can change them alone.
# With up to about 40 lineages, the common changes (together() in coal_mcmc.cpp) are enough.
# If single accessions are chosen (`polyploids`), nothing is pooled.
many_lineages <- function(alleles, polyploids = NULL, most = 40) {
  a <- table_df(alleles)
  a <- a[!is.na(a$ploidy) & a$ploidy > 2L, , drop = FALSE]
  if (!is.null(polyploids)) {
    if (!all(polyploids %in% a$species)) return(FALSE)
    a <- a[a$species %in% polyploids, , drop = FALSE]
  }
  name <- unit_labels(a)
  first <- !duplicated(name)
  n <- sum(ifelse(a$ploidy[first] %% 2 == 0, a$ploidy[first] / 2, a$ploidy[first]))
  n > most && length(unique(unit_labels(a, TRUE))) < sum(first)
}

# With many polyploid genomes, the calculation is less accurate, but more than ten times quicker. (Measured
# with polyploids up to 22x and 10 loci: compared with 100 times more states, the log-likelihood is too low by
# about the same amount for all probable trees. The differences between trees have an error of 1.6.)
many_genomes <- function(d) sum(d$genomes[d$kind == 1L]) > 24
# Cycles until the state is saved, and per round of the search: one cycle changes all polyploids, and each of these
# changes takes longer with more of them, and with more alleles
part_cycles <- function(d) {
  genomes <- sum(d$genomes[d$kind == 1L])
  if (many_genomes(d)) return(max(2, min(30, round(500 / genomes))))
  if (genomes * mean(vapply(d$loci, function(x) length(x[[1L]]), 1L)) > 500) 25 else 100
}
search_cycles <- function(d) if (many_genomes(d)) max(10, min(25, round(300 / sum(d$kind == 1L)))) else 0
# A round of the search is divided into steps, after which the state is saved: with very many genomes, one cycle can take minutes.
# (Not without enough alleles of diploids: then the first tree is not built step by step, and the warm-up needs the whole round.)
search_steps <- function(d) {
  n <- search_cycles(d)
  if (any(vapply(d$loci, function(x) sum(d$kind[x[[1L]] + 1L] != 1L) < 3, NA))) return(1)
  step <- max(2, round(1000 / sum(d$genomes[d$kind == 1L])))
  ceiling(n / step)
}

# `grow`: the first tree is built step by step (class Chain, grow()): first the diploids alone, with so many
# changes; then the polyploids by rising ploidy, each `attempts` times; the `keep` best trees grow side by side.
# This needs enough alleles of diploids. If there are not: `warm`: in the first cycles, the gene trees have a
# lower weight (from `first` up to 1), so that the chain does not stay in the first good tree that it finds.
# The first quarter of a chain is not used, and the warm-up is shorter than that.
# `eps`, `max_states`: accuracy of the likelihood. Ways to divide the alleles that are less probable
# than others by this factor are left out, and so are the least probable ones if there are more than
# `max_states` on a branch. No tree is refused for its size.
# `rough_eps`, `rough_states`: the same for a quick calculation that is done first. A change that it
# accepts is then examined with the accurate one, and the result depends only on the latter.
# `more`: every chain has so many helpers that use the quick calculation only and move more freely
# (with shorter branches in their trees). The chain can exchange its tree with theirs.
# `joint`: changes of several polyploids at the same time in every cycle.
# `free`: changes of the rest of the tree for every polyploid. With many polyploids, fewer are enough.
# `block`: so many alleles of a polyploid per locus are divided between its sources in all possible ways at once.
# `revise`: chances per cycle for every allele to change its source alone, if there are more than `block`.
# `pairs`: so many times per cycle, two sources of a polyploid with more alleles than `block` change
# together, with all their alleles. (Otherwise the number of its parents would hardly ever change.)
# `deals`: so many times per cycle and polyploid, all alleles below two branches are divided again at one locus.
# `two`: most alleles per locus that are summed for such a pair of sources, and for a possible hybrid.
# `blend`: so many times per cycle, a possible hybrid gets, loses or moves its second lineage, with all its alleles.
# `parents`: attempts per cycle and polyploid to change its polyploid parent, with all its lineages together. Few of them
# succeed, but one takes less than a millisecond. (Without data, few are enough.)
# `groups`: attempts per cycle to give several related polyploids a lineage at the same time in a group of lineages
# where only their descendants are. Few of them succeed, but without it, a chain can stay in a much worse tree for long.
# `roles`: attempts per cycle to make a relative of a hybrid the hybrid instead.
# `local`: alleles of two lineages are divided by their relation to at least so many leaves around each of them.
# `daring`: only for the first trees (joint_search()): these two changes may be worse by so many log units at first.
joint_control <- function(d, cycles, hybrid_prior = 0.1, every = 1, focal = 10, free = max(10, min(30, round(150 / sum(d$kind != 0L)))),
                          eps = if (many_genomes(d)) 0.2 else 0.1, max_states = if (many_genomes(d)) 300 else 2000,
                          rough_eps = if (many_genomes(d)) 0.5 else 0.3, rough_states = if (many_genomes(d)) 20 else 300,
                          block = if (many_genomes(d)) 3 else 5, more = if (many_genomes(d)) 0 else 3, part = 1, joint = if (many_genomes(d)) 10 else 12,
                          grow = 4000, attempts = 2, warm = floor(0.15 * cycles), first = 0.2, quick_eps = 0, quick_states = 0, revise = 1, keep = 4,
                          pairs = if (many_genomes(d)) 2 else 1, deals = if (many_genomes(d)) max(3, min(10, round(120 / sum(d$kind == 1L)))) else 3,
                          two = if (many_genomes(d)) 8 else 12, blend = 4, parents = if (many_genomes(d)) 300 else 40,
                          visits = if (many_genomes(d)) 0.3 else 1, groups = if (many_genomes(d)) 100 else 12, roles = if (many_genomes(d)) 6 else 2, local = 12) {
  c(outgroup = d$outgroup - 1, eps = eps, max_states = max_states, longest = 8, hybrid = hybrid_prior, prior_only = 0,
    cycles = cycles, every = every, focal = focal, free = free, shake = 0, block = block, warm = warm, first = first,
    more = more, part = part, rough_eps = rough_eps, rough_states = rough_states, joint = joint,
    grow = grow, quick_eps = quick_eps, quick_states = quick_states, revise = revise, attempts = attempts, keep = keep, pairs = pairs, deals = deals,
    two = two, blend = blend, parents = parents, visits = visits, groups = groups, daring = 0, roles = roles, local = local)
}

# Gene trees with all species. Species: diploids first, then the polyploids.
joint_data <- function(ctx, polyploids, sequences, hybrids, consensus) {
  tab <- ctx$tab
  all_names <- vapply(ctx$plans, `[[`, "", "name")
  polyploids <- chosen_polyploids(polyploids, ctx)
  plans <- ctx$plans[match(polyploids, all_names)]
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
            outgroup = if (root) length(sid) else og, outgroups = og, root = root, loci = lapply(loci, unname), alleles = alleles, locus = used)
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

# `from`: the last result, if the chain continues
joint_call <- function(d, control, from = NULL) {
  species <- c(unname(d[c("kind", "genomes", "ploidy", "per")]), list(d$taxon - 1L, engine_relations(d$relations)), list(d$belief))
  call_engine(C_coal_mcmc, d$loci, species, c(unname(d$start), if (!is.null(from)) list(from$step, from$state)), control)
}

# The samples of `b` after those of `a`: one longer chain
join_chains <- function(a, b) {
  if (is.null(a)) return(b)
  b$sample <- b$sample + length(a$loglik)
  add <- c("sample", "species", "source", "amount", "own", "other", "diploids", "direct", "any", "tree", "backbone", "loglik", "density", "origin", "whole", "size", "part")
  b[add] <- Map(c, a[add], b[add])
  move <- union(a$move, b$move)
  total <- function(x, y) { x <- x[match(move, a$move)]; y <- y[match(move, b$move)]; ifelse(is.na(x), 0, x) + ifelse(is.na(y), 0, y) }
  b[c("proposed", "accepted")] <- list(total(a$proposed, b$proposed), total(a$accepted, b$accepted))
  b$move <- move
  b$limits <- a$limits + b$limits
  b
}

# Every second sample of a chain, to save memory
thin_chain <- function(x) {
  n <- length(x$loglik)
  k <- x$sample %% 2L == 0L
  per <- c("species", "source", "amount", "own", "other", "diploids", "direct", "any")
  x[per] <- lapply(x[per], function(v) v[k])
  x$sample <- x$sample[k] %/% 2L
  for (v in c("tree", "backbone", "loglik", "density")) x[[v]] <- x[[v]][seq_len(n) %% 2L == 0L]
  for (v in c("origin", "whole", "size", "part")) x[[v]] <- x[[v]][rep(seq_len(n) %% 2L == 0L, each = length(x[[v]]) %/% n)]
  x
}

# One cycle changes all polyploids, so with many of them, fewer cycles are enough
prior_cycles <- function(d, cycles) ceiling(cycles / max(1, min(2, sum(d$kind != 0L) / 6)))

# The same without data
joint_prior <- function(d, control, cycles = 20000) {
  d$loci <- list()
  cycles <- prior_cycles(d, cycles)
  joint_call(d, replace(control, c("prior_only", "cycles", "focal", "free", "shake", "more", "pairs", "parents", "groups"), c(1, cycles, 10, 20, 0, 0, 0, 10, 2)))
}

# With many genomes: four shorter chains (always four, so that the result does not depend on `cores`)
joint_prior_parts <- function(d, control, seed, cores = 1L, cycles = 20000, parts = 4L) {
  par_lapply(seq_len(parts), function(i) { local_seed(as.integer((seed + 1000003 * (i - 1)) %% .Machine$integer.max)); joint_prior(d, control, cycles / parts) }, cores)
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
# (The mean of four chains, always four, so that the result does not depend on `cores`.)
#
# A polyploid with many genomes needs one more factor. That all its lineages are next to those of two other polyploids is
# extremely rare among all trees. But one cross is a simpler explanation than several crosses with parents
# that nobody has found. So if a polyploid descends from another one, a single cross that explains all its genomes gets
# the probability `cross` (relation "single"). The factors for the parents belong to all other trees. (The largest part of
# the factor for one cross is calculated, see Relations::rarity in coal_mcmc.cpp.)
joint_belief <- function(d, control, share, origin, cross = 0.75, cycles = 32000, cores = 1L) {
  r <- d$relations
  # (with several candidates, a relative of several of them is one more possibility)
  parents <- tabulate(r$child[r$what %in% c("parent", "any")], length(d$kind))[r$child]
  aim <- c(parent = -1, any = -1, origin = origin, pair = -1, single = if (cross > 0) cross * share else -1)[r$what]
  # (in the trees without such a cross: so that the total is `share` again)
  other <- ifelse(r$child %in% r$child[r$what == "single"] & cross > 0, (share - cross * share) / (1 - cross * share), share)
  aim[r$what == "any"] <- other[r$what == "any"]
  aim[r$what == "parent"] <- (1 - (1 - other)^(1 / parents))[r$what == "parent"]
  pol <- d$kind == 1L
  most <- possible_parents(d)
  number <- lapply(seq_along(d$kind), function(j) if (pol[j]) (seq_len(d$genomes[j]) <= most) / min(d$genomes[j], most) else numeric())
  rows <- ifelse(aim >= 0, ifelse(r$what == "single", d$genomes[r$child], vapply(r$of, function(i) max(d$genomes[i]), 1)), 0)
  d$belief <- list(lapply(number, function(v) 0 * v), lapply(rows, function(n) if (n > 0) matrix(0, n, 2L) else numeric()), number, as.numeric(aim))
  # (always the same random numbers: so the same data have the same prior in every run, whatever `seed` is)
  f <- par_lapply(1:4, function(seed) {
    local_seed(seed)
    joint_prior(d, replace(control, "every", prior_cycles(d, cycles / 4)), cycles / 4)$factors
  }, cores)
  f <- Reduce(`+`, f) / 4
  k <- rep(seq_len(length(number) + length(rows)), c(lengths(number), rows))
  f <- unname(split(f, factor(k, seq_len(length(number) + length(rows)))))
  # (only differences between the factors of one polyploid matter)
  list(lapply(f[seq_along(number)], function(v) if (length(v)) v - max(v) else v),
       lapply(f[-seq_along(number)], function(v) if (length(v)) cbind(0, v, deparse.level = 0) else v))
}
# The same factors from the state of an interrupted run, if everything they depend on (`asked`) is the
# same: with many polyploids, finding them takes a long time. NULL: there are none.
saved_belief <- function(file, asked) {
  if (is.null(file) || !file.exists(file)) return(NULL)
  run <- readRDS(file)
  if (!is.list(run) || !identical(run$asked, asked)) other_file(file)
  run$id[[1L]]$belief
}
other_file <- function(file) stop("`file` (", file, ") belongs to another analysis, or to one with other settings or another version of PolyploidNet: choose another name, or delete it.", call. = FALSE)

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

# All chains, and a chain without data (`prior`: one that is already there). If `precision` is given,
# the chains continue until the standard error of every important probability is not larger, or up to
# `most` cycles. After every `part` cycles, the state is saved in `file`, from which an interrupted run continues.
# (The parts depend on the size of the data, not on the time, so that a `seed` always gives the same result.)
# With many polyploids, the first trees are good but not yet the best ones. So before the cycles that count, the
# chains look for better trees with the quick calculation (`rough_eps`, `rough_states`), `search` cycles per
# round, until the best one does not improve any more. A chain that stays in a clearly worse tree continues from the best
# one. (These cycles are not part of the result. Later, the chains are independent of each other.)
# `start`: chains that already have good trees, instead of this.
joint_run <- function(d, control, chains, cores, prior = NULL, precision = NULL, most = control[["cycles"]], file = NULL, say = function(...) NULL, keep = 4000L,
                      part = part_cycles(d), search = search_cycles(d), start = NULL) {
  seeds <- sample.int(.Machine$integer.max, chains + 1L)
  one <- function(i, round, cycles, every, from) {
    local_seed(as.integer((seeds[i] + 1000003 * (round - 1)) %% .Machine$integer.max))
    joint_call(d, replace(control, c("cycles", "every", "shake"), c(cycles, every, i > 1L)), from)
  }
  # (`cycles` = 0: only the first tree)
  quick <- function(i, round, from, step = 1L, cycles = search) {
    local_seed(as.integer((seeds[i] + 700001 * round + 3001 * (step - 1)) %% .Machine$integer.max))
    joint_call(d, replace(control, c("cycles", "every", "shake", "eps", "max_states", "daring", "roles"), c(cycles, 1, i > 1L, control[c("rough_eps", "rough_states")], 10, 2 * control[["roles"]])), from)
  }
  # (the length of the chains can be changed later, for example to see the result so far)
  id <- list(d[c("names", "kind", "ploidy", "per", "loci", "belief")], control[setdiff(names(control), c("cycles", "warm"))], seeds)
  run <- if (!is.null(file) && file.exists(file)) readRDS(file)
  if (!is.null(run) && !identical(run$id, id)) other_file(file)
  save <- function() if (!is.null(file)) {
    # (first under another name: an interruption must not destroy the old state)
    saveRDS(run, part <- paste0(file, ".part"))
    file.rename(part, file)
  }
  # (seconds for so many cycles more; the search at the beginning does not count, because it is not repeated)
  time_for <- function(cycles) cycles * if (is.null(run$pace)) run$seconds / run$cycles else run$pace[2L] / run$pace[1L]
  goal <- control[["cycles"]]
  if (is.null(run) || is.null(run$chains)) {
    if (!is.null(run$search) && !isTRUE(run$search$done)) say(sprintf("search for the first trees: continued in round %d from %s", run$search$round + 1L, file))
    before <- if (is.null(run)) 0 else run$seconds
    began <- proc.time()[[3L]]
    own <- is.null(prior)
    if (is.null(run)) { run <- list(id = id, asked = d$asked, seconds = 0); save() }   # (the factors of the prior took a long time, too)
    first <- min(goal, part)
    found <- if (!is.null(start)) list(chains = start) else if (search > 0) {
      joint_search(quick, chains, cores, search, say, state = run$search, steps = search_steps(d), save = function(state) {
        run <<- list(id = id, asked = d$asked, search = state, seconds = before + proc.time()[[3L]] - began)
        save()
      })
    }
    if (own && many_genomes(d)) {
      # (the chain without data takes longer than the first cycles: saved on its own)
      if (is.null(run$prior)) {
        say("chains without data, for the probabilities before the data are seen")
        run$prior <- joint_prior_parts(d, control, seeds[chains + 1L], cores)
        run$seconds <- before + proc.time()[[3L]] - began
        save()
      }
      prior <- run$prior
      own <- FALSE
    }
    if (part < goal) say(sprintf("%d of %d cycles", first, goal))
    start_cycles <- proc.time()[[3L]]
    out <- par_lapply(seq_len(chains + own), function(i) if (i > chains) { local_seed(seeds[i]); joint_prior(d, control) } else one(i, 1, first, control[["every"]], found$chains[[i]]), cores)
    run <- list(id = id, asked = d$asked, round = 1, cycles = first, every = control[["every"]], chains = out[seq_len(chains)], prior = if (own) out[[chains + 1L]] else prior, seconds = 0,
                search = found[c("level", "moved")])
    run$seconds <- before + proc.time()[[3L]] - began
    run$pace <- c(first, proc.time()[[3L]] - start_cycles)
    save()
  } else {
    say(sprintf("continued after %d cycles from %s", run$cycles, file))
    if (run$cycles > goal) goal <- run$cycles
  }
  repeat {
    while (run$cycles < goal) {
      say(sprintf("%d of %d cycles after %s, about %s more", run$cycles, goal, time_text(run$seconds), time_text(time_for(goal - run$cycles))))
      more <- run$every * ceiling(min(part, goal - run$cycles) / run$every)
      began <- proc.time()[[3L]]
      new <- par_lapply(seq_len(chains), function(i) one(i, run$round + 1, more, run$every, run$chains[[i]]), cores)
      run$chains <- Map(join_chains, run$chains, new)
      while (length(run$chains[[1L]]$loglik) > keep) {
        run$chains <- lapply(run$chains, thin_chain)
        run$every <- 2 * run$every
      }
      run$round <- run$round + 1
      run$cycles <- run$cycles + more
      took <- proc.time()[[3L]] - began
      run$seconds <- run$seconds + took
      run$pace <- c(more, took) + if (is.null(run$pace)) 0 else run$pace
      save()
    }
    if (is.null(precision)) break
    e <- largest_error(run$chains, d)
    done <- e$error <= precision || run$cycles >= most
    # (the error falls with the square root of the length; at most 1.5 times as many cycles more before the next check)
    total <- min(run$cycles * max((e$error / precision)^2, 1.25), most)
    say(sprintf("%d cycles, %s: standard error up to %.3f (%s)%s", run$cycles, time_text(run$seconds), e$error, e$what,
                if (done) "" else sprintf("; aim: %.3f, %s after %s more", precision, if (total < most) "probably" else sprintf("or the end after %d cycles,", most), time_text(time_for(total - run$cycles)))))
    if (done) break
    goal <- ceiling(min(total, 2.5 * run$cycles))
  }
  run
}

# With many genomes, a chain can stay for a long time in a tree that is clearly worse than that of another
# chain. So before the cycles that count, rounds of quick cycles: a chain that stays behind continues from the
# best one, until the chains do not find anything better. `level`: mean log-density of every chain (row) in every round (the
# log-likelihood alone would prefer trees in which the polyploids have more lineages, see Chain::density()); `moved`: how often a chain continued from the best one. `save` gets the state after every round,
# and with this `state` the search goes on. `steps`: into so many parts is a round divided, and saved after each.
joint_search <- function(quick, chains, cores, cycles, say, rounds = 20L, wait = 2L, window = 3L, state = NULL, save = function(state) NULL, steps = 1L) {
  if (is.null(state)) state <- list(chains = vector("list", chains), level = NULL, moved = 0L, round = 0L, done = FALSE)
  began <- proc.time()[[3L]]
  if (steps > 1L && is.null(state$chains[[1L]])) {
    state$chains <- par_lapply(seq_len(chains), function(i) quick(i, 1L, NULL, steps + 1L, 0), cores)
    say(sprintf("first trees of all chains: done after %s", time_text(proc.time()[[3L]] - began)))
    save(state)
  }
  while (!state$done && state$round < rounds) {
    r <- state$round + 1L
    now <- state$part
    size <- diff(round(seq(0, cycles, length.out = steps + 1L)))
    for (k in seq_len(steps)[seq_len(steps) > state_steps(state)]) {
      began <- proc.time()[[3L]]
      new <- par_lapply(seq_len(chains), function(i) if (steps > 1L) quick(i, r, (if (is.null(now)) state$chains else now)[[i]], k, size[k]) else quick(i, r, state$chains[[i]]), cores)
      now <- if (is.null(now)) new else Map(join_chains, now, new)
      if (k < steps) {
        state$part <- now
        state$step <- k
        save(state)
        say(sprintf("search for the first trees: round %d, %d of %d cycles (%s per cycle)", r, sum(size[seq_len(k)]), cycles, time_text((proc.time()[[3L]] - began) / size[k])))
      }
    }
    state$round <- r
    state$part <- state$step <- NULL
    half <- lapply(now, function(x) x$density[seq_along(x$density) > length(x$density) / 2])
    m <- vapply(half, mean, 0)
    v <- vapply(half, stats::var, 0)
    level <- state$level <- cbind(state$level, m, deparse.level = 0)
    best <- which.max(m)
    say(sprintf("search for the first trees: %d cycles, log-density %s", r * cycles, paste(sprintf("%.0f", m), collapse = ", ")))
    # (a chain that would reach the best one within three more rounds is on its way itself)
    gain <- pmax(0, m - level[, max(1L, r - 1L)])
    behind <- m < m[best] - pmax(10, 3 * sqrt(v + v[best])) & m[best] - m > 3 * gain
    if (r > 1L && any(behind)) {
      state$moved <- state$moved + sum(behind)
      now[behind] <- now[best]
    }
    state$chains <- now
    top <- apply(level, 2L, max)
    # The end: the best chain is not better than before. Or all together are not: the density of a chain varies from round
    # to round, and among many rounds, one is often a little better by chance.
    all <- colMeans(level)
    flat <- r >= 2L * window && mean(all[seq(r - window + 1L, r)]) < mean(all[seq(r - 2L * window + 1L, r - window)]) + 5
    state$done <- flat || (r > wait && !any(behind) && max(top[seq(r - wait + 1L, r)]) < max(top[seq_len(r - wait)]) + 5)
    save(state)
  }
  state
}

state_steps <- function(state) if (is.null(state$step)) 0L else state$step

time_text <- function(s) if (s < 90) sprintf("%.0f s", s) else if (s < 5400) sprintf("%.0f min", s / 60) else sprintf("%.1f h", s / 3600)

# The most uncertain of the main results: auto- or allopolyploid, every probable parent, hybrids
largest_error <- function(chains, d) {
  s <- joint_samples(chains)
  out <- list()
  add <- function(what, hit) out[[length(out) + 1L]] <<- data.frame(what = what, error = share_of(which(hit), s$chain)[2L])
  for (j in which(d$kind == 1L)) {
    add(paste(d$names[j], "auto- or allopolyploid", sep = ": "), different_parents(s, j) > 1L)
    t <- polyploid_draws(s, d, j)$table
    hits <- split(t$sample, t$label)
    for (l in names(hits)) if (length(unique(hits[[l]])) >= 0.05 * s$n) add(paste(d$names[j], l, sep = ": "), seq_len(s$n) %in% hits[[l]])
  }
  for (j in which(d$kind == 2L)) add(paste(d$names[j], "a hybrid", sep = ": "), different_parents(s, j) == 2L)
  out <- do.call(rbind, out)
  out[which.max(out$error), ]
}

# ---- from samples to probabilities ----

# One table of all lineages of all samples. `burnin`: share of every chain that
# is left out.
joint_samples <- function(chains, burnin = chain_start(lapply(chains, `[[`, "density"))) {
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
       whole = pairs_matrix("whole"), size = pairs_matrix("size"), part = pairs_matrix("part"))
}

# Which share of the chains is only the way to good trees? At least a quarter. But if a chain needed longer, its
# log-densities change with the time, or differ from those of the others, and all together are worth fewer independent draws.
# (Not the log-likelihoods: they belong to one division of the alleles, and are higher in trees with more lineages.)
# So this is the earliest start for which they are worth almost as many as for the best one (as in Chodera 2016).
chain_start <- function(density, try = seq(0.25, 0.7, 0.05), most = 1.5) {
  n <- length(density[[1L]])
  if (n < 40L || anyNA(unlist(density))) return(try[1L])
  worth <- vapply(try, function(b) {
    keep <- seq_len(n) > floor(n * b)
    independent_draws(unlist(lapply(density, function(y) y[keep])), rep(seq_along(density), each = sum(keep)))
  }, 0)
  try[which(worth * most >= max(worth))[1L]]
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
# "single": did all its lineages come from one cross, with at least one polyploid parent? Only for
#   polyploids with more than three genomes, and if the ploidies of the others allow it.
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
    # (up to three genomes, there is hardly anything left to explain after a polyploid parent)
    if (length(can) && genomes_of(d$ploidy[j]) > 3L && any(outer(d$ploidy[can], c(2L, d$ploidy[can]), one_cross, child = d$ploidy[j]))) {
      out[[length(out) + 1L]] <- list(what = "single", child = j, taxon = 0L, of = can)
    }
  }
  get <- function(x, type) vapply(out, `[[`, type, x)
  r <- data.frame(what = get("what", ""), child = get("child", 1L), taxon = get("taxon", 1L), stringsAsFactors = FALSE)
  r$of <- lapply(out, `[[`, "of")
  r
}
engine_relations <- function(r) list(unname(c(parent = 0L, origin = 1L, pair = 1L, any = 2L, single = 3L)[r$what]), r$child - 1L, lapply(r$of, function(x) x - 1L))

# Can a polyploid be a parent of another one? (the same rule as in coal_mcmc.cpp)
may_descend <- function(parent, child) {
  odd <- parent %% 2L == 1L
  uneven <- child %% 2L == 1L
  (odd & 2L * parent <= child) | (!odd & uneven & parent < 2L * child) | (!odd & !uneven & parent < child)
}

# What the engine analyses: pairs of chromosome sets, or single ones for an uneven ploidy
genomes_of <- function(ploidy) ifelse(ploidy %% 2L == 0L, ploidy %/% 2L, ploidy)

# One cross of parents with p and q chromosome sets? (the same rules as in coal_mcmc.cpp and possible_crosses())
one_cross <- function(p, q, child) {
  even <- function(x) x %% 2L == 0L
  !(p == q & p == child) & ((even(p) & even(q) & p + q == 2L * child) | (even(q) & 2L * p + q == 2L * child) | (even(p) & p + 2L * q == 2L * child) | p + q == child)
}

# A parent with an odd ploidy that did not double its chromosomes cannot be recognised
bridge_note <- function(ploidy) {
  if (!any(ploidy %% 2L == 1L)) return(NULL)
  x <- possible_crosses(ploidy)
  x <- x[!x$considered & (x$parent_1 %% 2L == 1L | x$parent_2 %% 2L == 1L), ]
  if (!nrow(x)) return(NULL)
  paste0("not every cross with an odd ploidy can be recognised: ", paste(unique(sprintf("%dx x %dx for a %dx", pmax(x$parent_1, x$parent_2), pmin(x$parent_1, x$parent_2), x$ploidy)), collapse = ", "),
         " (see `possible_crosses()`). If there was such a cross, its parents can be missed, or parent and offspring can change places: look also at `shares_lineage` in `polyploid_parents`")
}

# Everything about polyploid j in every sample
polyploid_draws <- function(s, d, j) {
  t <- s$table[s$table$species == j, , drop = FALSE]
  t$sets <- t$amount * if (d$ploidy[j] %% 2L == 0L) 2 else 1
  # the parent: a species, a relative of several species, a polyploid (with all of its
  # lineages), or a relative of several polyploids, or of a single one (twice in the text)
  u <- unique(t$direct)
  taxa <- lapply(split_ids(u), function(q) q + 1L)
  text <- vapply(taxa, function(q) if (length(q) > 1L && length(unique(q)) == 1L) paste("relative of", d$taxa[q[1L]]) else paste(sort(d$taxa[q]), collapse = " + "), "")
  k <- match(t$direct, u)
  several <- lengths(taxa)[k]
  t$label <- ifelse(several > 0L, text[k], species_text(t$diploids, d))
  t$type <- ifelse(several > 1L, "polyploids", ifelse(several == 1L, "polyploid", ifelse(grepl("+", t$diploids, fixed = TRUE), "unsampled", "species")))
  members <- lapply(stats::setNames(taxa, text)[lengths(taxa) > 1L], unique)
  list(table = t, n_parents = different_parents(s, j), members = members)
}

# Share of the samples that contain a row, with its standard error
share_of <- function(sample, chain) {
  hit <- numeric(length(chain))
  hit[sample] <- 1
  p <- mean(hit)
  c(p, if (p == 0 || p == 1) 0 else sqrt(p * (1 - p) / independent_draws(hit, chain)))
}

# How many independent draws are the samples worth? From the autocorrelation around the mean of
# all chains, so that differences between the chains count, too (Geyer 1992; Vehtari et al. 2021).
independent_draws <- function(x, chain) {
  y <- matrix(x - mean(x), ncol = length(unique(chain)))
  n <- nrow(y)
  if (n < 4L) return(length(x))
  size <- stats::nextn(2L * n)
  f <- stats::mvfft(rbind(y, matrix(0, size - n, ncol(y))))
  r <- rowSums(Re(stats::mvfft(Mod(f)^2, inverse = TRUE)))[seq_len(n)]
  if (r[1L] <= 0) return(length(x))
  r <- r / r[1L]
  k <- seq_len(n %/% 2L)
  pair <- r[2L * k - 1L] + r[2L * k]
  last <- which(pair <= 0)[1L]
  if (!is.na(last)) pair <- pair[seq_len(last - 1L)]
  pair <- cummin(pair)
  length(x) / max(1, 2 * sum(pair) - 1)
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
  found <- parent_groups(t, s$n, clades, function(hit) get(hit)[1L])
  where <- do.call(rbind, lapply(seq_along(found), function(k) {
    f <- found[[k]]
    data.frame(polyploid = name, parent = k, group = paste(sort(d$names[f$set + 1L]), collapse = " + "), species = length(f$set), probability = f$p)
  }))
  # whole combinations, with polyploids as parents
  comb <- combinations_of(t$sample, t$label, s$n)
  comb0 <- combinations_of(p0$table$sample, p0$table$label, prior$n)
  # chromosome sets from each parent, in the order of their names
  sets_of <- function(t, n) {
    k <- order(t$sample, t$label, method = "radix")
    new <- !duplicated(data.frame(t$sample, t$label)[k, ])
    unname(vapply(split(rowsum(t$sets[k], cumsum(new))[, 1L], factor(t$sample[k][new], seq_len(n))), paste, "", collapse = " + "))
  }
  sets <- sets_of(t, s$n)
  usual <- function(i) { m <- table(sets[i]); names(m)[which.max(m)] }
  scenarios <- do.call(rbind, lapply(split(seq_len(s$n), comb$text), function(i) {
    q <- get(i)
    data.frame(polyploid = name, parents = comb$text[i[1L]], sets = usual(i), probability = q[1L], error = q[2L],
               prior = prior_of(which(comb0$text == comb$text[i[1L]])))
  }))
  scenarios <- scenarios[order(-scenarios$probability, scenarios$parents), ]
  scenarios$cumulative <- cumsum(scenarios$probability)
  scenarios$cross <- crosses_of(comb$parts[match(scenarios$parents, comb$text)], scenarios$sets, j, d)
  # all crosses, with any parents of these ploidies
  way <- function(comb, sets, d) {
    key <- paste(comb$text, sets, sep = "\r")
    first <- !duplicated(key)
    crosses_of(comb$parts[first], sets[first], j, d)[match(key, key[first])]
  }
  now <- way(comb, sets, d)
  d0 <- d
  d0$members <- p0$members
  before <- way(comb0, sets_of(p0$table, prior$n), d0)
  crosses <- do.call(rbind, lapply(unique(c(now, before)), function(w) {
    i <- which(now == w)
    q <- get(i)
    most <- table(comb$text[i])
    data.frame(polyploid = name, cross = w, probability = q[1L], error = q[2L], prior = mean(before == w),
               parents = if (length(i)) names(most)[which.max(most)] else "", stringsAsFactors = FALSE)
  }))
  crosses <- crosses[order(-crosses$probability, -crosses$prior), ]
  # samples with the most probable combination, among those of the more probable type (summary_tree)
  type <- (x$n_parents > 1L) == (mean(x$n_parents > 1L) >= 0.5)
  most <- table(comb$text[type])
  best <- type & comb$text == names(most)[which.max(most)]
  # direct parents: a species or an unsampled relative, or a polyploid with all of its lineages
  links <- do.call(rbind, lapply(split(seq_len(nrow(t)), t$label), function(i) {
    q <- get(t$sample[i])
    data.frame(polyploid = name, parent = t$label[i[1L]], type = t$type[i[1L]],
               probability = q[1L], error = q[2L], prior = prior_of(p0$table$sample[p0$table$label == t$label[i[1L]]]),
               sets = sum(t$sets[i]) / length(unique(t$sample[i])))
  }))
  links <- links[order(-links$probability, links$parent), ]
  # several polyploids that are related: was the parent any of them, or their ancestor?
  families <- lapply(polyploid_families(links, x$members, d), function(set) {
    hit <- function(z) { k <- z$table$type %in% c("polyploid", "polyploids"); y <- z$table[k, ]; u <- unique(y$label); ok <- vapply(u, function(l) all(polyploid_taxa(l, z$members, d) %in% set), TRUE); y$sample[ok[match(y$label, u)]] }
    q <- get(hit(x))
    data.frame(polyploid = name, group = paste(sort(d$taxa[set]), collapse = " + "), species = length(set), probability = q[1L], error = q[2L], prior = prior_of(hit(p0)))
  })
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
               prior = if (can) mean(prior$whole[, r]) else NA_real_, part = if (can) mean(s$part[, r]) else NA_real_, shares_lineage = sh[1L])
  }))
  list(models = models, parents = parents, groups = groups, where = where, scenarios = scenarios, crosses = crosses, related = related, links = links, families = do.call(rbind, families), members = x$members,
       near = function(set) get(t$sample[inside(t, u, set)])[1L],
       descends = if (length(r <- which(d$relations$child == j & d$relations$what %in% c("any", "parent")))) mean(s$whole[, r[1L]]) else 0,
       missing = data.frame(polyploid = name, probability = missing[1L], error = missing[2L]), table = t,
       best = best, best_sets = best & sets == usual(which(best)))
}

# The species in the name of a polyploid parent: one, or those of a group (`members`, by name)
polyploid_taxa <- function(label, members, d) if (label %in% names(members)) members[[label]] else match(label, d$taxa)

# Groups of polyploids that can hardly be told apart as parents: if "P + Q" (their ancestor, or a relative) is a
# possible parent (5% or more), P and Q belong together. The rare groups of many species do not count.
polyploid_families <- function(links, members, d) {
  l <- links$parent[links$type == "polyploids" & links$probability >= 0.05]
  sets <- lapply(l, polyploid_taxa, members, d)
  out <- list()
  for (set in sets) {
    same <- vapply(out, function(o) any(o %in% set), TRUE)
    out <- c(out[!same], list(sort(unique(c(set, unlist(out[same]))))))
  }
  out
}

# The different parents of every sample as text
combinations_of <- function(sample, label, n) {
  k <- unique(data.frame(sample = sample, label = label, stringsAsFactors = FALSE))
  k <- k[order(k$sample, k$label, method = "radix"), ]
  parts <- unname(split(k$label, factor(k$sample, seq_len(n))))
  text <- vapply(parts, function(x) paste(ifelse(grepl(" + ", x, fixed = TRUE) | startsWith(x, "relative of "), paste0("(", x, ")"), x), collapse = " x "), "")
  list(text = text, parts = parts)
}

# How can polyploid j come from its parents? One text for each combination of parents (`parts`: a
# list) and chromosome sets (`sets`, such as "4 + 2", in the same order).
crosses_of <- function(parts, sets, j, d) {
  mapply(function(parts, sets) {
    p <- d$ploidy[match(match(parts, d$taxa), d$taxon)]
    p[is.na(p)] <- 2L
    for (i in which(parts %in% names(d$members))) p[i] <- min(d$ploidy[match(d$members[[parts[i]]], d$taxon)])
    cross_text(p, as.numeric(strsplit(sets, " + ", fixed = TRUE)[[1L]]), d$ploidy[j])
  }, parts, sets, USE.NAMES = FALSE)
}

# One parent after the other: the smallest group of species that contains one of the lineages with a probability of 0.9 or more.
# `t`: lineages (`sample`, and `diploids`, the closest species). Lineages in a group belong to this parent, so they do not
# count for the next one. But groups overlap: with the parents A and B of a hybrid H, one lineage is in "A + H" and the other one in "B + H", and
# both can be next to H. So a sample also counts if the groups together have more different origins than parents were found in them before.
parent_groups <- function(t, n, clades, share) {
  u <- unique(t$diploids)
  ids <- split_ids(u)
  row <- match(t$diploids, u)
  inside <- lapply(clades, function(set) vapply(ids, function(i) all(i %in% set), TRUE)[row])
  new <- !duplicated(data.frame(t$sample, row))                     # (the same origin counts once)
  count <- function(i) tabulate(t$sample[i & new], n)
  either <- function(k) Reduce(`|`, inside[k], logical(nrow(t)))
  mixed <- attr(clades, "hybrid")
  if (is.null(mixed)) mixed <- logical(length(clades))
  found <- list()
  used <- integer()
  repeat {
    best <- NULL
    for (k in setdiff(order(lengths(clades), mixed), used)) {
      size <- length(clades[[k]])
      if (!is.null(best) && size > best$size) break
      other <- used[vapply(used, function(j) any(clades[[j]] %in% clades[[k]]), TRUE)]
      hit <- count(inside[[k]] & !either(other)) > 0L | (count(inside[[k]]) > 0L & count(either(c(k, other))) > length(other))
      q <- share(which(hit))
      # (of several groups of the same size, rather one that is a clade of the diploids)
      if (q >= 0.9 && (is.null(best) || (mixed[k] == mixed[best$k] && q > best$p))) best <- list(k = k, size = size, p = q)
    }
    if (is.null(best)) break
    found[[length(found) + 1L]] <- list(set = clades[[best$k]], p = best$p)
    used <- c(used, best$k)
  }
  found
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
  several <- function(x) x[grepl("+", x, fixed = TRUE)]
  tree <- unique(c(several(names(p)), several(big)))
  more <- setdiff(hybrid_groups(s, d), tree)
  structure(c(as.list(dip), split_ids(tree), split_ids(more)), hybrid = rep(c(FALSE, TRUE), c(length(dip) + length(tree), length(more))))
}

# A possible hybrid and the species next to one of its two lineages (5% of the samples or more): a polyploid can be closest to the hybrid in some
# trees, to the other species in others, and to their ancestor in the rest, while the lineage that it comes from is always the same one.
# The same for every group with a possible hybrid that is closest to a lineage of a polyploid. (Small groups only.)
hybrid_groups <- function(s, d, least = 0.05, most = 4L) {
  two <- which(d$kind == 2L)
  two <- two[vapply(two, function(j) mean(different_parents(s, j) == 2L), 0) >= least]
  if (!length(two)) return(character())
  # (of a diploid, only the samples in which it is a hybrid)
  t <- do.call(rbind, lapply(c(two, which(d$kind == 1L)), function(j) {
    r <- unique(s$table[s$table$species == j, c("sample", "species", "diploids")])
    if (d$kind[j] == 2L) r[r$sample %in% which(different_parents(s, j) == 2L), ] else r
  }))
  p <- rowsum(rep(1 / s$n, nrow(t)), paste(t$species, t$diploids))[, 1L]
  key <- strsplit(names(p)[p >= least], " ", fixed = TRUE)
  sets <- lapply(key, function(k) { j <- as.integer(k[1L]); sort(unique(c(split_ids(k[2L])[[1L]], if (d$kind[j] == 2L) j - 1L))) })
  outside <- c(d$outgroup, d$outgroups) - 1L                       # (with several outgroups, the first one is the root)
  keep <- vapply(sets, function(i) length(i) > 1L && length(i) <= most && !any(i %in% outside) && any((i + 1L) %in% two), TRUE)
  unique(vapply(sets[keep], paste, "", collapse = "+"))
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
  out <- data.frame(species = d$names[j], hybrid = q[1L], error = q[2L], prior = length(unique(lineages(prior)$sample)) / prior$n, parents = "", probability = NA_real_, share = "", loci = "", stringsAsFactors = FALSE)
  if (!nrow(two)) return(list(table = out))
  two$text <- species_text(two$diploids, d)
  # every probable parent: closest to one of the two lineages, if it is a hybrid
  links <- do.call(rbind, lapply(split(seq_len(nrow(two)), two$text), function(i) {
    p <- share_of(two$sample[i], s$chain)
    data.frame(species = d$names[j], parent = two$text[i[1L]], type = if (grepl("+", two$diploids[i[1L]], fixed = TRUE)) "unsampled" else "species",
               probability = p[1L], error = p[2L], share = mean(two$amount[i]), stringsAsFactors = FALSE)
  }))
  links <- links[order(-links$probability, links$parent), ]
  u <- unique(two$diploids[grepl("+", two$diploids, fixed = TRUE)])
  members <- stats::setNames(lapply(split_ids(u), function(i) d$names[i + 1L]), species_text(u, d))
  two <- two[order(two$sample, two$text, method = "radix"), ]
  a <- two[c(TRUE, FALSE), ]
  b <- two[c(FALSE, TRUE), ]
  key <- paste0(a$text, "\r", b$text)
  best <- names(which.max(table(key)))
  i <- key == best
  out$parents <- paste0(a$text[i][1L], " x ", b$text[i][1L])
  out$probability <- sum(i) / s$n
  out$share <- sprintf("%.2f : %.2f", mean(a$amount[i]), mean(b$amount[i]))
  out$loci <- sprintf("%.0f : %.0f", loci_from(s, d, j, a[i, ]), loci_from(s, d, j, b[i, ]))
  list(table = out, links = links, members = members)
}

# At how many loci does at least one allele of species j come from this lineage (`t`: its rows of the table), on average?
loci_from <- function(s, d, j, t) {
  sp <- unlist(lapply(d$loci, `[[`, 1L)) + 1L
  locus <- rep(seq_along(d$loci), lengths(d$alleles))
  k <- d$kind[sp] != 0L                             # (`origin` has no plain diploids)
  own <- which(sp[k] == j)
  from <- s$origin[own, t$sample, drop = FALSE] == rep(t$source, each = length(own))
  sum(rowsum(from + 0L, locus[k][own]) > 0) / nrow(t)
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
# among those with the most probable type and parents of all polyploids (if there are any), and of these, those in
# which as many of the possible hybrids as possible have their more probable number of lineages.
# Lineages of a polyploid have no identity, so clades are compared by species.
summary_tree <- function(s, d, results, most = 400L) {
  some <- function(i) i[unique(round(seq(1, length(i), length.out = min(most, length(i)))))]
  agree <- lapply(c("best_sets", "best"), function(x) which(Reduce(`&`, lapply(results, `[[`, x))))
  agree <- c(agree[lengths(agree) > 0L], list(seq_len(s$n)))[[1L]]
  hybrids <- which(d$kind == 2L)
  if (length(hybrids)) {
    fits <- Reduce(`+`, lapply(hybrids, function(j) {
      two <- different_parents(s, j) == 2L
      if (mean(two) > 0.5) two else tabulate(s$table$sample[s$table$species == j], s$n) == 1L
    }))
    agree <- agree[fits[agree] == max(fits[agree])]
  }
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
  # every lineage of a polyploid or hybrid, with its direct parent (see polyploid_draws)
  lineage <- which(!is.na(amount))
  line <- data.frame(tip = t$tip.label[lineage], name = d$names[sp[lineage]], ploidy = d$ploidy[sp[lineage]], amount = amount[lineage], parent = "", type = "", stringsAsFactors = FALSE)
  pol <- which(d$kind == 1L)
  for (p in seq_along(pol)) {
    q <- results[[p]]$table
    q <- q[q$sample == pick[b], ]
    i <- which(sp[lineage] == pol[p])
    k <- match(slot[lineage[i]] - d$slot[pol[p]], q$source)
    line$amount[i] <- q$sets[k]; line$parent[i] <- q$label[k]; line$type[i] <- q$type[k]
  }
  t$node.label <- sprintf("%.2f", as.numeric(freq[keys[[b]]$key]))
  names(amount) <- t$tip.label
  amount <- amount[!is.na(amount)]
  if (d$root) t <- ape::drop.tip(t, "(root)")
  attr(t, "genomes") <- amount
  attr(t, "lineages") <- line
  # accessions that have a common origin in this tree: the same number
  same <- pol
  r <- d$relations
  for (o in which(r$what %in% c("origin", "pair") & lengths(r$of) == 1L)) if (s$whole[pick[b], o] == 1L) {
    x <- same[match(c(r$child[o], r$of[[o]]), pol)]
    same[same %in% x] <- min(x)
  }
  attr(t, "origins") <- stats::setNames(match(same, unique(same)), d$names[pol])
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
      e <- rowMeans(hit)
      type <- unlist(lapply(results[match(u, pol)], function(y) y$links$type[y$links$parent == l]))[1L]
      parents[[length(parents) + 1L]] <- data.frame(taxon = name, parent = l, type = type, probability = mean(hit), error = stats::sd(e) / sqrt(independent_draws(e, s$chain)),
                                                    from = min(colMeans(hit)), to = max(colMeans(hit)), all = mean(rowSums(hit) == length(u)), any = mean(rowSums(hit) > 0))
    }
  }
  parents <- do.call(rbind, parents)
  list(taxa = do.call(rbind, taxa), accessions = do.call(rbind, pairs),
       taxon_parents = parents[order(match(parents$taxon, unique(parents$taxon)), -parents$probability, parents$parent), ])
}

joint_result <- function(run, d, ctx = NULL, precision = NULL) {
  start <- chain_start(lapply(run$chains, `[[`, "density"))
  s <- joint_samples(run$chains, start)
  prior <- joint_samples(if (is.null(run$prior$loglik)) run$prior else list(run$prior), 0.05)   # (one chain, or several)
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
  hyb <- lapply(which(d$kind == 2L), function(j) hybrid_tables(s, prior, d, j))
  hybrids <- do.call(rbind, lapply(hyb, `[[`, "table"))
  hybrid_parents <- do.call(rbind, lapply(hyb, `[[`, "links"))
  rownames(hybrids) <- rownames(hybrid_parents) <- NULL
  members <- c(group_members(out, d), do.call(c, lapply(hyb, `[[`, "members")))
  acc <- accession_tables(s, prior, d, out, pol)
  rownames(acc$taxon_parents) <- NULL
  notes <- character()
  if (length(run$chains) > 1L) {
    notes <- c(notes, agreement_note(origin, part("parents"), hybrids, precision, part("links")))
  } else notes <- "only one chain: nothing is known about the sampling error"
  if (isTRUE(run$search$moved > 0)) notes <- c(notes, sprintf("in the search for the first trees, %d time(s) a chain stayed in a clearly worse tree and continued from the best one. So that the chains agree does not prove that there is no better tree: another `seed` is a good test", run$search$moved))
  if (start >= 0.5) notes <- c(notes, sprintf("at least one chain needed long to find good trees: the first %.0f%% of the cycles were not used%s", 100 * start,
                                              if (is.null(precision)) "" else ". If the errors are still large, use a larger `max_cycles`"))
  notes <- c(notes, doubtful_hybrids_note(hybrids, hybrid_parents, diploids = sum(d$kind != 1L) - 1, loci = length(d$loci)), skipped_note(lost_changes(run$chains, d$names)))
  res <- list(origin = origin, n_parents = models, parents = part("parents"), groups = part("groups"), where = part("where"),
              scenarios = part("scenarios"), crosses = part("crosses"), links = part("links"), polyploid_groups = part("families"), polyploid_parents = part("related"),
              taxa = acc$taxa, accessions = acc$accessions, taxon_parents = acc$taxon_parents,
              groups_of = members[!duplicated(names(members))], hybrids = hybrids, hybrid_parents = hybrid_parents,
              alleles = if (!is.null(ctx)) joint_alleles(s, d, ctx, out, pol), tree = summary_tree(s, d, out), notes = notes,
              start = start, loglik = split(s$loglik, s$chain), near = lapply(out, `[[`, "near"))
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

# Doubtful hybrids: few alleles from the second parent, or alleles at one or two of at least five loci (wrong branches in the gene trees can cause this); a parent that is
# only the ancestor of most of the `diploids` species (in simulations, a few old alleles at two of nine loci did this); and
# pairs of species that are parents of each other (often only one of them was a hybrid)
doubtful_hybrids_note <- function(hybrids, parents = NULL, least = 0.15, diploids = Inf, loci = 0L) {
  if (!NROW(hybrids)) return(NULL)
  share <- vapply(strsplit(hybrids$share, " : ", fixed = TRUE), function(x) if (length(x) == 2L) min(as.numeric(x)) else NA_real_, 0)
  yes <- hybrids$hybrid >= 0.5
  at <- lapply(strsplit(hybrids$loci, " : ", fixed = TRUE), as.numeric)
  at <- vapply(at, function(x) if (length(x) == 2L) min(x) else NA_real_, 0)
  i <- which(yes & (share < least | (loci >= 5L & at <= 2)))
  size <- vapply(strsplit(hybrids$parents, " x ", fixed = TRUE), function(x) max(0L, lengths(strsplit(x, " + ", fixed = TRUE))), 1L)
  deep <- setdiff(which(yes & size > diploids / 2), i)
  k <- parents[parents$type == "species" & parents$probability >= 0.5 & parents$species %in% hybrids$species[yes], c("species", "parent")]
  both <- paste(k$species, k$parent) %in% paste(k$parent, k$species) & k$species < k$parent
  c(if (length(i)) sprintf("hybrids: only few alleles come from the second parent of %s. Errors in the gene trees can cause this, so this parent is uncertain, and also whether it is a hybrid. Such an error can also give polyploids a wrong parent: compare with an analysis without it in `hybrids`",
                           paste(sprintf("%s (%.0f%%, at %.0f of %d loci)", hybrids$species[i], 100 * share[i], at[i], loci), collapse = ", ")),
    if (length(deep)) sprintf("hybrids: one parent of %s is no particular species, only an ancestor of most diploids. This can be a species that was not sampled. But a few old alleles look the same, so perhaps %s no hybrid",
                              paste(hybrids$species[deep], collapse = ", "), if (length(deep) > 1L) "they are" else "it is"),
    if (any(both)) sprintf("hybrids: each of the two is a parent of the other (%s). Perhaps only one of them is a hybrid, and the other one its parent",
                           paste(k$species[both], "and", k$parent[both], collapse = "; ")))
}

# The largest standard error
chain_error <- function(origin, parents) max(origin$error, parents$error, na.rm = TRUE)

agreement_note <- function(origin, parents, hybrids, precision = NULL, links = NULL) {
  big <- chain_error(origin, parents)
  aim <- max(0.05, 1.5 * precision)
  more <- if (is.null(precision)) "use more `cycles`" else "use a larger `max_cycles`"
  h <- hybrids[!is.na(hybrids$error) & hybrids$error > aim, ]
  # (the closest diploids can be certain, but not whether they, or a polyploid that comes from them, are the direct parents)
  l <- links[which(links$probability >= 0.05 & links$error > aim), ]
  if (NROW(l)) l <- l[order(-l$error), ]
  direct <- if (NROW(l) && l$error[1L] > big) sprintf(", and up to %.2f for the direct parents, here %s as a parent of %s", l$error[1L], l$parent[1L], l$polyploid[1L]) else ""
  c(if (big > aim) sprintf("the chains do not agree well yet (standard error up to %.2f%s): %s", big, direct, more),
    if (big <= aim && NROW(l)) sprintf("the closest diploids are clear, but the chains do not agree well yet on the direct parents of %s (standard error up to %.2f, for %s as a parent of %s). Do not take these probabilities literally: %s",
                                       paste(unique(l$polyploid), collapse = ", "), l$error[1L], l$parent[1L], l$polyploid[1L], more),
    if (NROW(h)) sprintf("hybrids: the chains do not agree well yet for %s (standard error up to %.2f): %s", paste(h$species, collapse = ", "), max(h$error), more))
}

# Fewer samples, without the origins of the alleles
thin_samples <- function(s, most) {
  pick <- unique(round(seq(1, s$n, length.out = min(most, s$n))))
  t <- s$table[s$table$sample %in% pick, ]
  t$sample <- match(t$sample, pick)
  list(table = t, n = length(pick), chain = s$chain[pick], tree = s$tree[pick], whole = s$whole[pick, , drop = FALSE],
       size = s$size[pick, , drop = FALSE], part = s$part[pick, , drop = FALSE])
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
#' numbers of alleles per species as your loci. (Every simulated data set has one chain. With more
#' than 24 polyploid genomes in total it has two, and they first search for good trees like those of
#' the real analysis.)
#'
#' The simulated gene trees have no errors, so real data need somewhat more loci. The
#' trees come from the result `x`: if this result is uncertain, some of the simulated
#' polyploids are autopolyploids and others are allopolyploids.
#'
#' This takes long: every simulated data set needs as much time as `cycles` cycles of the original
#' analysis, or more with more loci. With many alleles it can take hours, and with more than 24 polyploid genomes
#' the first trees, the search and the second chain are added for each data set. Fewer `replicates` and
#' more `cores` help; for a first impression, 4 replicates with 200 cycles are enough. The calculation
#' can also be divided: calls with other `seed`s give other data sets, so the mean of their results counts.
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
#' r <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O", cycles = 60, chains = 2,
#'   precision = NULL)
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
    chain <- if (many_genomes(y)) joint_run(y, control, 2L, 1L, prior)$chains else list(joint_call(y, control))
    lost <- max(lost_changes(chain, d$names)$lost)
    e <- joint_samples(chain)
    p <- joint_samples(list(prior), 0.05)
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

# The state of a chain (state_of() in coal_mcmc.cpp) without locus l; `n`: numbers of alleles of the loci
chain_without <- function(x, l, n) {
  x$state <- lapply(x$state, function(s) {
    s[[7L]] <- s[[7L]][-l]
    s[[8L]] <- s[[8L]][rep(seq_along(n), n) != l]
    s
  })
  x[c("step", "state")]
}

# How much does the result depend on a single locus?
# `ended`: the chains of the complete analysis. With large data, the search for good trees takes long, so
# the chains start from the trees at their end. (The first part of the cycles is not used here either.)
joint_leave_out <- function(d, control, chains, cores, all, prior, precision = NULL, most = control[["cycles"]], file = NULL, say = function(...) NULL, ended = NULL) {
  n <- length(d$loci)
  if (n < 2L) stop("`leave_out = TRUE` needs at least two loci.", call. = FALSE)
  # (only the range is of interest, so less precision is enough)
  runs <- lapply(seq_len(n), function(l) {
    say("without locus ", l, " of ", n)
    x <- d
    x$loci <- d$loci[-l]
    joint_run(x, control, chains, cores, prior, if (!is.null(precision)) 2 * precision, most, if (!is.null(file)) paste0(file, ".without", l), say,
              start = if (many_genomes(d)) lapply(ended, chain_without, l, lengths(d$alleles)))
  })
  each <- lapply(seq_len(n), function(l) {
    x <- d
    x[c("loci", "alleles", "locus")] <- lapply(d[c("loci", "alleles", "locus")], `[`, -l)
    joint_result(runs[[l]], x)
  })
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
  lost <- lost_changes(do.call(c, lapply(runs, `[[`, "chains")), d$names)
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
    r <- of(x$links)
    r <- r[r$type %in% c("polyploid", "polyploids") & r$probability >= 0.05, , drop = FALSE]
    if (nrow(r)) {
      r <- utils::head(r[order(-r$probability), ], 6L)
      ploidy <- x$origin$ploidy[match(r$parent, x$origin$polyploid)]
      cat("  polyploids as a parent:\n")
      cat(sprintf("    %-5s %s%s\n", pr(r$probability), trunc_line(r$parent, 70L),
                  ifelse(r$type == "polyploid", sprintf(" (%dx)", as.integer(ploidy)),
                         ifelse(r$parent %in% names(x$groups_of)[lengths(x$groups_of) == 1L], "  (not sampled)", "  (their ancestor, or a relative that was not sampled)"))), sep = "")
      # (the total of related polyploids, if it says more than the single lines)
      f <- if (!is.null(x$polyploid_groups)) of(x$polyploid_groups)
      for (k in seq_len(NROW(f))) {
        group <- strsplit(f$group[k], " + ", fixed = TRUE)[[1L]]
        inside <- vapply(r$parent, function(q) all((if (q %in% names(x$groups_of)) x$groups_of[[q]] else q) %in% group), TRUE)
        who <- trunc_line(paste(group, collapse = ", "), 60L)
        if (f$probability[k] > max(0, r$probability[inside]) + 0.02) cat(sprintf("    %-5s in total: %s\n", pr(f$probability[k]), if (length(group) > 1L) sprintf("one of %s, or their ancestor", who) else sprintf("%s, or a relative of it", who)), sep = "")
      }
    }
    w <- of(x$crosses)
    w <- utils::head(w[w$probability >= 0.05, , drop = FALSE], 3L)
    if (NROW(w)) {
      cat("  how it could have come about:\n")
      cat(sprintf("    %-5s %s\n", pr(w$probability), w$cross), sep = "")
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
    cat(sprintf("  %-5s %s%s\n", pr(h$hybrid), h$species, ifelse(h$hybrid >= 0.1, paste0(": ", h$parents, " (shares ", h$share, "; loci ", h$loci, ")"), "")), sep = "")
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
#'   * `"network"`: one history, the most probable species tree. The diploids are at the left, and
#'     every ploidy has a column of its own at the right, the lowest one next to the diploids. Lines lead from the
#'     parental lineages in the tree to their polyploid, and from a polyploid to those that
#'     descend from it. `"floors"` also shows the other possible histories. For other programs, save the network with
#'     `write_network(mul_to_network(x$tree, x$origin$polyploid), file)`.
#'   * `"tree"`: the same tree with every parental lineage as a tip, and the frequencies of
#'     the clades.
#'
#' All names in `"floors"` and `"network"` have their ploidy. Diploids that may be hybrids (argument `hybrids` of
#' [parent_probabilities()]) are marked there, with their probability of being a hybrid and
#' lines from their parents.
#' @param polyploid Name of one polyploid or species (default: all; for `"floors"` and
#'   `"parents"`). `"floors"` also shows the polyploids that are its parents.
#' @param by For `"floors"` and `"network"`, if there are several accessions of a species: one box per
#'   `"species"`, with the mean of the accessions, or one per `"accession"`. In the network, accessions of different
#'   origin always have different boxes.
#' @param min For `"floors"`: lines below this probability are left out. For both charts: diploids whose probability
#'   of being a hybrid is lower are not marked.
#' @param numbers For `"floors"` and `"network"`: write the probabilities on the lines? In brackets, `"floors"` has
#'   the range without any one of the loci (after `leave_out = TRUE`) or, for species with several
#'   accessions, the range of the accessions.
#' @param main Title of the charts `"floors"` and `"network"`.
#' @param ... Passed on to [graphics::plot()] (`"parents"`) or [ape::plot.phylo()] (`"tree"`).
#' @return `x`, invisibly.
#' @examples
#' ex <- read_matlab_input(
#'   system.file("extdata", "example.txt", package = "PolyploidNet"),
#'   polyploids = c(T = 4L))
#' r <- parent_probabilities(ex$trees, ex$alleles, outgroup = "O",
#'                           precision = NULL, cycles = 60, chains = 2)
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
  if (!is.numeric(min) || length(min) != 1L || !is.finite(min) || min < 0 || min > 1) stop("`min` must be a number between 0 and 1.", call. = FALSE)
  if (what == "floors") {
    draw_floors(x, by, polyploid, min, isTRUE(numbers), main)
    return(invisible(x))
  }
  if (what == "network") {
    draw_network(x, by, min, isTRUE(numbers), main)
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
