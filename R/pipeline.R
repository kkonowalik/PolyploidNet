#' Assign polyploid alleles to parental subgenomes
#'
#' For every polyploid, finds the assignment of its alleles to pseudo-diploid
#' subgenomes `<accession>_1 ... <accession>_p` (p = ploidy / 2) that needs the
#' fewest extra lineages (deep coalescences) on the best species tree, and
#' builds the multilabelled (MUL) species tree of all taxa and subgenomes.
#'
#' @section Methods:
#' * `"permutation"` is the published method (Oberprieler et al. 2017). Each
#'   polyploid is analysed with the diploids only. Step 1 chooses, at every
#'   locus with at least two alleles, the split of the alleles into pairs with
#'   the fewest extra lineages. Step 2 tries every way of matching those pairs
#'   across loci. The number of candidates in step 2 is `(p!)^(loci - 1)`, so
#'   this is feasible up to hexaploids or octoploids with few loci.
#' * `"search"` looks for the best assignment directly. For a fixed tree the
#'   best assignment can be found for each locus on its own, so the search
#'   alternates between the assignment and the tree, tries every other position
#'   of every subgenome in the tree, and repeats this from several starting
#'   points and after random changes. It considers pairs and their matching
#'   across loci together, so it can find better solutions than the two
#'   separate steps, and it works for high ploidies (a 22x with ten loci takes less than a minute). The
#'   polyploids are first analysed one by one and then improved together
#'   (`refine`).
#' * `"auto"` (default) uses `"permutation"` if it needs at most `max_runs`
#'   candidates and none of the search-only options is set, otherwise
#'   `"search"`.
#'
#' @section Known subgenomes:
#' Sometimes other data already show which alleles belong to the same
#' subgenome: a phased genome assembly, subgenome-specific repeats or k-mers,
#' in-situ hybridisation, or linkage. Add a column `subgenome` to the allele
#' table with any name (e.g. `"A"`, `"B"`) for these alleles and leave the others
#' empty (`NA`). Alleles of a polyploid with the same name are then kept in the
#' same subgenome at all loci, and alleles with different names in different
#' ones; the first name in the table becomes subgenome 1. This uses the search
#' method.
#'
#' @section Engines:
#' `"native"` (default) is the MDC search built into this package; it needs
#' neither Java nor PhyloNet. It counts extra lineages exactly as PhyloNet
#' does, but searches more thoroughly: up to 12 taxa (16 for the final tree)
#' it finds the optimum with certainty, above that by a heuristic with
#' restarts. The outgroup is kept at the root during the search, so a score
#' can be higher than PhyloNet's, whose best tree may be rooted elsewhere.
#' `"phylonet"` runs PhyloNet's `Infer_ST_MDC`, as the original scripts did,
#' and reproduces the published results; its default search often misses the
#' best tree when there are more than about ten taxa or polytomies. It
#' supports the permutation method only.
#'
#' @section Details of the permutation method:
#' Assignments that differ only by where the empty pairs go (a locus with
#' fewer alleles than the ploidy) are the same and are tried once. Ties are
#' broken in the order of the original MATLAB scripts: in step 1 the
#' candidates of a locus are sorted by their mapping strings (C locale), and
#' in step 2 the loci with at least two alleles come first, then those with
#' one; the first locus is fixed, the second varies fastest, and the
#' permutations come identity first, then lexicographic. `step2$assignment`
#' gives the permutation of every other locus in that order (`"g2=21"`: at g2
#' subgenome 1 gets pair 2; with `ties = "all"`, `"g2=3|21"` also names the
#' step-1 candidate).
#'
#' A locus where only one tip is left once the other polyploids are removed
#' cannot say anything; a lone allele there goes to the first subgenome
#' untested, which is reported in `notes`.
#'
#' @param trees Gene trees, one per locus (anything accepted by
#'   [read_gene_trees()]), or several per locus as a [tree_sets()] object (see
#'   `sets`).
#' @param alleles An [allele_table()] describing every tip. Ploidies above 2
#'   are polyploids. An odd ploidy is treated like the next even one with one
#'   allele missing: a triploid has two subgenomes, one of which has a single
#'   allele per locus.
#' @param outgroup Diploid species name(s) used to root the MUL tree. Several
#'   names are forced to be a clade by the built-in engine.
#' @param method,engine See the sections below.
#' @param gene_trees `"rooted"`: use the roots of the gene trees (see
#'   [root_gene_trees()]). `"unrooted"`: ignore them; every gene tree gets the
#'   root that fits the species tree best (built-in engine only).
#' @param sets With several trees per locus: `"average"` minimises the mean
#'   number of extra lineages over the trees of each locus (suited to
#'   posterior samples); `"best"` lets every locus use whichever of its trees
#'   fits best (suited to equally parsimonious trees; uses the search
#'   method). For support values see [homoeolog_support()].
#' @param ties `"first"` keeps the first of several equally good assignments
#'   and reports the number; `"all"` follows all of them (up to `max_ties`) to
#'   the final MUL tree and keeps the best.
#' @param subgenomes Optional named integer vector: another number of
#'   subgenomes than ploidy / 2 for some polyploids. A smaller one, e.g.
#'   `c(Lac22x = 4)`, is for high polyploids in which several genomes come from
#'   the same parent; a subgenome may then hold more than two alleles per
#'   locus. A larger one (at most the ploidy) is for crosses between ploidies,
#'   in which some genomes are present only once: a triploid with the genomes
#'   ABC needs three subgenomes, a hexaploid AABBCD four. Uses the search
#'   method. The result of [infer_parents()] can be given here, too: every
#'   polyploid in it gets one subgenome per parent.
#' @param pool_accessions If `TRUE`, polyploid accessions with the same
#'   `species` in the allele table are analysed together and share their
#'   subgenomes, `<species>_1 ...`. Uses the search method. By default every
#'   polyploid accession is analysed on its own and its `species` is ignored. Can also be the names
#'   of the species whose accessions are pooled. Accessions with different ploidies are never pooled:
#'   a species with several ploidies becomes `<species> 4x`, `<species> 6x`, ...
#' @param refine Improve the assignments of all polyploids together on the
#'   full tree? Default: only for the search method.
#' @param starts,iterations Search effort: number of independent starts, and
#'   of random changes tried after each.
#' @param max_runs Largest number of candidates (steps 1 and 2) for the
#'   permutation method.
#' @param max_ties Largest number of equally good assignments kept.
#' @param cores Number of processor cores.
#' @param seed Random seed of the search; the result is reproducible. The
#'   state of R's random number generator is not changed. `NULL`: use it.
#' @param branch_lengths PhyloNet engine only: use the gene-tree branch lengths
#'   (`Infer_ST_MDC_Time`); every tree must have them.
#' @param jar,workdir,keep_files PhyloNet engine only: the jar (see
#'   [phylonet_jar()]), the folder for the NEXUS files, and whether to keep
#'   them.
#' @return An object of class `polyploid_mdc`, a list with
#'   * `pairings`: the alleles of every subgenome per accession and locus;
#'   * `step1`, `step2`: every candidate of the permutation method with its
#'     score (empty data frames for the search method);
#'   * `search`: for the search method, one row per polyploid: best score,
#'     number of starts, how many of them reached the best score, and the
#'     number of different equally good assignments (`NULL` otherwise). If only
#'     few starts reach the best score, increase `starts` and `iterations`;
#'   * `ties`: where several candidates were equally good;
#'   * `mul_tree`: the rooted MUL tree; its branch lengths are the extra
#'     lineages of each branch;
#'   * `equal_trees`, `consensus_tree`: all equally good MUL trees that were
#'     found (at most 100 per assignment) and their strict consensus;
#'   * `extra_lineages`: the score of `mul_tree`;
#'   * `phylonet_extra_lineages` (PhyloNet engine only): PhyloNet's score for
#'     its own rooting of the same tree;
#'   * `notes` and `settings`.
#' @seealso [homoeolog_support()] for support values, [polyploid_origins()] and
#'   [mul_to_network()] for the interpretation of the MUL tree.
#' @examples
#' ex <- read_matlab_input(
#'   system.file("extdata", "example.txt", package = "PolyploidNet"),
#'   polyploids = c(T = 4L))
#' res <- assign_homoeologs(ex$trees, ex$alleles, outgroup = "O")
#' res
#' @export
assign_homoeologs <- function(trees, alleles, outgroup,
                              method = c("auto", "permutation", "search"),
                              engine = c("native", "phylonet"),
                              gene_trees = c("rooted", "unrooted"),
                              sets = c("average", "best"),
                              ties = c("first", "all"),
                              subgenomes = NULL, pool_accessions = FALSE,
                              refine = NULL, starts = 10L, iterations = 20L,
                              max_runs = 1e5, max_ties = 100L, cores = 1L, seed = 1L,
                              branch_lengths = FALSE, jar = NULL,
                              workdir = tempfile("polyploidnet_"),
                              keep_files = FALSE) {
  cl <- match.call()
  opt <- list(method = match.arg(method), engine = match.arg(engine),
              gene_trees = match.arg(gene_trees), sets = match.arg(sets),
              ties = match.arg(ties), subgenomes = subgenome_numbers(subgenomes),
              pool_accessions = pool_accessions, refine = refine, starts = starts,
              iterations = iterations, max_runs = max_runs, max_ties = max_ties,
              cores = cores, branch_lengths = branch_lengths, jar = jar,
              workdir = workdir, keep_files = keep_files)
  validate_options(outgroup, opt)
  local_seed(seed)
  trees <- as_tree_sets(trees)
  warn_gene_trees(trees, opt$gene_trees)
  run_assignment(trees, alleles, outgroup, opt, cl)
}

# The analysis itself. `weights`: optional named weights of the loci (used by
# homoeolog_support() for the bootstrap over loci).
run_assignment <- function(trees, alleles, outgroup, opt, cl = NULL, weights = NULL) {
  ctx <- prepare_input(trees, alleles, outgroup, opt, weights)
  search_only <- c(
    if (!isFALSE(opt$pool_accessions)) "pool_accessions",
    if (length(opt$subgenomes)) "subgenomes",
    if (!all(is.na(ctx$tab$known))) "known subgenomes (column `subgenome` of the allele table)",
    if (ctx$sets == "best") "sets = \"best\"")
  if (opt$engine == "phylonet") {
    no <- c(if (opt$method == "search") "method = \"search\"", search_only,
            if (opt$gene_trees == "unrooted") "gene_trees = \"unrooted\"",
            if (opt$ties == "all") "ties = \"all\"", if (isTRUE(opt$refine)) "refine = TRUE",
            if (any(lengths(ctx$sets_by_locus) > 1L)) "several trees per locus",
            if (!is.null(weights)) "locus weights")
    if (length(no)) {
      stop("engine = \"phylonet\" does not support ", paste(no, collapse = ", "),
           "; use engine = \"native\".", call. = FALSE)
    }
    opt$method <- "permutation"
  }
  if (opt$method == "permutation" && length(search_only)) {
    stop("method = \"permutation\" does not support ", paste(search_only, collapse = ", "),
         "; use method = \"search\".", call. = FALSE)
  }

  n_runs <- if (length(search_only)) Inf else count_candidates(ctx)
  if (opt$method == "auto") opt$method <- if (n_runs <= opt$max_runs) "permutation" else "search"
  if (opt$method == "permutation" && n_runs > opt$max_runs) {
    stop("This analysis needs ", format_run_count(n_runs),
         if (opt$engine == "phylonet") " PhyloNet runs" else " candidate assignments",
         " (steps 1 and 2), more than max_runs = ", format(opt$max_runs, scientific = FALSE),
         ". Use method = \"search\", fewer loci, or a larger max_runs.", call. = FALSE)
  }
  if (is.null(opt$refine)) opt$refine <- opt$method == "search"
  ctx$opt <- opt

  if (opt$engine == "phylonet") {
    ctx <- phylonet_setup(ctx)
    on.exit(ctx$cleanup(), add = TRUE)
  } else {
    ctx <- native_setup(ctx, weights)
  }
  out <- if (opt$method == "search") assign_by_search(ctx) else assign_by_permutation(ctx)
  out$settings <- c(
    list(method = opt$method, engine = opt$engine, gene_trees = opt$gene_trees,
         trees_per_locus = stats::setNames(lengths(ctx$sets_by_locus), ctx$loci), sets = ctx$sets,
         ties = opt$ties, refine = opt$refine, outgroup = outgroup,
         n_subgenomes = stats::setNames(vapply(ctx$plans, `[[`, 1L, "p"),
                                        vapply(ctx$plans, `[[`, "", "name")),
         ploidy = stats::setNames(vapply(ctx$plans, `[[`, 1L, "ploidy"), vapply(ctx$plans, `[[`, "", "name")),
         options = opt[c("sets", "subgenomes", "pool_accessions", "starts", "iterations", "max_ties")]),
    if (opt$method == "search") list(starts = opt$starts, iterations = opt$iterations),
    if (opt$engine == "phylonet") list(command = ctx$cmd, branch_lengths = opt$branch_lengths,
                                       phylonet_version = ctx$version, jar = ctx$jar),
    list(call = cl))
  structure(out, class = "polyploid_mdc")
}

# All options of assign_homoeologs() with `args` replacing the defaults, for
# functions that pass `...` on.
run_options <- function(args) {
  f <- formals(assign_homoeologs)
  pick <- function(x) if (is.call(f[[x]])) eval(f[[x]]) else f[[x]]
  o <- lapply(stats::setNames(nm = setdiff(names(f), c("trees", "alleles", "outgroup", "seed"))), pick)
  unknown <- setdiff(names(args), names(o))
  if (length(unknown) || (length(args) && is.null(names(args)))) {
    stop("Unknown argument(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  o[names(args)] <- args
  o$subgenomes <- subgenome_numbers(o$subgenomes)
  for (x in c("method", "engine", "gene_trees", "sets", "ties")) {
    o[[x]] <- match.arg(o[[x]], eval(f[[x]]))
  }
  o
}

# One subgenome per parent, if the argument is a result of infer_parents()
subgenome_numbers <- function(x) {
  if (!inherits(x, "parent_inference")) return(x)
  p <- unique(x$parents$polyploid)
  stats::setNames(as.integer(table(factor(x$parents$polyploid, p))), p)
}

validate_options <- function(outgroup, o) {
  flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  count <- function(x, min = 1) is.numeric(x) && length(x) == 1L && !is.na(x) && x >= min
  if (!is.character(outgroup) || length(outgroup) < 1L || anyNA(outgroup)) {
    stop("`outgroup` must be a character vector of species names.", call. = FALSE)
  }
  if (!flag(o$pool_accessions) && !(is.character(o$pool_accessions) && !anyNA(o$pool_accessions))) {
    stop("`pool_accessions` must be TRUE, FALSE or names of polyploid species.", call. = FALSE)
  }
  for (a in c("branch_lengths", "keep_files")) {
    if (!flag(o[[a]])) stop("`", a, "` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(o$refine) && !flag(o$refine)) stop("`refine` must be TRUE, FALSE or NULL.", call. = FALSE)
  for (a in c("max_runs", "max_ties", "starts", "cores")) {
    if (!count(o[[a]])) stop("`", a, "` must be a positive number.", call. = FALSE)
  }
  if (!count(o$iterations, 0)) stop("`iterations` must be 0 or more.", call. = FALSE)
  if (!is.character(o$workdir) || length(o$workdir) != 1L || is.na(o$workdir) || !nzchar(o$workdir)) {
    stop("`workdir` must be a folder path.", call. = FALSE)
  }
  if (o$branch_lengths && o$engine != "phylonet") {
    stop("branch_lengths = TRUE (Infer_ST_MDC_Time) needs engine = \"phylonet\".", call. = FALSE)
  }
  s <- o$subgenomes
  if (!is.null(s) && (!is.numeric(s) || is.null(names(s)) || anyNA(s) || any(s < 1 | s %% 1 != 0) ||
                      anyDuplicated(names(s)))) {
    stop("`subgenomes` must be a named vector of whole numbers, e.g. c(Acc1 = 4).", call. = FALSE)
  }
}

# Use `seed` for the caller's random numbers and restore the generator when
# the caller exits.
local_seed <- function(seed, frame = parent.frame()) {
  if (is.null(seed)) return(invisible())
  env <- globalenv()
  old <- if (exists(".Random.seed", env, inherits = FALSE)) get(".Random.seed", env) else NULL
  kind <- RNGkind()
  restore <- function() {
    if (is.null(old)) {
      suppressWarnings(RNGkind(kind[1L], kind[2L], kind[3L]))
      if (exists(".Random.seed", env, inherits = FALSE)) rm(".Random.seed", envir = env)
    } else assign(".Random.seed", old, envir = env)
  }
  do.call(on.exit, list(as.call(list(restore)), add = TRUE), envir = frame)
  # R's default generator, whatever the user has chosen
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
}

format_run_count <- function(n) {
  if (!is.finite(n)) return("far too many")
  format(n, big.mark = ",", scientific = n >= 1e15)
}

# lapply() on several cores: forked processes, or a socket cluster on Windows.
par_lapply <- function(x, fun, cores = 1L, ...) {
  cores <- min(as.integer(cores), length(x))
  if (cores <= 1L) return(lapply(x, fun, ...))
  if (.Platform$OS.type == "windows") {
    cl <- parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    return(parallel::parLapplyLB(cl, x, fun, ...))
  }
  out <- parallel::mclapply(x, fun, ..., mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(out, function(r) inherits(r, "try-error") || is.null(r), TRUE)
  if (any(bad)) {
    e <- out[[which(bad)[1L]]]
    stop("A parallel process failed: ", if (is.null(e)) "it was stopped" else trimws(e), call. = FALSE)
  }
  out
}
