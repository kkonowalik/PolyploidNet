#' How many different parental genomes does each polyploid need?
#'
#' Analyses every polyploid (with the diploids only) with 1, 2, 3, ...
#' subgenomes and compares the extra lineages. One subgenome means that all
#' genomes come from the same parent (autopolyploidy). If a second subgenome
#' saves many extra lineages, the polyploid needs a second parent
#' (allopolyploidy), and so on.
#'
#' [infer_parents()] answers the same question with a statistical model. It finds
#' more of the close parents and says how sure the result is, so use it if you can.
#' `compare_subgenomes()` is quicker, also accepts unrooted gene trees, and makes no
#' assumptions beyond those of the published method.
#'
#' This is a useful check of every result, because the best assignment into a
#' fixed number of subgenomes also tends to pull the genomes of an
#' autopolyploid apart when its relatives diverged recently. The MUL tree then
#' shows two parents although there was only one.
#'
#' @section How much is a lot?:
#' Another subgenome can save extra lineages without another parent, because the
#' alleles of every locus are arranged so that they fit best. `another_parent`
#' is therefore `TRUE` only if both are the case:
#'
#' * `saved` is larger than `by_chance`, and
#' * `parents` names one more *different* parent. (Two genomes from the same
#'   parent that separated long ago also save extra lineages.)
#'
#' `by_chance` is a rule of thumb that was found with simulations. With *L* loci
#' that have at least two alleles of the polyploid, it is
#'
#' * *L* plus the square root of *L*, as long as there are fewer subgenomes than
#'   genomes (ploidy / 2), and
#' * 2 for the last subgenome (and any more), plus 1 for every locus with only
#'   one sequence per genome, but not more than *L*. A locus with three sequences
#'   of a tetraploid counts 0.5, one with three sequences of a triploid 0.75, and
#'   so on. Two sequences of the same genome have to stay together, which leaves
#'   less to chance.
#'
#' With `pool_accessions = TRUE` the square root of *L* is added once more in both
#' cases. The result is rounded and is never less than 2.
#'
#' In simulations with 5 to 20 loci, two sequences per diploid species, and
#' closest diploids that had split 0.5 or 1 coalescent units before, 0-9% of the
#' autopolyploids from 4x to 8x got `another_parent`, up to 11% at 3x and up to 18%
#' at 12x. The price is that a second parent can be missed, above all if the two
#' parents are close relatives and there is a single sequence per genome: only
#' 20-29% of such allotetraploids were recognised if the parents had split 0.5
#' units before, and 63-93% after 1 unit (with two sequences per genome 81-100%
#' and 96-100%). So **`FALSE` means "not shown", not "autopolyploid"**, and two
#' sequences per genome are much better than one.
#'
#' `TRUE` is wrong more often if the closest diploids are very closely related
#' (about 25% of autotetraploids with two sequences per genome if they split 0.25
#' units before) or have only one sequence each (15-28% at 0.5 units). See `docs/validation.md`, section 4, and
#' use [simulate_gene_trees()] to examine a data set like yours.
#'
#' @details
#' For high polyploids, the number of subgenomes after which there is little
#' further saving, or after which a further subgenome only goes to a parent
#' that is already there (see the column `parents`), is an estimate of the
#' number of different parents. It can be given to [assign_homoeologs()] as
#' `subgenomes`. More subgenomes can also need more extra lineages, because each
#' of them is one more tip that the gene trees have to fit.
#'
#' @param trees,alleles,outgroup As in [assign_homoeologs()].
#' @param polyploids Names of the polyploids to analyse (default: all).
#' @param k Numbers of subgenomes to try, up to the ploidy. Default: 1 to 6,
#'   but at most ploidy / 2.
#' @param ... Further arguments for [assign_homoeologs()], such as `starts`,
#'   `iterations`, `gene_trees` or `cores`.
#' @param seed Random seed; the state of R's generator is not changed.
#' @return A data frame of class `subgenome_comparison`: `polyploid`,
#'   `subgenomes`, `extra_lineages`, `saved` (compared with one subgenome
#'   less), `by_chance` (what that can save without another parent),
#'   `another_parent` (is there evidence for one more parent? see below), and
#'   `parents` (from [polyploid_origins()]).
#' @examples
#' ex <- read_matlab_input(
#'   system.file("extdata", "example.txt", package = "PolyploidNet"),
#'   polyploids = c(T = 4L))
#' compare_subgenomes(ex$trees, ex$alleles, outgroup = "O")
#' @export
compare_subgenomes <- function(trees, alleles, outgroup, polyploids = NULL, k = 1:6, ..., seed = 1L) {
  default_k <- missing(k)
  if (!is.numeric(k) || !length(k) || anyNA(k) || any(k < 1 | k %% 1 != 0)) {
    stop("`k` must be whole numbers of at least 1.", call. = FALSE)
  }
  args <- list(...)
  if (any(c("subgenomes", "method") %in% names(args)) || identical(args$engine, "phylonet")) {
    stop("`subgenomes`, `method` and engine = \"phylonet\" cannot be used here.", call. = FALSE)
  }
  opt <- run_options(args)
  opt$method <- "search"; opt$refine <- FALSE
  validate_options(outgroup, opt)
  local_seed(seed)
  sets <- as_tree_sets(trees)
  warn_gene_trees(sets, opt$gene_trees)
  ctx <- prepare_input(sets, alleles, outgroup, opt)
  all_names <- vapply(ctx$plans, `[[`, "", "name")
  if (is.null(polyploids)) polyploids <- all_names
  bad <- setdiff(polyploids, all_names)
  if (length(bad)) stop("Not a polyploid of the allele table: ", paste(bad, collapse = ", "), call. = FALSE)
  out <- rbind_all(lapply(polyploids, function(p) {
    q <- match(p, all_names)
    most <- n_subgenomes(ctx$plans[[q]]$ploidy)
    # more than ploidy / 2 only on request
    known <- ctx$tab$known[ctx$tab$species_id == ctx$plans[[q]]$sid]
    k <- k[k >= max(1L, known, na.rm = TRUE)]              # room for the known ones
    ks <- sort(unique(as.integer(k[k <= if (default_k) most else ctx$plans[[q]]$ploidy])))
    if (!length(ks)) {
      stop("`k`: ", p, " has ", max(1L, known, na.rm = TRUE), " to ", ctx$plans[[q]]$ploidy, " subgenomes.", call. = FALSE)
    }
    chance <- saved_by_chance(ctx$plans[[q]], most)
    rbind_all(lapply(ks, function(i) {
      o <- opt
      o$subgenomes <- stats::setNames(i, p)
      cx <- prepare_input(sets, alleles, outgroup, o)
      cx$plans <- cx$plans[q]                       # the other polyploids are left out
      cx$opt <- o
      r <- assign_by_search(native_setup(cx))
      or <- origins_table(r$mul_tree, stats::setNames(i, p))
      data.frame(polyploid = p, subgenomes = i, extra_lineages = r$extra_lineages,
                 by_chance = chance(i), n_parents = nrow(or),
                 parents = paste0(or$closest_diploids, ifelse(or$n_subgenomes > 1L, paste0(" (", or$n_subgenomes, "x)"), ""),
                                  collapse = "; "), stringsAsFactors = FALSE)
    }))
  }))
  saved <- c(NA, -diff(out$extra_lineages))
  saved[!duplicated(out$polyploid) | c(NA, diff(out$subgenomes)) != 1] <- NA
  more <- c(FALSE, diff(out$n_parents) > 0)
  out$by_chance[is.na(saved)] <- NA
  out <- data.frame(out[1:3], saved = saved, by_chance = out$by_chance, another_parent = saved > out$by_chance & more,
                    parents = out$parents, stringsAsFactors = FALSE)
  out$another_parent[is.na(saved)] <- NA
  structure(out, class = c("subgenome_comparison", "data.frame"))
}

# How many extra lineages can subgenome number `i` save without another parent?
# A rule of thumb from simulations (inst/scripts/simulations.R, part "chance"):
# the alleles of a locus can be arranged freely as long as a subgenome has
# several genomes, or a genome has a single sequence.
saved_by_chance <- function(pl, genomes) {
  g <- pl$groups[pl$use[vapply(pl$groups, `[[`, 1L, "locus")]]
  locus <- vapply(g, `[[`, 1L, "locus")
  n <- vapply(g, function(x) length(x$alleles), 1L)
  informative <- unique(locus)[tapply(n, factor(locus, unique(locus)), sum) >= 2L]
  loci <- length(informative)
  pooled <- length(unique(vapply(g, `[[`, "", "accession"))) > 1L
  function(i) {
    if (i < genomes) return(max(2, round(loci + (1 + pooled) * sqrt(loci))))
    free <- pmin(1, pmax(0, 2 - n / i) * if (pl$ploidy == 3L) 1.5 else 1)
    free <- tapply(free, locus, mean)[as.character(informative)]
    max(2, round(min(loci, 2 + sum(free)) + if (pooled) sqrt(loci) else 0))
  }
}

#' @export
print.subgenome_comparison <- function(x, ...) {
  d <- as.data.frame(x)
  if (!nrow(d) || !all(c("polyploid", "subgenomes", "extra_lineages", "saved", "by_chance", "another_parent", "parents") %in% names(d))) {
    print.data.frame(d, row.names = FALSE)               # only some of the columns
    return(invisible(x))
  }
  parents <- d$parents
  for (i in c("extra_lineages", "saved", "by_chance")) d[[i]] <- ifelse(is.na(d[[i]]), "", fmt_num(d[[i]]))
  d$another_parent <- ifelse(is.na(d$another_parent), "", ifelse(d$another_parent, "yes", "not shown"))
  d$parents <- NULL
  print.data.frame(d, row.names = FALSE, right = FALSE)
  cat("\nParents:\n")
  cat(strwrap(paste0(d$polyploid, ", ", d$subgenomes, ": ", parents), width = getOption("width"), indent = 1, exdent = 5), sep = "\n")
  cat("\n")
  cat(strwrap(paste("`saved`: extra lineages saved by one more subgenome; about `by_chance` can be saved without",
                    "another parent. `another_parent`: more was saved, and a different parent is named (a rule of thumb,",
                    "see ?compare_subgenomes)."), width = min(80, getOption("width"))), sep = "\n")
  invisible(x)
}

#' Plot a comparison of subgenome numbers
#'
#' @param x A [compare_subgenomes()] result.
#' @param ... Passed to [graphics::matplot()].
#' @return `x`, invisibly.
#' @export
plot.subgenome_comparison <- function(x, ...) {
  polys <- unique(x$polyploid)
  ks <- sort(unique(x$subgenomes))
  m <- matrix(NA_real_, length(ks), length(polys), dimnames = list(NULL, polys))
  m[cbind(match(x$subgenomes, ks), match(x$polyploid, polys))] <- x$extra_lineages
  col <- grDevices::hcl.colors(length(polys), "Dark 3")
  args <- list(...)
  def <- list(type = "b", pch = 19, lty = 1, col = col, xlab = "number of subgenomes",
              ylab = "extra lineages", xaxt = "n")
  do.call(graphics::matplot, c(list(ks, m), args, def[setdiff(names(def), names(args))]))
  if (!"xaxt" %in% names(args)) graphics::axis(1, at = ks)
  if (length(polys) > 1L) graphics::legend("topright", legend = polys, col = col, pch = 19, bty = "n")
  invisible(x)
}
