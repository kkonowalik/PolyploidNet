# Which crosses can give a polyploid of a certain ploidy?

#' All crosses that can give a polyploid
#'
#' Lists for every ploidy level in your data all crosses of two parents with other ploidies
#' in your data from which it can come in one step. [parent_probabilities()] takes all of them into
#' account (and also origins in several steps), and gives their probabilities in the table `crosses` of its result.
#'
#' A parent with an even ploidy normally gives half of its chromosome sets (a reduced gamete). It can also give all of
#' them (an unreduced gamete). A parent with an odd ploidy has no regular reduced
#' gametes. The hybrid can double its chromosomes, which has the same result as two unreduced gametes.
#' So there are three ways to get from two parents with a and b chromosome sets to their offspring:
#' * `"cross"`: (a + b) / 2, e.g. 4x and 2x give 3x;
#' * `"cross, one unreduced gamete"`: a + b / 2, e.g. 6x and 4x give 8x;
#' * `"cross and doubling, or two unreduced gametes"`: a + b, e.g. 4x and 2x give 6x.
#'
#' If both parents have the same ploidy, they can be different species (the offspring is
#' an allopolyploid) or the same (an autopolyploid).
#'
#' @param ploidy The ploidy levels in the data, e.g. `c(2, 4, 6)`, or an allele table with a column `ploidy`.
#'   Diploids are always added.
#' @param of Show only the crosses that give these ploidy levels (default: all of the polyploids).
#' @return A data frame with one row per cross: `ploidy` of the offspring, the ploidies of the parents
#'   (`parent_1`, `parent_2`), how many chromosome sets come from each (`sets_1`, `sets_2`), and `how`. `considered` is
#'   `FALSE` for crosses that [parent_probabilities()] cannot recognise, see below.
#'
#' @section Crosses that are not considered:
#' In polyploids with an even ploidy, [parent_probabilities()] analyses pairs of chromosome sets, because every parent
#' normally gives at least two similar ones. So it does not count these plants as a parent:
#' * a parent with an odd ploidy, if the offspring has less than twice as many chromosome sets: a triploid is a
#'   possible parent of a hexaploid or a heptaploid, but not of a tetraploid ("triploid bridge", 3x and 2x give 4x)
#'   or a pentaploid;
#' * a parent with the same ploidy as its even offspring, or a higher one, such as 8x and 4x that give 6x, or a 4x that
#'   crosses with a diploid and has 4x offspring again.
#'
#' The result can be misleading if there was such a cross. The column `shares_lineage` of the table
#' `polyploid_parents` shows whether the two plants have a parental lineage in common. But the other parent can be
#' missed if it gave a single chromosome set, like the diploid in the triploid bridge. And the
#' direction can look reversed: the tetraploid as a parent of the triploid, because this is possible, too.
#'
#' There is a similar limit if an allopolyploid gives only one chromosome set from each of its own parents: an
#' allotetraploid with the genomes A and B gives one of each in the cross 6x (unreduced) with 4x, and the 8x
#' has no pair of either. Then usually only one of the two is found, and the column `part` of
#' `polyploid_parents` is higher than `parent`.
#' @seealso [parent_probabilities()]
#' @examples
#' possible_crosses(c(2, 4, 6, 8))
#' # a 22x, if there are also 10x and 12x plants
#' possible_crosses(c(2, 4, 6, 8, 10, 12, 22), of = 22)
#' @export
possible_crosses <- function(ploidy, of = NULL) {
  if (is.data.frame(ploidy)) {
    if (is.null(ploidy$ploidy)) stop("The table has no column `ploidy`.", call. = FALSE)
    ploidy <- ploidy$ploidy
  }
  whole <- function(x) is.numeric(x) && length(x) && all(is.finite(x) & x >= 2 & x %% 1 == 0)
  if (!whole(ploidy)) stop("`ploidy` must be whole numbers of at least 2, or an allele table.", call. = FALSE)
  if (!is.null(of) && !whole(of)) stop("`of` must be whole numbers of at least 2.", call. = FALSE)
  level <- sort(unique(as.integer(c(2, ploidy))))
  if (is.null(of)) of <- level[level > 2L]
  p <- expand.grid(parent_2 = level, parent_1 = level)[2:1]
  even <- function(x) x %% 2L == 0L
  ways <- rbind(data.frame(p, sets_1 = p$parent_1 / 2, sets_2 = p$parent_2 / 2, way = 1L)[even(p$parent_1) & even(p$parent_2) & p$parent_1 >= p$parent_2, ],
                data.frame(p, sets_1 = as.numeric(p$parent_1), sets_2 = p$parent_2 / 2, way = 2L)[even(p$parent_2), ],
                data.frame(p, sets_1 = as.numeric(p$parent_1), sets_2 = as.numeric(p$parent_2), way = 3L)[p$parent_1 >= p$parent_2, ])
  out <- do.call(rbind, lapply(sort(unique(as.integer(of))), function(x) {
    w <- ways[ways$sets_1 + ways$sets_2 == x & !(ways$parent_1 == x & ways$parent_2 == x), ]
    if (!nrow(w)) return(NULL)
    data.frame(ploidy = x, w[c("parent_1", "parent_2", "sets_1", "sets_2")], how = cross_ways[w$way],
               considered = may_give(w$parent_1, x) & may_give(w$parent_2, x), stringsAsFactors = FALSE)
  }))
  if (is.null(out)) {
    out <- data.frame(ploidy = integer(), parent_1 = integer(), parent_2 = integer(), sets_1 = numeric(), sets_2 = numeric(), how = character(), considered = logical())
  }
  out <- out[order(out$ploidy, match(out$how, cross_ways), -out$parent_1), ]
  rownames(out) <- NULL
  out
}

cross_ways <- c("cross", "cross, one unreduced gamete", "cross and doubling, or two unreduced gametes")

# (diploids can be the parents of everything, see may_descend)
may_give <- function(parent, child) parent == 2L | may_descend(as.integer(parent), as.integer(child))

# One step from parents with these ploidies, which gave these numbers of chromosome sets, to
# a polyploid with `ploidy` sets? As text for the tables of parent_probabilities().
cross_text <- function(parents, sets, ploidy) {
  x <- function(p) paste0(p, "x")
  if (length(parents) > 2L) return(paste0("several steps: ", length(parents), " parents"))
  if (length(parents) == 1L) {
    p <- parents
    if (2L * p == ploidy) return(paste(x(p), "doubled"))
    if (3L * p == 2L * ploidy) return(paste0(x(p), " x ", x(p), ", one unreduced gamete"))
    if (p > ploidy && p < 2L * ploidy) return(paste0(x(p), " x ", x(2L * ploidy - p)))
    if (p == ploidy) return("the same ploidy")
    return(paste("several steps from", x(p)))
  }
  o <- order(-parents, -sets)
  a <- parents[o[1L]]; b <- parents[o[2L]]
  sa <- sets[o[1L]]; sb <- sets[o[2L]]
  name <- paste(x(a), "x", x(b))
  even <- c(a, b) %% 2L == 0L
  if (all(even) && sa == a / 2 && sb == b / 2) return(name)
  if ((even[2L] && sa == a && sb == b / 2) || (even[1L] && sa == a / 2 && sb == b)) return(paste0(name, ", one unreduced gamete"))
  if (sa == a && sb == b) return(paste0(name, ", and doubling"))
  # (the parents fit, but not the numbers of chromosome sets)
  paste("several steps from", x(a), "and", x(b))
}
