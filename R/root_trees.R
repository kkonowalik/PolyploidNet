#' Root gene trees on an outgroup species
#'
#' MrBayes and similar programs write unrooted trees, but PhyloNet treats every
#' gene tree as rooted, so unrooted trees give misleading scores. This roots
#' every gene tree on the alleles of the outgroup species. Polytomies are never
#' resolved, apart from the new root, which is always bifurcating.
#'
#' For each locus the outgroup alleles present in that tree are found.
#' If they form a monophyletic group the tree is rooted on that clade
#' (`"outgroup clade"`). If they are not monophyletic the tree is rooted on the
#' first outgroup allele in table order (`"first outgroup allele"`), and if no
#' outgroup allele is present, or all the tips are outgroup alleles, the tree is left unchanged (`"not rooted"`). A
#' message lists the loci not rooted on the full outgroup clade. Branch lengths
#' are kept.
#'
#' @param trees Gene trees (see [read_gene_trees()]).
#' @param alleles An [allele_table()].
#' @param outgroup Name of the outgroup species (one diploid species in the
#'   `species` column of the table).
#' @return A `multiPhylo` of the rooted trees with the names of `trees`, and an
#'   attribute `"rooting"`: a `data.frame` with columns `locus`, `method` and
#'   `tips` (the outgroup alleles used, comma-separated).
#' @export
root_gene_trees <- function(trees, alleles, outgroup) {
  if (!is.character(outgroup) || length(outgroup) != 1L || is.na(outgroup)) {
    stop("`outgroup` must be a single species name (character(1))", call. = FALSE)
  }
  trees <- read_gene_trees(trees)
  a <- as.data.frame(alleles, stringsAsFactors = FALSE)
  if (!outgroup %in% a$species) {
    stop("outgroup is not a species in the allele table: ", outgroup, call. = FALSE)
  }
  out <- vector("list", length(trees))
  method <- character(length(trees)); tips <- character(length(trees))
  for (i in seq_along(trees)) {
    tr <- trees[[i]]; l <- names(trees)[i]
    og <- unique(a$allele[a$locus == l & a$species == outgroup])
    og <- og[og %in% tr$tip.label]
    if (!length(og) || length(og) == ape::Ntip(tr)) {
      out[[i]] <- tr; method[i] <- "not rooted"
    } else {
      mono <- length(og) == 1L || ape::is.monophyletic(tr, og, reroot = TRUE)
      use <- if (mono) og else og[1L]
      out[[i]] <- ape::root(tr, outgroup = use, resolve.root = TRUE,
                            edgelabel = TRUE)
      method[i] <- if (mono) "outgroup clade" else "first outgroup allele"
      tips[i] <- paste(use, collapse = ", ")
    }
  }
  names(out) <- names(trees)
  rooting <- data.frame(locus = names(trees), method = method, tips = tips,
                        stringsAsFactors = FALSE)
  bad <- rooting$method != "outgroup clade"
  if (any(bad)) {
    message("Not rooted on the full outgroup clade (", sum(bad), " of ", nrow(rooting),
            " loci): ",
            paste0(rooting$locus[bad], " (", rooting$method[bad], ")", collapse = ", "))
  }
  structure(out, class = "multiPhylo", rooting = rooting)
}

# Root the MUL tree on the outgroup. If that fails (e.g. the outgroup is not
# monophyletic in the MUL tree), warn and root on outgroup[1]; if that fails
# too, warn and keep PhyloNet's rooting. Never throws the result away.
root_mul_tree <- function(tree, outgroup) {
  try_root <- function(og) {
    tryCatch(ape::root(tree, og, resolve.root = TRUE), error = function(e) e)
  }
  out <- try_root(outgroup)
  if (!inherits(out, "error")) return(out)
  og <- paste(outgroup, collapse = ", ")
  msg <- conditionMessage(out)
  if (length(outgroup) > 1L) {
    out1 <- try_root(outgroup[1L])
    if (!inherits(out1, "error")) {
      warning("The MUL tree could not be rooted on the outgroup (", og, "): ", msg,
              ". It was rooted on ", outgroup[1L], " instead.", call. = FALSE)
      return(out1)
    }
    og <- paste0(og, " or on ", outgroup[1L])
    msg <- conditionMessage(out1)
  }
  warning("The MUL tree could not be rooted on the outgroup (", og, "): ", msg,
          ". It keeps PhyloNet's rooting.", call. = FALSE)
  tree
}
