#' Read gene trees
#'
#' @param x A named character vector of file paths (Newick or NEXUS) or Newick
#'   strings (an element starting with `(` is taken as Newick text), a `phylo`,
#'   or a `multiPhylo`. Names are locus names; unnamed trees become `g1..gk`.
#' @return A `multiPhylo` whose `names()` are the locus names.
#' @export
read_gene_trees <- function(x) {
  trees <- list()
  nms <- character()
  add <- function(tr_list, nm) {
    trees <<- c(trees, tr_list)
    nms <<- c(nms, nm)
  }
  if (inherits(x, "phylo")) {
    x <- structure(list(x), class = "multiPhylo")
  }
  if (inherits(x, "multiPhylo")) {
    nm <- names(x)
    if (is.null(nm)) nm <- rep("", length(x))
    add(unclass(x), nm)
  } else if (is.character(x)) {
    inn <- names(x)
    if (is.null(inn)) inn <- rep("", length(x))
    for (i in seq_along(x)) {
      el <- trimws(x[[i]])
      if (startsWith(el, "(")) {
        tr <- ape::read.tree(text = el)
      } else {
        if (!file.exists(el)) stop("file not found: ", el, call. = FALSE)
        first <- readLines(el, n = 1L, warn = FALSE)
        if (length(first) && startsWith(toupper(trimws(first)), "#NEXUS")) {
          tr <- ape::read.nexus(el)
        } else {
          tr <- ape::read.tree(el)
        }
      }
      if (inherits(tr, "phylo")) tr <- list(tr)
      tr_names <- names(tr)
      tr <- unclass(tr)
      k <- length(tr)
      nm <- if (nzchar(inn[i])) {
        if (k == 1L) inn[i] else if (!is.null(tr_names)) tr_names
        else paste0(inn[i], "_", seq_len(k))
      } else if (!is.null(tr_names)) tr_names else rep("", k)
      add(tr, nm)
    }
  } else {
    stop("`x` must be a character vector, a phylo or a multiPhylo", call. = FALSE)
  }
  nms[is.na(nms)] <- ""
  blank <- !nzchar(nms)
  nms[blank] <- paste0("g", seq_along(nms))[blank]
  if (anyDuplicated(nms)) {
    stop("duplicate locus names: ",
         paste(unique(nms[duplicated(nms)]), collapse = ", "), call. = FALSE)
  }
  names(trees) <- nms
  structure(trees, class = "multiPhylo")
}
