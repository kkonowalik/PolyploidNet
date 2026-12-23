#' Several gene trees per locus
#'
#' Gene trees are estimates. A tree set holds, for every locus, a sample of
#' trees instead of a single one: trees from the posterior distribution of a
#' Bayesian analysis (see [read_tree_sets()]), or all equally parsimonious
#' trees. [assign_homoeologs()] uses all of them at once, and
#' [homoeolog_support()] measures how much the result depends on them.
#'
#' @param x A named list with one `multiPhylo` (or `phylo`) per locus. A single
#'   tree per locus is allowed.
#' @return An object of class `tree_sets`: a named list of `multiPhylo`.
#' @examples
#' ex <- read_matlab_input(
#'   system.file("extdata", "example.txt", package = "PolyploidNet"),
#'   polyploids = c(T = 4L))
#' tree_sets(list(g1 = ex$trees[[1]], g2 = ex$trees[[2]]))
#' @export
tree_sets <- function(x) {
  if (inherits(x, "tree_sets")) return(x)
  if (!is.list(x) || inherits(x, c("phylo", "multiPhylo")) || !length(x)) {
    stop("`x` must be a list with the trees of each locus.", call. = FALSE)
  }
  nm <- names(x)
  if (is.null(nm)) nm <- rep("", length(x))
  nm[is.na(nm) | !nzchar(nm)] <- paste0("g", seq_along(x))[is.na(nm) | !nzchar(nm)]
  if (anyDuplicated(nm)) {
    stop("duplicate locus names: ", paste(unique(nm[duplicated(nm)]), collapse = ", "), call. = FALSE)
  }
  out <- lapply(seq_along(x), function(i) {
    t <- x[[i]]
    if (inherits(t, "phylo")) t <- structure(list(t), class = "multiPhylo")
    if (!inherits(t, "multiPhylo") || !length(t)) {
      stop("locus ", nm[i], ": not a phylo or multiPhylo", call. = FALSE)
    }
    # full tip labels in every tree (ape can store them once for all trees)
    t <- if (is.null(attr(t, "TipLabel"))) t else ape::.uncompressTipLabel(t)
    ref <- sort(t[[1L]]$tip.label)
    same <- vapply(unclass(t), function(y) identical(sort(y$tip.label), ref), TRUE)
    if (!all(same)) {
      stop("locus ", nm[i], ": the trees do not all have the same tips (tree ",
           which(!same)[1L], " differs from tree 1)", call. = FALSE)
    }
    names(t) <- NULL
    t
  })
  structure(stats::setNames(out, nm), class = "tree_sets")
}

#' @export
print.tree_sets <- function(x, ...) {
  cat("Gene-tree sets for ", length(x), " loci\n", sep = "")
  n <- lengths(x)
  for (l in names(x)) {
    cat("  ", l, ": ", n[[l]], if (n[[l]] == 1L) " tree, " else " trees, ",
        length(x[[l]][[1L]]$tip.label), " tips\n", sep = "")
  }
  invisible(x)
}

#' @export
`[.tree_sets` <- function(x, i) structure(unclass(x)[i], class = "tree_sets")

# Anything assign_homoeologs() accepts as gene trees -> tree_sets.
as_tree_sets <- function(x) {
  if (inherits(x, "tree_sets")) return(x)
  t <- read_gene_trees(x)
  structure(lapply(unclass(t), function(y) structure(list(y), class = "multiPhylo")), class = "tree_sets")
}

# One tree per locus: of tree sets the first (all have the same tips).
first_trees <- function(x) {
  if (!inherits(x, "tree_sets")) return(read_gene_trees(x))
  structure(lapply(unclass(x), `[[`, 1L), class = "multiPhylo")
}

#' Read several trees per locus
#'
#' Reads tree files with many trees, such as the `.t` files of MrBayes, the
#' `.trees` files of BEAST, or a file with all equally parsimonious trees
#' (NEXUS from PAUP*, or Newick with one tree per line, e.g. from TNT or
#' MPBoot), and keeps `n` trees per locus. Only the trees that are kept are
#' parsed, so large files are read quickly.
#'
#' @param files Files per locus: a named character vector (one file each), or
#'   a named list of character vectors for several files per locus (e.g. the
#'   two runs of MrBayes, `list(B12 = c("B12.run1.t", "B12.run2.t"))`).
#' @param burnin Fraction of the trees at the start of every file to skip.
#'   Use the burn-in of your Bayesian analysis; use 0 for parsimony trees.
#' @param n Number of trees to keep per locus (evenly spaced over the files, so
#'   the result is reproducible). `Inf` keeps all.
#' @return A [tree_sets()] object.
#' @seealso [root_gene_trees()] to root all of them: MrBayes trees are unrooted.
#' @export
read_tree_sets <- function(files, burnin = 0.25, n = 100) {
  if (!is.numeric(burnin) || length(burnin) != 1L || is.na(burnin) || burnin < 0 || burnin >= 1) {
    stop("`burnin` must be a fraction from 0 to less than 1.", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1) {
    stop("`n` must be a positive number.", call. = FALSE)
  }
  if (is.null(names(files)) || any(!nzchar(names(files)))) {
    stop("`files` must be named by locus.", call. = FALSE)
  }
  files <- as.list(files)
  tree_sets(lapply(files, function(fs) {
    miss <- fs[!file.exists(fs)]
    if (length(miss)) stop("file not found: ", paste(miss, collapse = ", "), call. = FALSE)
    parts <- lapply(fs, index_tree_file, burnin = burnin)
    where <- cbind(rep(seq_along(parts), lengths(lapply(parts, `[[`, "keep"))),
                   unlist(lapply(parts, `[[`, "keep"), use.names = FALSE))
    if (!nrow(where)) stop("no trees found in ", paste(fs, collapse = ", "), call. = FALSE)
    if (nrow(where) > n) where <- where[unique(round(seq(1, nrow(where), length.out = n))), , drop = FALSE]
    out <- lapply(sort(unique(where[, 1L])), function(k) parse_tree_lines(parts[[k]], where[where[, 1L] == k, 2L]))
    structure(do.call(c, lapply(out, unclass)), class = "multiPhylo")
  }))
}

# Lines of a tree file: the header, and which lines hold the trees after the
# burn-in.
index_tree_file <- function(file, burnin) {
  x <- readLines(file, warn = FALSE)
  nexus <- length(x) && any(grepl("^\\s*#NEXUS", utils::head(x[nzchar(trimws(x))], 1L), ignore.case = TRUE))
  is_tree <- if (nexus) grepl("^\\s*u?tree\\b[^=]*=", x, ignore.case = TRUE, perl = TRUE) else grepl("^\\s*\\(", x)
  w <- which(is_tree)
  skip <- floor(length(w) * burnin)
  list(lines = x, nexus = nexus, keep = if (skip > 0) w[-seq_len(skip)] else w, first = if (length(w)) w[1L] else NA)
}

parse_tree_lines <- function(p, lines) {
  if (!p$nexus) {
    tr <- ape::read.tree(text = p$lines[lines])
  } else {
    # header (with the translate table) + the chosen trees as a small file
    f <- tempfile(fileext = ".nex")
    on.exit(unlink(f))
    writeLines(c(p$lines[seq_len(p$first - 1L)], p$lines[lines], "end;"), f)
    tr <- ape::read.nexus(f)
  }
  if (inherits(tr, "phylo")) tr <- structure(list(tr), class = "multiPhylo")
  if (!is.null(attr(tr, "TipLabel"))) tr <- ape::.uncompressTipLabel(tr)
  names(tr) <- NULL
  tr
}
