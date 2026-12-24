#' Parental origin of the polyploids in a MUL tree
#'
#' Reads the MUL tree: for every subgenome it finds the closest diploids, that
#' is, the diploid species in the smallest clade that contains the subgenome
#' and any diploid. Subgenomes with the same closest diploids are taken to come
#' from the same parent, also if they are not each other's sister (with several
#' subgenomes from one parent, incomplete lineage sorting alone spreads them
#' around it).
#'
#' `"auto"` means that all subgenomes have the same closest diploids, `"allo"`
#' that they do not. If the closest diploids are several species, the parent
#' belonged to the lineage of their common ancestor, or to a species that was
#' not sampled. With few loci or shallow divergences these results can change
#' with little: use [homoeolog_support()] to see how stable they are.
#'
#' @param x A result of [assign_homoeologs()], or a rooted MUL tree (`phylo`).
#' @param polyploids For a tree: the names of the polyploids whose subgenomes
#'   are the tips `<name>_1`, `<name>_2`, ...; all other tips count as
#'   diploids.
#' @return A data frame with one row per polyploid and parent: `polyploid`,
#'   `origin` (`"auto"` or `"allo"`), `parent` (number), `closest_diploids`,
#'   `subgenomes` (comma-separated), `n_subgenomes`, and `clades` (the number
#'   of separate clades these subgenomes form).
#' @examples
#' t <- ape::read.tree(text = "(O,(C,((B,T_1),(A,(T_2,T_3)))));")
#' polyploid_origins(t, "T")
#' @export
polyploid_origins <- function(x, polyploids = NULL) {
  if (inherits(x, "polyploid_mdc")) return(origins_table(x$mul_tree, result_subgenomes(x)))
  if (!inherits(x, "phylo")) stop("`x` must be a polyploid_mdc object or a phylo.", call. = FALSE)
  if (is.null(polyploids)) stop("`polyploids` must name the polyploids of the tree.", call. = FALSE)
  origins_table(x, guess_subgenomes(x$tip.label, polyploids))
}

# `n`: number of subgenomes, named by polyploid. The attribute "species" holds
# the closest diploids of every row as a list, "tips" the subgenomes.
origins_table <- function(tree, n) {
  tl <- tree_lineages(tree)
  tips <- lapply(names(n), function(p) subgenome_tips(tree$tip.label, p, n[[p]]))
  dip <- setdiff(seq_along(tree$tip.label), unlist(tips))
  species <- subgenomes <- list()
  out <- rbind_all(lapply(seq_along(n), function(q) {
    tp <- tips[[q]]
    if (!length(tp)) return(NULL)
    # smallest clade with a diploid for every subgenome
    near <- lapply(tp, function(v) {
      while (tl$parent[v] > 0L && !any(tl$below[[v]] %in% dip)) v <- tl$parent[v]
      sort(tree$tip.label[intersect(tl$below[[v]], dip)])
    })
    txt <- vapply(near, paste, "", collapse = " + ")
    # largest clades that contain nothing but this polyploid
    clade <- vapply(tp, function(v) {
      while (tl$parent[v] > 0L && all(tl$below[[tl$parent[v]]] %in% tp)) v <- tl$parent[v]
      v
    }, 1L)
    by <- split(seq_along(tp), factor(txt, levels = unique(txt)))
    species <<- c(species, near[match(names(by), txt)])
    subgenomes <<- c(subgenomes, unname(lapply(by, function(i) tree$tip.label[tp[i]])))
    data.frame(polyploid = names(n)[q], origin = if (length(by) > 1L) "allo" else "auto",
               parent = seq_along(by), closest_diploids = names(by),
               subgenomes = vapply(by, function(i) paste(tree$tip.label[tp[i]], collapse = ", "), ""),
               n_subgenomes = lengths(by),
               clades = vapply(by, function(i) length(unique(clade[i])), 1L),
               stringsAsFactors = FALSE, row.names = NULL)
  }))
  if (!is.null(out)) { attr(out, "species") <- species; attr(out, "tips") <- subgenomes }
  out
}

# Parent of every node and tips below it.
tree_lineages <- function(tree) {
  nt <- length(tree$tip.label)
  parent <- integer(nt + tree$Nnode)
  parent[tree$edge[, 2L]] <- tree$edge[, 1L]
  list(parent = parent, below = c(as.list(seq_len(nt)), unclass(ape::prop.part(tree))))
}

# Number of subgenomes per polyploid of a result (also of older versions).
result_subgenomes <- function(x) {
  n <- x$settings$n_subgenomes
  if (!is.null(n)) return(n)
  pr <- x$pairings
  guess_subgenomes(x$mul_tree$tip.label, unique(if (is.null(pr$polyploid)) pr$accession else pr$polyploid))
}

# Tips "<name>_1", "<name>_2", ... of a polyploid in this order.
subgenome_tips <- function(labels, name, n) {
  k <- match(paste0(name, "_", seq_len(n)), labels)
  k[!is.na(k)]
}

# Number of subgenomes of polyploids in a tree of unknown origin: the largest
# number in the tips "<name>_<number>".
guess_subgenomes <- function(labels, polyploids) {
  vapply(stats::setNames(nm = polyploids), function(p) {
    pre <- paste0(p, "_")
    x <- substring(labels[startsWith(labels, pre)], nchar(pre) + 1L)
    max(0L, as.integer(x[grepl("^[0-9]{1,4}$", x)]))
  }, 1L)
}

# "T: allopolyploid, 2 parents: near B (T_1); near A (T_2)"
origin_text <- function(or) {
  vapply(unique(or$polyploid), function(p) {
    d <- or[or$polyploid == p, , drop = FALSE]
    n <- nrow(d)
    what <- if (n == 1L) "autopolyploid, one parent: " else paste0("allopolyploid, ", n, " parents: ")
    paste0(p, ": ", what, paste0("near ", trunc_line(d$closest_diploids, 60L), " (", d$subgenomes, ")",
                                 collapse = "; "))
  }, "", USE.NAMES = FALSE)
}
