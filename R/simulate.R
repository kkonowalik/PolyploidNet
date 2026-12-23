#' Simulate gene trees on a (multilabelled) species tree
#'
#' Draws gene trees under the multispecies coalescent: within each branch of
#' the species tree, going back in time, every pair of lineages coalesces at
#' rate 1 per coalescent unit (2 Ne generations); lineages left at the top of
#' a branch enter the next one. For a polyploid, give the species tree one tip
#' per subgenome. Useful to find out whether a data set like yours (number of
#' loci, ploidy, divergence times) can resolve the question at all: simulate,
#' run [assign_homoeologs()], and compare with the truth.
#'
#' @param species_tree Rooted `phylo` with branch lengths in coalescent units
#'   (generations / (2 Ne)).
#' @param n_loci Number of gene trees.
#' @param alleles Number of alleles sampled per tip: one number, or a vector
#'   named by tip label.
#' @param sep Separator between the tip label and the allele number.
#' @return A `multiPhylo` (`g1..gk`) with tip labels `<tip><sep><number>`.
#' @examples
#' sp <- ape::read.tree(text = "((A:1,(B:0.5,T_1:0.5):0.5):1,(C:1,T_2:1):1);")
#' simulate_gene_trees(sp, n_loci = 3)
#' @export
simulate_gene_trees <- function(species_tree, n_loci = 1L, alleles = 2L, sep = "_a") {
  st <- species_tree
  if (!inherits(st, "phylo") || !ape::is.rooted(st) || is.null(st$edge.length)) {
    stop("`species_tree` must be a rooted phylo with branch lengths.", call. = FALSE)
  }
  tips <- st$tip.label
  n <- if (is.null(names(alleles))) rep_len(as.integer(alleles), length(tips)) else {
    miss <- setdiff(tips, names(alleles))
    if (length(miss)) stop("`alleles` has no value for: ", paste(miss, collapse = ", "), call. = FALSE)
    as.integer(alleles[tips])
  }
  if (anyNA(n) || any(n < 0L) || sum(n) < 2L) {
    stop("`alleles` must give at least two alleles in total.", call. = FALSE)
  }
  st <- ape::reorder.phylo(st, "postorder")
  one <- function(i) {
    # per species-tree node: lineages as Newick text with the time since the
    # start of their open branch
    nwk <- c(lapply(seq_along(tips), function(k) paste0(tips[k], sep, seq_len(n[k]), recycle0 = TRUE)),
             vector("list", st$Nnode))
    age <- lapply(nwk, function(x) numeric(length(x)))
    run <- function(x, a, len) {
      t <- 0
      while (length(x) > 1L) {
        k <- length(x)
        w <- stats::rexp(1L, k * (k - 1) / 2)
        if (t + w > len) break
        t <- t + w; a <- a + w
        j <- sample.int(k, 2L)
        new <- sprintf("(%s:%.10g,%s:%.10g)", x[j[1L]], a[j[1L]], x[j[2L]], a[j[2L]])
        x <- c(x[-j], new); a <- c(a[-j], 0)
      }
      list(x, a + if (is.finite(len)) len - t else 0)
    }
    for (e in seq_len(nrow(st$edge))) {
      p <- st$edge[e, 1L]; v <- st$edge[e, 2L]
      r <- run(nwk[[v]], age[[v]], st$edge.length[e])
      nwk[[p]] <- c(nwk[[p]], r[[1L]]); age[[p]] <- c(age[[p]], r[[2L]])
    }
    root <- length(tips) + 1L
    ape::read.tree(text = paste0(run(nwk[[root]], age[[root]], Inf)[[1L]], ";"))
  }
  out <- lapply(seq_len(n_loci), one)
  names(out) <- paste0("g", seq_len(n_loci))
  structure(out, class = "multiPhylo")
}
