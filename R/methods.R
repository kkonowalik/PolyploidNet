# Methods and export helpers for `polyploid_mdc` objects.

fmt_num <- function(x) format(round(x, 6), trim = TRUE, digits = 12)

trunc_line <- function(s, width = 100L) {
  ifelse(nchar(s) > width, paste0(substr(s, 1L, width - 3L), "..."), s)
}

#' Print a polyploid_mdc result
#'
#' Shows how the result was obtained, the extra-lineage score of the MUL tree,
#' the alleles assigned to each subgenome of every polyploid, the parental
#' origin of the polyploids, any ties and notes, and the MUL tree in Newick
#' format.
#'
#' @param x A `polyploid_mdc` object from [assign_homoeologs()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.polyploid_mdc <- function(x, ...) {
  s <- x$settings
  cat("PolyploidNet result (", describe_settings(s), ")\n", sep = "")
  own <- x$phylonet_extra_lineages
  own <- if (!is.null(own) && !isTRUE(all.equal(own, x$extra_lineages))) {
    paste0(" (PhyloNet's own rooting: ", fmt_num(own), ")")
  } else ""
  cat("Extra lineages: ", fmt_num(x$extra_lineages), own, "\n", sep = "")
  pr <- x$pairings
  for (acc in unique(pr$accession)) {
    d <- pr[pr$accession == acc, , drop = FALSE]
    poly <- d$polyploid[1L]
    if (is.null(poly)) poly <- acc
    cat("\n", acc, if (!identical(poly, acc)) paste0(" (", poly, ")"), "\n", sep = "")
    for (g in sort(unique(d$subgenome))) {
      dg <- d[d$subgenome == g, , drop = FALSE]
      line <- paste0("  ", poly, "_", g, ": ",
                     paste0(dg$locus, "[", dg$alleles, "]", collapse = " "))
      cat(trunc_line(line), "\n", sep = "")
    }
  }
  or <- tryCatch(polyploid_origins(x), error = function(e) NULL)
  if (!is.null(or)) {
    cat("\nOrigins (from the MUL tree):\n")
    cat(paste0("  ", origin_text(or), "\n"), sep = "")
  }
  pt <- if (!is.null(s$ploidy)) parents_table(x$mul_tree, s$n_subgenomes, s$ploidy)
  pt <- pt[pt$polyploid %in% pt$polyploid[pt$type == "polyploid"], , drop = FALSE]
  if (!is.null(pt) && nrow(pt)) {
    tx <- parents_text(pt)
    cat("\nPolyploids with polyploid parents (see ?polyploid_parents):\n")
    cat(paste0("  ", names(tx), " (", s$ploidy[names(tx)], "x): ", tx, "\n"), sep = "")
  }
  se <- x$search
  if (!is.null(se) && nrow(se)) {
    cat("\nSearch:\n")
    cat(sprintf("  %s: best score %s, reached by %d of %d starts\n", se$accession,
                fmt_num(se$best_score), as.integer(se$starts_at_best), as.integer(se$starts)), sep = "")
    if (any(se$starts > 2 & se$starts_at_best < 2)) {
      cat("  Only one start reached the best score for some polyploids: increase\n",
          "  `starts` and `iterations` to check that it cannot be improved.\n", sep = "")
    }
  }
  cat("\n")
  tt <- x$ties
  if (is.null(tt) || nrow(tt) == 0L) {
    cat(if (identical(s$method, "search")) {
      "Ties: none found (the search does not look for all equally good assignments)\n"
    } else "Ties: none\n")
  } else {
    kept <- if (identical(s$ties, "all")) "all were followed" else "the first was kept"
    cat("Ties:\n")
    for (i in seq_len(nrow(tt))) {
      where <- if (is.na(tt$locus[i])) "" else paste0(" (locus ", tt$locus[i], ")")
      cat(sprintf("  %s %s: %d equally good candidates%s; %s\n",
                  tt$accession[i], tt$step[i], as.integer(tt$n_tied[i]), where, kept))
    }
  }
  if (length(x$equal_trees) > 1L) {
    cat("Equally good MUL trees: ", length(x$equal_trees),
        " found (see $equal_trees and $consensus_tree)\n", sep = "")
  }
  if (length(x$notes)) cat("\nNotes:\n", paste0("  ", x$notes, "\n"), sep = "")
  cat("\nMUL tree:\n", newick_text(x$mul_tree), "\n", sep = "")
  invisible(x)
}

# One line on method and engine.
describe_settings <- function(s) {
  if (is.null(s$engine) || s$engine == "phylonet") {
    return(sprintf("%s, PhyloNet %s", s$command, s$phylonet_version))
  }
  n <- s$trees_per_locus
  paste0(s$method, " method, built-in MDC engine",
         if (identical(s$gene_trees, "unrooted")) ", unrooted gene trees",
         if (!is.null(n) && any(n > 1L)) {
           paste0(", ", if (min(n) == max(n)) min(n) else paste0(min(n), "-", max(n)),
                  " trees per locus (", s$sets, ")")
         })
}

#' Summarise a polyploid_mdc result
#'
#' @param object A `polyploid_mdc` object.
#' @param ... Ignored.
#' @return A data frame with one row per polyploid: number of loci, candidates
#'   tried in step 1 and step 2 (0 for the search method), best score of the
#'   polyploid with the diploids only, number of ties, and origin (see
#'   [polyploid_origins()]).
#' @export
summary.polyploid_mdc <- function(object, ...) {
  pr <- object$pairings
  poly <- if (is.null(pr$polyploid)) pr$accession else pr$polyploid
  or <- tryCatch(polyploid_origins(object), error = function(e) NULL)
  one <- function(p) {
    s2 <- object$step2[object$step2$accession == p, , drop = FALSE]
    best <- c(s2$extra_lineages[s2$chosen], object$search$best_score[object$search$accession == p])
    data.frame(
      polyploid = p,
      loci = length(unique(pr$locus[poly == p])),
      step1_runs = sum(object$step1$accession == p),
      step2_runs = nrow(s2),
      best_score = if (length(best)) best[1L] else NA_real_,
      ties = sum(object$ties$accession == p),
      origin = if (is.null(or)) NA_character_ else or$origin[match(p, or$polyploid)],
      stringsAsFactors = FALSE)
  }
  out <- rbind_all(lapply(unique(poly), one))
  if (is.null(out)) {
    out <- data.frame(polyploid = character(), loci = integer(), step1_runs = integer(),
                      step2_runs = integer(), best_score = numeric(), ties = integer(),
                      origin = character())
  }
  out
}

#' Plot the MUL tree of a polyploid_mdc result
#'
#' The subgenomes (`<accession>_<j>`) are coloured per polyploid;
#' diploid tips are black.
#'
#' @param x A `polyploid_mdc` object.
#' @param main Title. By default (`NA`) it gives the number of extra lineages;
#'   `main = NULL` draws no title.
#' @param ... Passed to [ape::plot.phylo()].
#' @return `x`, invisibly.
#' @export
plot.polyploid_mdc <- function(x, main = NA, ...) {
  args <- list(...)
  if (!"tip.color" %in% names(args)) args$tip.color <- mul_tip_colors(x)
  if (!"underscore" %in% names(args)) args$underscore <- TRUE
  do.call(ape::plot.phylo, c(list(x$mul_tree), args))
  if (length(main) == 1L && is.na(main)) {
    main <- paste0("MUL tree (", fmt_num(x$extra_lineages), " extra lineages)")
  }
  if (!is.null(main)) graphics::title(main = main)
  invisible(x)
}

# Colour per tip: the subgenomes of each polyploid get one colour (exact name
# matching, no regex); everything else is black.
mul_tip_colors <- function(x) {
  tips <- x$mul_tree$tip.label
  cols <- rep("black", length(tips))
  pr <- x$pairings
  poly <- if (is.null(pr$polyploid)) pr$accession else pr$polyploid
  accs <- unique(poly)
  pal <- grDevices::hcl.colors(max(1L, length(accs)), "Dark 3")
  for (i in seq_along(accs)) {
    g <- pr$subgenome[poly == accs[i] & !is.na(pr$subgenome)]
    if (length(g)) cols[tips %in% paste0(accs[i], "_", seq_len(max(g)))] <- pal[i]
  }
  cols
}

#' Write the MUL tree to a Newick file
#'
#' Characters that Newick cannot hold are replaced: spaces by `_`, and brackets,
#' quotes, `,`, `:`, `;` and `#` by `-`. For example, the species `"L. alpina"`
#' is written as `L._alpina`.
#'
#' @param x A `polyploid_mdc` object.
#' @param file Path of the output file.
#' @return `file`, invisibly.
#' @export
write_mul_tree <- function(x, file) {
  if (!inherits(x, "polyploid_mdc")) {
    stop("`x` must be a polyploid_mdc object from assign_homoeologs().", call. = FALSE)
  }
  writeLines(newick_text(x$mul_tree), file)
  invisible(file)
}

# Newick text with labels that every program can read.
newick_text <- function(tree) {
  tree$tip.label <- newick_labels(tree$tip.label)
  ape::write.tree(tree)
}

# Labels without characters that have a meaning in Newick; different labels
# stay different.
newick_labels <- function(x) {
  u <- unique(x)
  y <- gsub("[[:space:]]+", "_", trimws(u))
  y <- gsub("[,:;()\\[\\]'\"#]", "-", y, perl = TRUE)
  make.unique(y, sep = "_")[match(x, u)]
}
