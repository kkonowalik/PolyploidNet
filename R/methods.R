# Methods and export helpers for `polyploid_mdc` objects.

fmt_num <- function(x) format(x, trim = TRUE, digits = 15)

trunc_line <- function(s, width = 100L) {
  ifelse(nchar(s) > width, paste0(substr(s, 1L, width - 3L), "..."), s)
}

#' Print a polyploid_mdc result
#'
#' Shows the extra-lineage score of the MUL tree (and PhyloNet's score for
#' its own rooting, if different), the alleles assigned to each subgenome of
#' every polyploid accession, any ties, any notes, and the MUL tree in Newick
#' format.
#'
#' @param x A `polyploid_mdc` object from [assign_homoeologs()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.polyploid_mdc <- function(x, ...) {
  s <- x$settings
  cat(sprintf("PolyploidNet result (%s, PhyloNet %s)\n", s$command, s$phylonet_version))
  own <- x$phylonet_extra_lineages
  own <- if (!is.null(own) && !isTRUE(all.equal(own, x$extra_lineages))) {
    paste0(" (PhyloNet's own rooting: ", fmt_num(own), ")")
  } else ""
  cat("Extra lineages: ", fmt_num(x$extra_lineages), own, "\n", sep = "")
  pr <- x$pairings
  for (acc in unique(pr$accession)) {
    cat("\n", acc, "\n", sep = "")
    d <- pr[pr$accession == acc, , drop = FALSE]
    for (g in sort(unique(d$subgenome))) {
      dg <- d[d$subgenome == g, , drop = FALSE]
      line <- paste0("  ", acc, "_", g, ": ",
                     paste0(dg$locus, "[", dg$alleles, "]", collapse = " "))
      cat(trunc_line(line), "\n", sep = "")
    }
  }
  cat("\n")
  tt <- x$ties
  if (is.null(tt) || nrow(tt) == 0L) {
    cat("Ties: none\n")
  } else {
    cat("Ties:\n")
    for (i in seq_len(nrow(tt))) {
      where <- if (is.na(tt$locus[i])) "" else paste0(" (locus ", tt$locus[i], ")")
      cat(sprintf("  %s %s: %d equally good candidates%s; the first was kept\n",
                  tt$accession[i], tt$step[i], as.integer(tt$n_tied[i]), where))
    }
  }
  if (length(x$notes)) cat("\nNotes:\n", paste0("  ", x$notes, "\n"), sep = "")
  cat("\nMUL tree:\n", ape::write.tree(x$mul_tree), "\n", sep = "")
  invisible(x)
}

#' Summarise a polyploid_mdc result
#'
#' @param object A `polyploid_mdc` object.
#' @param ... Ignored.
#' @return A data frame with one row per polyploid accession: number of loci,
#'   PhyloNet runs in step 1 and step 2, best (chosen) step 2 score, and the
#'   number of ties.
#' @export
summary.polyploid_mdc <- function(object, ...) {
  accs <- unique(object$pairings$accession)
  one <- function(acc) {
    s2 <- object$step2[object$step2$accession == acc, , drop = FALSE]
    best <- s2$extra_lineages[s2$chosen]
    data.frame(
      accession = acc,
      loci = length(unique(object$pairings$locus[object$pairings$accession == acc])),
      step1_runs = sum(object$step1$accession == acc),
      step2_runs = nrow(s2),
      best_score = if (length(best)) best[1L] else NA_real_,
      ties = sum(object$ties$accession == acc),
      stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, lapply(accs, one))
  if (is.null(out)) {
    out <- data.frame(accession = character(), loci = integer(),
                      step1_runs = integer(), step2_runs = integer(),
                      best_score = numeric(), ties = integer())
  }
  rownames(out) <- NULL
  out
}

#' Plot the MUL tree of a polyploid_mdc result
#'
#' Pseudo-diploid tips (`<accession>_<j>`) are coloured per accession;
#' diploid tips are black.
#'
#' @param x A `polyploid_mdc` object.
#' @param main Title. By default it gives the number of extra lineages;
#'   `main = NULL` draws no title.
#' @param ... Passed to [ape::plot.phylo()].
#' @return `x`, invisibly.
#' @export
plot.polyploid_mdc <- function(x, main = sprintf("MUL tree (%s extra lineages)",
                                                 fmt_num(x$extra_lineages)), ...) {
  args <- list(...)
  if (!"tip.color" %in% names(args)) args$tip.color <- mul_tip_colors(x)
  do.call(ape::plot.phylo, c(list(x$mul_tree), args))
  if (!is.null(main)) graphics::title(main = main)
  invisible(x)
}

# Colour per tip: pseudo-diploid tips of each accession get one colour
# (exact name matching, no regex); everything else is black. NA subgenome
# values are ignored.
mul_tip_colors <- function(x) {
  tips <- x$mul_tree$tip.label
  cols <- rep("black", length(tips))
  pr <- x$pairings
  accs <- unique(pr$accession)
  if (length(accs)) {
    pal <- grDevices::hcl.colors(length(accs), "Dark 3")
    for (i in seq_along(accs)) {
      g <- pr$subgenome[pr$accession == accs[i] & !is.na(pr$subgenome)]
      if (length(g)) cols[tips %in% paste0(accs[i], "_", seq_len(max(g)))] <- pal[i]
    }
  }
  cols
}

#' Write the MUL tree to a Newick file
#'
#' The tree is written with [ape::write.tree()], which rewrites labels that
#' Newick cannot hold unquoted: spaces become `_`, and the characters `,`
#' `:` `;` `(` `)` become `-` (leading and trailing spaces and brackets are
#' dropped). For example, the species label `"L. alpina"` is written as
#' `L._alpina`.
#'
#' @param x A `polyploid_mdc` object.
#' @param file Path of the output file.
#' @return `file`, invisibly.
#' @export
write_mul_tree <- function(x, file) {
  if (!inherits(x, "polyploid_mdc")) {
    stop("`x` must be a polyploid_mdc object from assign_homoeologs().", call. = FALSE)
  }
  ape::write.tree(x$mul_tree, file)
  invisible(file)
}
