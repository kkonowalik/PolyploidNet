#' Plot one gene tree with tips coloured by accession
#'
#' Polyploid accessions get distinct colours; diploids are grey. Accessions
#' with missing ploidy are dark grey and listed in the legend as
#' `"<accession> (ploidy unknown)"`.
#'
#' @param trees Gene trees (see [read_gene_trees()]); of [tree_sets()] the first
#'   tree is drawn.
#' @param alleles An [allele_table()].
#' @param locus Locus name (or index) to draw.
#' @return `invisible(NULL)`.
#' @importFrom grDevices hcl.colors
#' @importFrom graphics legend
#' @export
plot_alleles <- function(trees, alleles, locus) {
  trees <- first_trees(trees)
  if (is.numeric(locus)) locus <- names(trees)[locus]
  if (!locus %in% names(trees)) stop("unknown locus: ", locus, call. = FALSE)
  tr <- trees[[locus]]
  a <- as.data.frame(alleles, stringsAsFactors = FALSE)
  a <- a[a$locus == locus, , drop = FALSE]
  lg <- plot_alleles_legend(tr, a)
  ape::plot.phylo(tr, tip.color = lg$tip_color, main = locus, cex = 0.7)
  graphics::legend("bottomleft", legend = lg$legend, text.col = lg$col, bty = "n", cex = 0.7,
                   horiz = TRUE, inset = c(0, -0.08), xpd = NA)
  invisible(NULL)
}

# Tip colours and legend entries for one locus (`a`: its allele-table rows).
plot_alleles_legend <- function(tr, a) {
  acc <- a$accession[match(tr$tip.label, a$allele)]
  pl <- a$ploidy[match(tr$tip.label, a$allele)]
  poly <- unique(acc[!is.na(pl) & pl > 2L])
  poly <- poly[!is.na(poly)]
  pal <- stats::setNames(if (length(poly)) hcl.colors(length(poly), "Dark 3") else character(), poly)
  # accessions with a missing ploidy that are polyploid elsewhere in the table
  # (or all unknown ones): flag them rather than drawing plain black
  unk <- unique(acc[is.na(pl) & !is.na(acc)])
  unk <- setdiff(unk, poly)
  col <- rep("black", length(acc))
  col[!is.na(pl) & pl <= 2L] <- "grey40"
  col[!is.na(acc) & acc %in% poly] <- pal[acc[!is.na(acc) & acc %in% poly]]
  col[!is.na(acc) & acc %in% unk & is.na(pl)] <- "grey25"
  list(tip_color = col,
       legend = c(poly, if (length(unk)) paste0(unk, " (ploidy unknown)"), "diploid"),
       col = c(unname(pal), rep("grey25", length(unk)), "grey40"))
}
