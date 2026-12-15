#' Internal PhyloNet-safe IDs for an allele table
#'
#' Every row (locus, allele) gets its own `allele_id` (`"a1".."aN"`), so tip
#' labels are unique across loci. Diploid species (by the `species` column)
#' and polyploid accessions (ploidy > 2, by the `accession` column) each get a
#' `species_id` (`"s1".."sM"`), in order of first appearance. Pseudo-diploid
#' subgenome `i` of a polyploid is `"<species_id>_<i>"`.
#'
#' @param alleles An allele table (already checked, one row per tip).
#' @return `list(table, pseudo, labels)`: the table with `allele_id` and
#'   `species_id` added; `pseudo(species_id, i)`; and `labels`, a named
#'   character vector from every internal ID (allele, species and
#'   pseudo-diploid) to its user label.
#' @keywords internal
make_ids <- function(alleles) {
  tab <- as.data.frame(alleles, stringsAsFactors = FALSE)
  class(tab) <- "data.frame"
  rownames(tab) <- NULL
  tab$allele_id <- paste0("a", seq_len(nrow(tab)))
  poly <- !is.na(tab$ploidy) & tab$ploidy > 2L
  unit <- ifelse(poly, paste0("P\r", tab$accession), paste0("D\r", tab$species))
  units <- unique(unit)
  tab$species_id <- paste0("s", match(unit, units))
  pseudo <- function(species_id, i) paste0(species_id, "_", i)

  first <- !duplicated(unit)
  lab <- c(stats::setNames(tab$allele, tab$allele_id),
           stats::setNames(tab$species[first & !poly], tab$species_id[first & !poly]))
  for (r in which(first & poly)) {
    j <- seq_len(tab$ploidy[r] %/% 2L)
    lab <- c(lab, stats::setNames(paste0(tab$accession[r], "_", j),
                                  pseudo(tab$species_id[r], j)))
  }
  list(table = tab, pseudo = pseudo, labels = lab)
}

#' Replace internal IDs in tip labels with user labels
#'
#' Exact lookup on the tip labels (never pattern substitution).
#'
#' @param tree A `phylo` whose tip labels are internal IDs.
#' @param ids Result of [make_ids()].
#' @return The tree with user labels; unknown labels are left unchanged.
#' @keywords internal
back_labels <- function(tree, ids) {
  tree$tip.label <- id_to_label(tree$tip.label, ids)
  tree
}

id_to_label <- function(x, ids) {
  out <- unname(ids$labels[x])
  out[is.na(out)] <- x[is.na(out)]
  out
}

# Gene trees with tips relabelled to allele IDs and names g1..gk.
id_trees <- function(trees, ctx) {
  out <- lapply(seq_along(trees), function(i) {
    tr <- trees[[i]]
    rows <- ctx$tab[ctx$tab$locus == ctx$loci[i], , drop = FALSE]
    tr$tip.label <- rows$allele_id[match(tr$tip.label, rows$allele)]
    tr
  })
  names(out) <- ctx$tnames
  structure(out, class = "multiPhylo")
}

# Diploid species -> their allele IDs present in `trees` (species-ID order).
diploid_mapping <- function(trees, tab) {
  dip <- tab[tab$ploidy == 2L, , drop = FALSE]
  tips <- unlist(lapply(trees, `[[`, "tip.label"), use.names = FALSE)
  dip <- dip[dip$allele_id %in% tips, , drop = FALSE]
  m <- split(dip$allele_id, factor(dip$species_id, levels = unique(dip$species_id)))
  m[lengths(m) > 0L]
}

format_mapping <- function(map) {
  map <- map[lengths(map) > 0L]
  paste0(names(map), ":", vapply(map, paste, "", collapse = ","), collapse = ";")
}

# Pseudo-diploid part of a mapping, in user labels ("T_1:T4g1,T1g1;T_2:...").
user_mapping <- function(sid, pairs, ids) {
  names(pairs) <- id_to_label(ids$pseudo(sid, seq_along(pairs)), ids)
  pairs <- lapply(pairs, id_to_label, ids = ids)
  format_mapping(pairs)
}
