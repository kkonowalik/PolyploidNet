#' Internal IDs for an allele table
#'
#' Every row (locus, allele) gets its own `allele_id` (`"a1".."aN"`), so tip
#' labels are unique across loci. Diploid species (by the `species` column)
#' and polyploids (ploidy > 2, by the `accession` column, or by `species` if
#' accessions are pooled; one with several ploidies is divided into `"<species> 4x"`,
#' `"<species> 6x"`, ...) each get a `species_id` (`"s1".."sM"`), in order of
#' first appearance. Subgenome `i` of a polyploid is `"<species_id>_<i>"`.
#'
#' @param alleles An allele table (already checked, one row per tip).
#' @param subgenomes Optional named number of subgenomes for some polyploids.
#' @param pool Pool polyploid accessions of the same species? `TRUE`, `FALSE`, or names of species.
#' @return `list(table, pseudo, labels, units)`: the table with `allele_id` and
#'   `species_id` added; `pseudo(species_id, i)`; `labels`, a named character
#'   vector from every internal ID (allele, species and subgenome) to its user
#'   label; and one description (`name`, `sid`, `ploidy`, `p` subgenomes, at
#'   most `cap` alleles each) per polyploid.
#' @keywords internal
make_ids <- function(alleles, subgenomes = NULL, pool = FALSE) {
  tab <- as.data.frame(alleles, stringsAsFactors = FALSE)
  class(tab) <- "data.frame"
  rownames(tab) <- NULL
  tab$allele_id <- paste0("a", seq_len(nrow(tab)))
  poly <- !is.na(tab$ploidy) & tab$ploidy > 2L
  name <- unit_labels(tab, pool)
  unit <- paste0(ifelse(poly, "P\r", "D\r"), name)
  tab$species_id <- paste0("s", match(unit, unique(unit)))
  pseudo <- function(species_id, i) paste0(species_id, "_", i)

  first <- !duplicated(unit)
  lab <- c(stats::setNames(tab$allele, tab$allele_id),
           stats::setNames(name[first & !poly], tab$species_id[first & !poly]))
  units <- list()
  for (r in which(first & poly)) {
    pl <- tab$ploidy[r]
    full <- n_subgenomes(pl)
    p <- full
    if (name[r] %in% names(subgenomes)) p <- as.integer(subgenomes[[name[r]]])
    if (p > pl) {
      stop("`subgenomes`: ", name[r], " (", pl, "x) cannot have more than ", pl,
           " subgenomes.", call. = FALSE)
    }
    # with fewer subgenomes than pairs, one may hold what the others leave
    cap <- if (p >= full) 2L else as.integer(2L * full - 2L * (p - 1L))
    sid <- tab$species_id[r]
    lab <- c(lab, stats::setNames(paste0(name[r], "_", seq_len(p)), pseudo(sid, seq_len(p))))
    units[[length(units) + 1L]] <- list(name = name[r], sid = sid, ploidy = pl, p = p, cap = cap)
  }
  tab$known <- known_subgenomes(tab, units)
  unknown <- setdiff(names(subgenomes), vapply(units, `[[`, "", "name"))
  if (length(unknown)) {
    stop("`subgenomes` names no polyploid of the allele table: ", paste(unknown, collapse = ", "),
         call. = FALSE)
  }
  sp <- unname(lab[!startsWith(names(lab), "a")])
  if (anyDuplicated(sp)) {
    stop("These names are used for more than one species or subgenome: ",
         paste(unique(sp[duplicated(sp)]), collapse = ", "), call. = FALSE)
  }
  list(table = tab, pseudo = pseudo, labels = lab, units = units)
}

# Name of the polyploid or diploid species that every row belongs to. Accessions with
# different ploidies are never pooled.
unit_labels <- function(tab, pool = FALSE) {
  poly <- !is.na(tab$ploidy) & tab$ploidy > 2L
  noname <- is.na(tab$species) | !nzchar(tab$species)
  if (is.character(pool)) {
    bad <- setdiff(pool, tab$species[poly])
    if (length(bad)) stop("`pool_accessions`: not a polyploid species of the allele table: ", paste(bad, collapse = ", "), call. = FALSE)
    pool <- tab$species %in% pool
  }
  whole <- !poly | pool
  name <- ifelse(whole & !noname, tab$species, tab$accession)
  levels <- tapply(tab$ploidy[!noname], tab$species[!noname], function(p) length(unique(p[!is.na(p)])))
  divided <- poly & whole & !noname & tab$species %in% names(levels)[levels > 1L]
  ifelse(divided, paste0(name, " ", tab$ploidy, "x"), name)
}

# The polyploids that the user has chosen. The name of a species stands for all its accessions that are
# analysed separately, and for all its ploidies.
chosen_polyploids <- function(polyploids, ctx) {
  names_ <- vapply(ctx$plans, `[[`, "", "name")
  if (is.null(polyploids)) return(names_)
  sid <- vapply(ctx$plans, `[[`, "", "sid")
  species <- lapply(sid, function(s) unique(ctx$tab$species[ctx$tab$species_id == s]))
  chosen <- lapply(polyploids, function(p) {
    if (p %in% names_) p else names_[vapply(species, function(s) p %in% s, NA)]
  })
  bad <- polyploids[!lengths(chosen)]
  if (length(bad)) stop("Not a polyploid of the allele table: ", paste(bad, collapse = ", "), call. = FALSE)
  unique(unlist(chosen, use.names = FALSE))
}

# Number of the subgenome of every allele whose subgenome is known (column
# `subgenome`): the names used for a polyploid are numbered as they appear.
known_subgenomes <- function(tab, units) {
  out <- rep(NA_integer_, nrow(tab))
  if (is.null(tab$subgenome)) return(out)
  s <- trimws(as.character(tab$subgenome)); s[!nzchar(s)] <- NA
  for (u in units) {
    w <- which(tab$species_id == u$sid & !is.na(s))
    if (!length(w)) next
    out[w] <- match(s[w], unique(s[w]))
    if (max(out[w]) > u$p) {
      stop(u$name, " has ", max(out[w]), " different values in the column `subgenome`, but only ", u$p,
           " subgenomes.", call. = FALSE)
    }
    n <- table(paste0(tab$accession[w], ", locus ", tab$locus[w], ", subgenome ", s[w]))
    if (any(n > u$cap)) {
      stop("too many alleles in one subgenome (column `subgenome`; at most ", u$cap, "): ",
           names(n)[n > u$cap][1L], call. = FALSE)
    }
  }
  out
}

# Number of subgenomes: one per two chromosome sets; an odd one counts as one.
n_subgenomes <- function(ploidy) as.integer((ploidy + 1L) %/% 2L)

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

# The trees of locus i with their tips relabelled to allele IDs.
id_trees <- function(trees, i, ctx) {
  rows <- ctx$tab[ctx$tab$locus == ctx$loci[i], , drop = FALSE]
  structure(lapply(unclass(trees), function(tr) {
    tr$tip.label <- rows$allele_id[match(tr$tip.label, rows$allele)]
    tr
  }), class = "multiPhylo")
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
