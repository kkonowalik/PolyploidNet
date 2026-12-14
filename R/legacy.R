#' Read the legacy MATLAB input format
#'
#' One Newick tree per line, then a final line mapping diploid species to
#' alleles (`A:A1,A2;B:B1,B2`). Polyploid alleles are the unmapped tips whose
#' label starts with one of the `polyploids` codes (longest prefix wins).
#'
#' @param file Path to the input file.
#' @param polyploids Named integer vector, accession code to ploidy, e.g.
#'   `c(T = 4L)`.
#' @return A list with `trees` (`multiPhylo`, loci `g1..gk`) and `alleles`
#'   (an `allele_table`).
#' @export
read_matlab_input <- function(file, polyploids) {
  if (!file.exists(file)) stop("file not found: ", file, call. = FALSE)
  lines <- trimws(readLines(file, warn = FALSE))
  lines <- lines[nzchar(lines)]
  if (length(lines) < 2L) stop("input needs trees and a mapping line", call. = FALSE)
  map_line <- lines[length(lines)]
  trees <- read_gene_trees(lines[-length(lines)])
  entries <- strsplit(map_line, ";", fixed = TRUE)[[1]]
  entries <- trimws(entries[nzchar(trimws(entries))])
  sp <- sub(":.*$", "", entries)
  al <- strsplit(sub("^[^:]*:", "", entries), ",", fixed = TRUE)
  al <- lapply(al, function(a) { a <- trimws(a); a[nzchar(a)] })
  map <- data.frame(species = rep(sp, lengths(al)), allele = unlist(al),
                    stringsAsFactors = FALSE)
  all_tips <- unique(unlist(lapply(trees, function(t) t$tip.label)))
  dropped <- setdiff(map$allele, all_tips)
  if (length(dropped)) {
    message(length(dropped), " mapping entries not found in any tree were dropped: ",
            paste(dropped, collapse = ", "))
  }
  codes <- names(polyploids)
  rows <- list()
  bad <- character()
  for (l in names(trees)) {
    tips <- trees[[l]]$tip.label
    sps <- map$species[match(tips, map$allele)]
    isdip <- !is.na(sps)
    if (any(isdip)) rows[[length(rows) + 1L]] <- allele_table(l, tips[isdip], sps[isdip], sps[isdip], 2L)
    un <- tips[!isdip]
    if (!length(un)) next
    acc <- vapply(un, function(u) {
      hit <- codes[startsWith(u, codes)]
      if (length(hit)) hit[which.max(nchar(hit))] else NA_character_
    }, "")
    bad <- c(bad, un[is.na(acc)])
    ok <- !is.na(acc)
    if (any(ok)) rows[[length(rows) + 1L]] <- allele_table(l, un[ok], acc[ok], acc[ok],
                                              as.integer(polyploids[acc[ok]]))
  }
  if (length(bad)) {
    bad <- unique(bad)
    stop("tips not in the mapping and matching no polyploid code: ",
         paste(bad, collapse = ", "), call. = FALSE)
  }
  tab <- do.call(rbind, rows)
  class(tab) <- c("allele_table", "data.frame")
  rownames(tab) <- NULL
  list(trees = trees, alleles = tab)
}
