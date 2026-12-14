#' Build an allele table
#'
#' One row per tip (locus, allele). `accession` is the individual, `species`
#' the taxon it belongs to, and `ploidy` the ploidy of the accession.
#'
#' @param locus,allele,accession,species,ploidy Vectors, recycled to a common
#'   length. `species` defaults to `accession`.
#' @return A `data.frame` of class `c("allele_table", "data.frame")`.
#' @export
allele_table <- function(locus, allele, accession, species = accession,
                         ploidy = NA_integer_) {
  df <- data.frame(locus = as.character(locus), allele = as.character(allele),
                   accession = as.character(accession),
                   species = as.character(species),
                   ploidy = as.integer(ploidy),
                   stringsAsFactors = FALSE)
  class(df) <- c("allele_table", "data.frame")
  df
}

#' Draft an allele table from gene trees
#'
#' @param trees Gene trees (anything accepted by [read_gene_trees()]).
#' @param accessions Optional character vector of accession codes. The longest
#'   code that prefixes a tip label wins; no match gives `NA` and the note
#'   "no matching accession".
#' @param file Optional CSV path to write.
#' @return The draft table (invisibly). Ploidy is left `NA` to be filled in.
#' @export
allele_table_template <- function(trees, accessions = NULL, file = NULL) {
  trees <- read_gene_trees(trees)
  loc <- rep(names(trees), vapply(trees, function(t) length(t$tip.label), 1L))
  all <- unlist(lapply(trees, function(t) t$tip.label), use.names = FALSE)
  if (is.null(accessions)) {
    acc <- character(length(all))
    for (i in seq_along(all)) {
      a <- all[i]
      repeat {
        b <- sub("_[0-9]+$", "", a)
        tok <- paste0("_", loc[i])
        if (identical(b, a) && endsWith(a, tok) && nchar(a) > nchar(tok)) {
          b <- substr(a, 1L, nchar(a) - nchar(tok))
        }
        if (identical(b, a) || !nzchar(b)) break
        a <- b
      }
      acc[i] <- a
    }
    note <- rep("guessed", length(all))
  } else {
    acc <- rep(NA_character_, length(all))
    note <- rep("no matching accession", length(all))
    for (i in seq_along(all)) {
      hit <- accessions[startsWith(all[i], accessions)]
      if (length(hit)) {
        acc[i] <- hit[which.max(nchar(hit))]
        note[i] <- ""
      }
    }
  }
  tab <- allele_table(loc, all, acc, ploidy = NA_integer_)
  tab$note <- note
  if (!is.null(file)) utils::write.csv(tab, file, row.names = FALSE, na = "")
  invisible(tab)
}

#' Read an allele table from CSV
#'
#' Reads comma- or semicolon-separated files (as written by spreadsheet
#' programs in different locales; the separator is detected from the header
#' line), with or without a UTF-8 byte-order mark.
#'
#' @param file CSV with columns `locus`, `allele`, `accession`, `species`,
#'   `ploidy` (and optionally `note`). `ploidy` must be a whole number (or
#'   empty).
#' @return An `allele_table`.
#' @export
read_allele_table <- function(file) {
  con <- file(file, encoding = "UTF-8-BOM")
  header <- readLines(con, n = 1L, warn = FALSE)
  close(con)
  n_sep <- function(ch) lengths(regmatches(header, gregexpr(ch, header, fixed = TRUE)))
  sep <- if (length(header) && n_sep(";") > n_sep(",")) ";" else ","
  d <- utils::read.csv(file, sep = sep, stringsAsFactors = FALSE, colClasses = "character",
                       na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM")
  need <- c("locus", "allele", "accession", "species", "ploidy")
  miss <- setdiff(need, names(d))
  if (length(miss)) {
    stop("allele table is missing column(s): ", paste(miss, collapse = ", "),
         ". The file must be comma- or semicolon-separated, with the header ",
         "locus, allele, accession, species, ploidy.", call. = FALSE)
  }
  pv <- trimws(d$ploidy)
  num <- suppressWarnings(as.numeric(pv))
  bad <- !is.na(pv) & (is.na(num) | num != round(num))
  if (any(bad)) {
    stop("ploidy must be a whole number; found: ",
         paste(unique(pv[bad]), collapse = ", "), call. = FALSE)
  }
  tab <- allele_table(d$locus, d$allele, d$accession, d$species, as.integer(num))
  if ("note" %in% names(d)) tab$note <- d$note
  tab
}
