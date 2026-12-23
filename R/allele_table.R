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

# An allele table as a plain data frame with text columns and whole-number
# ploidies, whatever it was made with (factors, tibble, numbers as text).
table_df <- function(alleles) {
  if (!is.data.frame(alleles)) stop("the allele table must be a data frame, see allele_table().", call. = FALSE)
  miss <- setdiff(c("locus", "allele", "accession", "species", "ploidy"), names(alleles))
  if (length(miss)) stop("the allele table has no column ", paste(miss, collapse = ", "), ".", call. = FALSE)
  a <- as.data.frame(lapply(as.list(alleles), as.vector), stringsAsFactors = FALSE)
  for (x in c("locus", "allele", "accession", "species")) a[[x]] <- as.character(a[[x]])
  num <- suppressWarnings(as.numeric(a$ploidy))
  bad <- !is.na(a$ploidy) & (is.na(num) | num %% 1 != 0)
  if (any(bad)) {
    stop("ploidy must be a whole number; found: ", paste(unique(a$ploidy[bad]), collapse = ", "), call. = FALSE)
  }
  a$ploidy <- as.integer(num)
  a
}

#' Draft an allele table from gene trees
#'
#' @param trees Gene trees (anything accepted by [read_gene_trees()], or
#'   [tree_sets()]).
#' @param accessions Optional character vector of accession codes. The longest
#'   code that prefixes a tip label wins; no match gives `NA` and the note
#'   "no matching accession". Without codes the accession is guessed from the
#'   tip label by removing one trailing `_<digits>` (the allele number) and then
#'   one trailing `_<locus name>`; such rows are noted "guessed".
#' @param file Optional CSV path to write.
#' @return The draft table (invisibly). Ploidy is left `NA` to be filled in.
#' @export
allele_table_template <- function(trees, accessions = NULL, file = NULL) {
  trees <- first_trees(trees)
  loc <- rep(names(trees), vapply(trees, function(t) length(t$tip.label), 1L))
  all <- unlist(lapply(trees, function(t) t$tip.label), use.names = FALSE)
  if (is.null(accessions)) {
    acc <- character(length(all))
    for (i in seq_along(all)) {
      a <- sub("_[0-9]+$", "", all[i])
      tok <- paste0("_", loc[i])
      if (endsWith(a, tok) && nchar(a) > nchar(tok)) {
        a <- substr(a, 1L, nchar(a) - nchar(tok))
      }
      acc[i] <- if (nzchar(a)) a else all[i]
    }
    note <- rep("guessed", length(all))
  } else {
    acc <- rep(NA_character_, length(all))
    note <- rep("no matching accession", length(all))
    for (i in seq_along(all)) {
      hit <- accessions[startsWith(all[i], accessions)]
      if (length(hit)) {
        acc[i] <- hit[which.max(nchar(hit))]
        note[i] <- NA_character_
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
#' line), with or without a UTF-8 byte-order mark. The file is read as raw
#' bytes: valid UTF-8 is used as it is; otherwise the file must be converted
#' with `encoding`.
#'
#' @param file CSV with columns `locus`, `allele`, `accession`, `species`,
#'   `ploidy` (and optionally `subgenome`, see [assign_homoeologs()], and
#'   `note`). `ploidy` must be a whole number (or
#'   empty).
#' @param encoding Only used when the file is not valid UTF-8: the encoding it
#'   was saved in, e.g. `"cp1250"` (Central European Windows/Excel),
#'   `"windows-1252"` or `"latin1"`.
#' @return An `allele_table`.
#' @export
read_allele_table <- function(file, encoding = NULL) {
  bytes <- readBin(file, "raw", n = file.size(file))
  if (length(bytes) >= 3L && identical(bytes[1:3], as.raw(c(0xef, 0xbb, 0xbf)))) {
    bytes <- bytes[-(1:3)]
  }
  if (any(bytes == as.raw(0))) {
    stop("file contains NUL bytes (is it UTF-16 or a spreadsheet file?). Save it as ",
         "'CSV UTF-8' in your spreadsheet program", call. = FALSE)
  }
  txt <- rawToChar(bytes)
  if (validUTF8(txt)) {
    Encoding(txt) <- "UTF-8"
  } else if (!is.null(encoding)) {
    conv <- iconv(txt, from = encoding, to = "UTF-8")
    if (is.na(conv)) {
      stop("file could not be converted from encoding \"", encoding,
           "\"; check the encoding", call. = FALSE)
    }
    txt <- conv
    Encoding(txt) <- "UTF-8"
  } else {
    stop("file is not UTF-8 encoded. Save it as 'CSV UTF-8' in your spreadsheet ",
         "program, or pass encoding = \"cp1250\" (Central European Windows/Excel) ",
         "or encoding = \"windows-1252\" (Western)", call. = FALSE)
  }
  header <- strsplit(txt, "\r\n|\n|\r")[[1]][1]
  if (is.na(header)) header <- ""
  n_sep <- function(ch) lengths(regmatches(header, gregexpr(ch, header, fixed = TRUE)))
  sep <- if (n_sep(";") > n_sep(",")) ";" else ","
  d <- utils::read.csv(text = txt, sep = sep, stringsAsFactors = FALSE, colClasses = "character",
                       na.strings = c("", "NA"), encoding = "UTF-8")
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
  for (x in intersect(c("subgenome", "note"), names(d))) tab[[x]] <- d[[x]]
  tab
}
