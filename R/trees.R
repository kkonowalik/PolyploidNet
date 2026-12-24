#' Read gene trees
#'
#' Reads Newick and NEXUS files (MrBayes, BEAST, PAUP*, ...) and the tree files
#' of TNT that were saved with taxon names. Quotes around labels are removed;
#' in labels without quotes, spaces are not allowed and are dropped. Trees that
#' the file marks as unrooted (`[&U]`, `utree`) are read as unrooted, and those
#' marked as rooted (`[&R]`) as rooted.
#'
#' Support values become node labels if they are written as such (`(A,B)95:0.1`;
#' most programs), or in comments in the way of MrBayes and TreeAnnotator
#' consensus trees (`[&prob=0.95]`, `[&posterior=0.95]`), FigTree (`[&label=95]`)
#' or the branch labels of RAxML (`(A,B):0.1[95]`). Those of TNT are dropped.
#'
#' @param x A named character vector of file paths or Newick strings (an
#'   element starting with `(` is taken as Newick text), a `phylo`, or a
#'   `multiPhylo`. Names are locus names; unnamed trees become `g1..gk`.
#' @return A `multiPhylo` whose `names()` are the locus names.
#' @export
read_gene_trees <- function(x) {
  trees <- list()
  nms <- character()
  add <- function(tr_list, nm) {
    trees <<- c(trees, tr_list)
    nms <<- c(nms, nm)
  }
  if (inherits(x, "phylo")) {
    x <- structure(list(x), class = "multiPhylo")
  }
  if (inherits(x, "multiPhylo")) {
    nm <- names(x)
    if (is.null(nm)) nm <- rep("", length(x))
    add(unclass(x), nm)
  } else if (is.character(x)) {
    inn <- names(x)
    if (is.null(inn)) inn <- rep("", length(x))
    for (i in seq_along(x)) {
      el <- trimws(x[[i]])
      if (grepl(paste0("^(", COMMENT, "\\s*)*\\("), el, perl = TRUE)) {
        idx <- scan_trees(el, "the Newick text")
      } else {
        if (!file.exists(el)) stop("file not found: ", el, call. = FALSE)
        idx <- scan_trees(read_text(el), el)
      }
      tr <- parse_trees(idx)
      tr_names <- if (length(tr) > 1L && any(nzchar(idx$names))) idx$names
      k <- length(tr)
      nm <- if (nzchar(inn[i])) {
        if (k == 1L) inn[i] else if (!is.null(tr_names)) tr_names
        else paste0(inn[i], "_", seq_len(k))
      } else if (!is.null(tr_names)) tr_names else rep("", k)
      add(tr, nm)
    }
  } else {
    stop("the gene trees must be file names, a phylo or a multiPhylo (one tree per locus), or a ",
         "tree_sets object (several trees per locus, see tree_sets()).", call. = FALSE)
  }
  nms[is.na(nms)] <- ""
  blank <- !nzchar(nms)
  nms[blank] <- paste0("g", seq_along(nms))[blank]
  if (anyDuplicated(nms)) {
    stop("duplicate locus names: ",
         paste(unique(nms[duplicated(nms)]), collapse = ", "), call. = FALSE)
  }
  names(trees) <- nms
  structure(trees, class = "multiPhylo")
}

read_text <- function(file) {
  x <- readLines(file, warn = FALSE)
  if (all(validUTF8(x))) Encoding(x) <- "UTF-8" else {
    warning(file, " is not UTF-8 encoded and was read as Western European (windows-1252): ",
            "check special letters in the tip labels.", call. = FALSE)
    x <- iconv(x, "windows-1252", "UTF-8", sub = "?")
  }
  if (length(x)) x[1L] <- sub("^\ufeff", "", x[1L])
  x
}

COMMENT <- "\\[[^\\]]*\\]"

# Find the trees in the lines of a tree file (Newick, NEXUS or TNT) without
# parsing them: `newick`, `names`, `rooted` (TRUE/FALSE if the file says so,
# otherwise NA), and how to translate the tip labels.
scan_trees <- function(lines, file) {
  txt <- paste(lines, collapse = "\n")
  # comments with a semicolon would break the statements
  txt <- gsub("\\[[^\\]]*;[^\\]]*\\]", "", txt, perl = TRUE)
  st <- strsplit(txt, ";", fixed = TRUE)[[1L]]
  out <- list(file = file, tables = list(), table_of = 0L, taxlabels = NULL)
  lead <- paste0("^(?:\\s|", COMMENT, ")*")
  has <- function(re, x = st) grepl(paste0("(?i)", lead, re), x, perl = TRUE)
  if (grepl("^\\s*#NEXUS", txt, ignore.case = TRUE)) {
    re <- paste0("(?i)", lead, "u?tree\\b(?:", COMMENT, "|[^=(\\[])*=")
    m <- regexpr(re, st, perl = TRUE)
    w <- which(m > 0L)
    end <- attr(m, "match.length")[w]
    head <- substr(st[w], 1L, end)
    out$newick <- substring(st[w], end + 1L, nchar(st[w]))
    out$names <- unquote(trimws(sub("(?i)^\\s*u?tree\\s*\\*?\\s*", "", perl = TRUE,
                                    sub("=$", "", gsub(COMMENT, "", head, perl = TRUE)))))
    out$rooted <- ifelse(has("utree\\b", head), FALSE, NA)
    tw <- which(has("translate\\b"))
    out$tables <- lapply(st[tw], translate_table)
    out$table_of <- findInterval(w, tw)
    tl <- which(has("taxlabels\\b"))
    if (length(tl)) out$taxlabels <- words(sub("(?i)^\\s*taxlabels", "", gsub(COMMENT, "", st[tl[1L]], perl = TRUE), perl = TRUE))
  } else {
    st <- st[grepl("[^[:space:]]", st)]
    tnt <- length(st) && (has("tread\\b", st[1L]) || (!grepl(",", txt, fixed = TRUE) &&
      grepl("\\([^()]*[^()[:space:]]\\s+[^)[:space:]]", txt, perl = TRUE)))
    if (tnt) {
      st[1L] <- sub("(?i)^\\s*tread\\s*('[^']*')?", "", st[1L], perl = TRUE)
      st <- unlist(strsplit(st, "*", fixed = TRUE))
      st <- tnt_to_newick(st[grepl("(", st, fixed = TRUE)])
    }
    ok <- grepl("(", st, fixed = TRUE)
    if (any(!ok)) {
      warning(file, ": ignored text that is not a tree: ", trunc_line(trimws(st[!ok][1L]), 40L), call. = FALSE)
    }
    st <- st[ok]
    pre <- regmatches(st, regexpr(paste0("^(?:", COMMENT, "|[^(\\[])*"), st, perl = TRUE))
    out$newick <- substring(st, nchar(pre) + 1L, nchar(st))
    # a number before the trees (PHYLIP) is not a name
    nm <- sub("^[0-9]+\\s+", "", trimws(gsub(paste0(COMMENT, "|="), "", pre, perl = TRUE)))
    out$names <- unquote(ifelse(grepl("^[0-9[:space:]]*$", nm), "", nm))
    out$newick <- paste0(ifelse(grepl("[&", pre, fixed = TRUE), regmatches(pre, regexpr("(\\[&[^]]*\\]|$)", pre)), ""), out$newick)
    out$rooted <- rep(NA, length(st))
  }
  out$rooted[has("\\[&R\\]", out$newick)] <- TRUE
  out$rooted[has("\\[&U\\]", out$newick)] <- FALSE
  if (!length(out$newick)) stop("no trees found in ", file, call. = FALSE)
  out
}

# TNT separates branches by spaces: "(A (B (C D )))".
tnt_to_newick <- function(x) {
  x <- gsub("\\)\\s*[/=][0-9./\\[\\]]*", ")", x, perl = TRUE)        # support values
  x <- gsub("\\s+", " ", trimws(x))
  x <- gsub("( ", "(", gsub(" )", ")", x, fixed = TRUE), fixed = TRUE)
  x <- gsub(" ", ",", x, fixed = TRUE)
  gsub("\\)(?=[^),])", "),", gsub("(?<=[^(,])\\(", ",(", x, perl = TRUE), perl = TRUE)
}

QUOTED <- "'(?:[^']|'')*'"

unquote <- function(x) {
  q <- grepl("^'.*'$", x)
  x[q] <- gsub("''", "'", substr(x[q], 2L, nchar(x[q]) - 1L), fixed = TRUE)
  x
}

# Words of a text, separated by spaces unless quoted. (In B's there is no quote.)
WORD <- paste0("(?<!\\S)", QUOTED, "(?=[\\s,]|$)")
words <- function(x) unquote(regmatches(x, gregexpr(paste0(WORD, "|\\S+"), x, perl = TRUE))[[1L]])

# Tokens and labels of a TRANSLATE statement.
translate_table <- function(x) {
  x <- gsub(COMMENT, "", x, perl = TRUE)
  x <- sub("(?i)^\\s*translate", "", x, perl = TRUE)
  e <- regmatches(x, gregexpr(paste0("(?:", WORD, "|[^,])+"), x, perl = TRUE))[[1L]]
  e <- lapply(e[grepl("[^[:space:]]", e)], words)
  stats::setNames(vapply(e, function(w) paste(w[-1L], collapse = " "), ""), vapply(e, `[`, "", 1L))
}

# Support values in comments as node labels, ")0.98:0.1": clade probabilities in
# consensus trees of MrBayes and TreeAnnotator (")[&prob=0.98,...]:0.1"), labels
# of FigTree (")[&label=98]:0.1"), and branch labels of RAxML ("):0.1[98]").
# Quoted labels must not be in the text any more.
clade_values <- function(x) {
  put <- function(x, re, value, rest) {
    w <- grepl(re, x, perl = TRUE)
    if (any(w)) {
      m <- gregexpr(re, x[w], perl = TRUE)
      regmatches(x[w], m) <- lapply(regmatches(x[w], m), function(old) {
        v <- value(old)
        ifelse(is.na(v), old, paste0(")", v, rest(old)))
      })
    }
    x
  }
  x <- put(x, "\\)\\s*\\[&[^\\]]*\\]", comment_value, function(old) "")
  put(x, "\\):[0-9.eE+-]+\\[[0-9./]+\\]", function(old) support_text(gsub("^.*\\[|\\]$", "", old)),
      function(old) sub("^\\)(:[^\\[]*).*", "\\1", old))
}

# The support in comments like "[&height=1,posterior=0.98]"; NA if there is none.
comment_value <- function(x) {
  out <- rep(NA_character_, length(x))
  for (key in c("posterior", "prob", "label")) {
    re <- paste0("^.*?[,&]", key, "=\"?([0-9.][0-9.eE+/-]*)\"?[,\\]].*$")
    k <- which(is.na(out) & grepl(re, x, perl = TRUE))
    out[k] <- support_text(sub(re, "\\1", x[k], perl = TRUE))
  }
  out
}

# "9.8000e-01" as "0.98", "85.30/97" as "85.3/97"; NA if it is no number.
support_text <- function(x) {
  vapply(strsplit(x, "/", fixed = TRUE), function(p) {
    v <- suppressWarnings(as.numeric(p))
    if (!length(v) || anyNA(v)) NA_character_ else paste(num_label(v), collapse = "/")
  }, "")
}

num_label <- function(x) sprintf("%.6g", x)        # not format(): options(OutDec)

# Parse the trees number `which` of a scanned file.
parse_trees <- function(idx, which = seq_along(idx$newick)) {
  x <- idx$newick[which]
  quoted <- character()
  q <- grepl("'", x, fixed = TRUE)
  if (any(q)) {
    # a quoted name starts after a bracket, comma, comment or space, not inside
    # a name such as B's
    m <- gregexpr(paste0(COMMENT, "|(?<![^(),\\s\\]])", QUOTED), x[q], perl = TRUE)
    r <- regmatches(x[q], m)
    quoted <- unique(grep("^'", unlist(r), value = TRUE))
    regmatches(x[q], m) <- lapply(r, function(y) {
      k <- match(y, quoted)
      ifelse(is.na(k), y, paste0("QuOtEd", k, "_"))
    })
    # (only comments or a name like B's may have had an apostrophe)
    names(quoted) <- sprintf("QuOtEd%d_", seq_along(quoted))
    quoted <- unquote(quoted)
  }
  x <- gsub(COMMENT, "", clade_values(x), perl = TRUE)
  x <- paste0(gsub("\\s+", "", x), ";")
  x <- gsub("'", "ApOsTrOpHe", x, fixed = TRUE)            # left: part of a name
  fail <- function(k, why) stop("cannot read tree ", which[k], " of ", idx$file, ": ", why, call. = FALSE)
  put <- function(lab, table) {
    lab <- gsub("ApOsTrOpHe", "'", lab, fixed = TRUE)
    k <- match(lab, names(table))
    lab[!is.na(k)] <- table[k[!is.na(k)]]
    unname(lab)
  }
  lapply(seq_along(x), function(k) {
    n <- nchar(gsub("[^(]", "", x[k]))
    if (n != nchar(gsub("[^)]", "", x[k]))) fail(k, "the brackets do not match")
    tr <- tryCatch(ape::read.tree(text = x[k]), error = function(e) fail(k, conditionMessage(e)))
    if (!inherits(tr, "phylo") || length(tr$tip.label) < 2L) fail(k, "it has fewer than two tips; is this a Newick, NEXUS or TNT file?")
    lab <- put(tr$tip.label, quoted)
    tb <- rep_len(idx$table_of, length(idx$newick))[which[k]]
    if (tb > 0L) {
      lab <- put(lab, idx$tables[[tb]])
    } else if (length(idx$taxlabels) && !any(lab %in% idx$taxlabels) && all(grepl("^[0-9]+$", lab))) {
      lab <- put(lab, stats::setNames(idx$taxlabels, seq_along(idx$taxlabels)))
    }
    tr$tip.label <- lab
    if (!is.null(tr$node.label)) tr$node.label <- put(tr$node.label, quoted)
    is_rooted <- ape::is.rooted(tr)
    r <- idx$rooted[which[k]]
    if (isFALSE(r) && is_rooted && length(lab) > 2L) {
      tr <- unroot_labelled(tr)
    }
    if (isTRUE(r) && !is_rooted) tr$root.edge <- 0
    tr
  })
}
