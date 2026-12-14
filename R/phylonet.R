.pn_state <- new.env(parent = emptyenv())

.pn_md5 <- c("24548ecd3ebeb9a51824a5176010fb16" = "3.8.2",
             "6ba994bdaf48a953bbb6410b5967af14" = "3.5.0")

.pn_jar_error <- paste0("PhyloNet jar not found. Download it from ",
  "https://phylogenomics.rice.edu/html/phylonet.html and call set_phylonet('<path>').")

#' Set the location of the PhyloNet jar
#'
#' Checks that the file exists and stores its path in the option
#' `PolyploidNet.phylonet`.
#'
#' @param path Path to the PhyloNet jar file.
#' @return The normalised path, invisibly.
#' @export
set_phylonet <- function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !file.exists(path)) {
    stop(.pn_jar_error, call. = FALSE)
  }
  path <- normalizePath(path)
  options(PolyploidNet.phylonet = path)
  invisible(path)
}

#' Resolve the PhyloNet jar path
#'
#' Order: the argument, then `getOption("PolyploidNet.phylonet")`, then the
#' environment variable `PHYLONET_JAR`. Also checks that Java is on the PATH.
#'
#' @param jar Optional path to the jar.
#' @return The normalised jar path.
#' @export
phylonet_jar <- function(jar = NULL) {
  if (is.null(jar)) jar <- getOption("PolyploidNet.phylonet")
  if (is.null(jar)) {
    env <- Sys.getenv("PHYLONET_JAR")
    if (nzchar(env)) jar <- env
  }
  if (is.null(jar) || !is.character(jar) || length(jar) != 1L || is.na(jar) ||
      !file.exists(jar)) {
    stop(.pn_jar_error, call. = FALSE)
  }
  if (!nzchar(Sys.which("java"))) {
    stop("Java not found on PATH; install Java (>= 8).", call. = FALSE)
  }
  normalizePath(jar)
}

#' Identify the PhyloNet version of a jar
#'
#' Uses the MD5 sum of the jar. Unknown jars give `"unknown"` and a warning,
#' once per session per jar.
#'
#' @param jar Path to the jar.
#' @return `"3.8.2"`, `"3.5.0"` or `"unknown"`.
#' @export
phylonet_version <- function(jar) {
  md5 <- unname(tools::md5sum(jar))
  v <- unname(.pn_md5[md5])
  if (is.na(v)) {
    if (is.null(.pn_state[[md5]])) {
      .pn_state[[md5]] <- TRUE
      warning("untested PhyloNet version (MD5 ", md5, "); continuing.", call. = FALSE)
    }
    return("unknown")
  }
  v
}

#' Build one PhyloNet MDC command
#'
#' @param tree_names Names of the gene trees to use.
#' @param mapping Named list: species to character vector of alleles. Species
#'   with no alleles are omitted.
#' @param branch_lengths Use `Infer_ST_MDC_Time` instead of `Infer_ST_MDC`.
#' @return A single string.
#' @keywords internal
phylonet_command <- function(tree_names, mapping, branch_lengths = FALSE) {
  mapping <- mapping[lengths(mapping) > 0L]
  if (length(mapping) == 0L) stop("The species-allele mapping is empty.", call. = FALSE)
  map <- paste0(names(mapping), ":", vapply(mapping, paste, "", collapse = ","),
                collapse = ";")
  paste0(if (branch_lengths) "Infer_ST_MDC_Time(" else "Infer_ST_MDC(",
         paste(tree_names, collapse = ","), ") -a <", map, ">;")
}

#' Write a PhyloNet NEXUS file
#'
#' @param trees Named `multiPhylo`; names are the NEXUS tree names.
#' @param commands Character vector of PhyloNet commands.
#' @param file Output path.
#' @param branch_lengths Keep branch lengths. Node labels are always removed.
#' @return `file`, invisibly.
#' @keywords internal
write_phylonet_nexus <- function(trees, commands, file, branch_lengths = FALSE) {
  nm <- names(trees)
  if (is.null(nm) || anyNA(nm) || any(!nzchar(nm))) {
    stop("Every gene tree needs a non-empty name.", call. = FALSE)
  }
  tl <- vapply(seq_along(trees), function(i) {
    tr <- trees[[i]]
    if (branch_lengths && is.null(tr$edge.length)) {
      stop("Gene tree '", nm[i], "' has no branch lengths, but branch_lengths = TRUE.",
           call. = FALSE)
    }
    tr$node.label <- NULL
    if (!branch_lengths) tr$edge.length <- NULL
    paste0("Tree ", nm[i], " = ", ape::write.tree(tr))
  }, "")
  writeLines(c("#NEXUS", "", "BEGIN TREES;", "", tl, "", "END;", "",
               "BEGIN PHYLONET;", "", commands, "", "END;"), file)
  invisible(file)
}

#' Run PhyloNet on a NEXUS file
#'
#' @param nexus_file Input file.
#' @param jar Jar path (as returned by [phylonet_jar()]).
#' @return Standard output as a character vector.
#' @keywords internal
run_phylonet <- function(nexus_file, jar) {
  if (!file.exists(nexus_file)) {
    stop("NEXUS file not found: ", nexus_file, call. = FALSE)
  }
  errfile <- tempfile("phylonet_err")
  on.exit(unlink(errfile), add = TRUE)
  out <- suppressWarnings(system2("java", c("-jar", shQuote(jar), shQuote(nexus_file)),
                                  stdout = TRUE, stderr = errfile))
  err <- if (file.exists(errfile)) readLines(errfile, warn = FALSE) else character(0)
  err <- err[!startsWith(err, "Picked up ")]
  status <- attr(out, "status")
  if (!is.null(status) && status != 0L) {
    stop("PhyloNet failed (exit status ", status, "):\n",
         paste(utils::head(c(err, out), 20), collapse = "\n"), call. = FALSE)
  }
  bad <- grep("^Exception|Error:", out, value = TRUE)
  if (length(bad) > 0L) {
    stop("PhyloNet reported an error:\n",
         paste(utils::head(c(bad, err), 20), collapse = "\n"), call. = FALSE)
  }
  as.character(out)
}

#' Parse PhyloNet MDC output
#'
#' @param lines Output lines.
#' @param n_expected Number of commands submitted.
#' @param commands Optional submitted command strings; if given, each block's
#'   species-allele mapping is checked against the corresponding command.
#' @return A data.frame with columns `command`, `tree`, `extra_lineages`.
#' @keywords internal
parse_phylonet_output <- function(lines, n_expected, commands = NULL) {
  attach_out <- function() paste0("\nPhyloNet output (first 20 lines):\n",
                                  paste(utils::head(lines, 20), collapse = "\n"))
  starts <- grep("^Infer_ST_MDC(_Time)? \\(", lines)
  if (length(starts) != n_expected) {
    stop("PhyloNet output has ", length(starts), " result blocks; expected ",
         n_expected, ".", attach_out(), call. = FALSE)
  }
  ends <- c(starts[-1L] - 1L, length(lines))
  score_re <- "extra lineages:\\s*([0-9.]+)|([0-9.]+) extra lineages in total"
  strip_map <- function(x) {
    m <- regmatches(x, regexpr("<[^>]*>", x))
    if (length(m) == 0L) return(NA_character_)
    gsub("\\s+", "", m)
  }
  command <- character(n_expected); tree <- character(n_expected)
  score <- numeric(n_expected)
  for (i in seq_len(n_expected)) {
    blk <- lines[starts[i]:ends[i]]
    command[i] <- trimws(blk[1L])
    ti <- grep("^\\(", blk)
    if (length(ti) == 0L) stop("PhyloNet output block ", i, " has no tree.", attach_out(), call. = FALSE)
    tl <- blk[ti[1L]]
    m <- regmatches(tl, regexec(score_re, tl))[[1L]]
    if (length(m) == 0L) {
      for (l in blk[-1L]) {
        m <- regmatches(l, regexec(score_re, l))[[1L]]
        if (length(m) > 0L) break
      }
    }
    if (length(m) == 0L) stop("PhyloNet output block ", i, " has no score.", attach_out(), call. = FALSE)
    score[i] <- as.numeric(if (nzchar(m[2L])) m[2L] else m[3L])
    tree[i] <- trimws(sub("\\s+[0-9.]+ extra lineages in total\\s*$", "", tl))
    if (!is.null(commands)) {
      if (length(commands) != n_expected) {
        stop("`commands` must have length n_expected.", call. = FALSE)
      }
      if (!identical(strip_map(blk[1L]), strip_map(commands[i]))) {
        stop("PhyloNet output block ", i, " does not match submitted command ", i,
             " (species-allele mapping differs).", call. = FALSE)
      }
    }
  }
  data.frame(command = command, tree = tree, extra_lineages = score,
             stringsAsFactors = FALSE)
}
