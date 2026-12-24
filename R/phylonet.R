.pn_state <- new.env(parent = emptyenv())

# Known PhyloNet releases. `mdc`: usable for engine = "phylonet"; `network`:
# has InferNetwork_MP_Allopp. Infer_ST_MDC of 3.8.5 stops with a
# ClassCastException when the best tree is not fully resolved.
.pn_versions <- data.frame(
  version = c("3.8.5", "3.8.2", "3.5.0"),
  md5 = c("e7238ffc7f760fa6296f7636c68622a6", "24548ecd3ebeb9a51824a5176010fb16",
          "6ba994bdaf48a953bbb6410b5967af14"),
  mdc = c(FALSE, TRUE, TRUE), network = c(TRUE, FALSE, FALSE),
  url = c("https://github.com/NakhlehLab/PhyloNet/releases/download/3.8.5/PhyloNet.jar",
          "https://phylogenomics.rice.edu/media/PhyloNet.jar", NA),
  stringsAsFactors = FALSE)

.pn_jar_error <- paste0("PhyloNet jar not found. Download it with install_phylonet(), or from ",
  "https://phylogenomics.rice.edu/html/phylonet.html and call set_phylonet('<path>').")

#' Set the location of the PhyloNet jar
#'
#' Checks that the file exists and stores its path in the option
#' `PolyploidNet.phylonet`. PhyloNet is only needed for `engine = "phylonet"`
#' and for [infer_network_phylonet()].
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

#' Download PhyloNet
#'
#' Downloads a PhyloNet jar (about 40 MB) from its authors, checks it, and keeps
#' it in the user's data folder for R packages, where PolyploidNet finds it.
#' PhyloNet is free software (GPL >= 3) by the Nakhleh lab, Rice University,
#' and is not part of this package; it needs Java 8 or later.
#'
#' Version 3.8.5 has the network method for allopolyploids
#' ([infer_network_phylonet()]), but its `Infer_ST_MDC` stops with an error on
#' some data sets, so `engine = "phylonet"` needs version 3.8.2. Both can be
#' installed next to each other.
#'
#' @param version `"3.8.5"` or `"3.8.2"`; several are allowed.
#' @param dir Folder for the jars. In a folder of your own, PolyploidNet finds
#'   them only until R is closed; use [set_phylonet()] in later sessions.
#' @return The paths of the jars, invisibly.
#' @export
install_phylonet <- function(version = "3.8.5", dir = phylonet_dir()) {
  ok <- .pn_versions$version[!is.na(.pn_versions$url)]
  if (!is.character(version) || !length(version) || !all(version %in% ok)) {
    stop("`version` must be one of: ", paste(ok, collapse = ", "), call. = FALSE)
  }
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  out <- vapply(version, function(v) {
    r <- .pn_versions[.pn_versions$version == v, ]
    file <- file.path(normalizePath(dir), paste0("PhyloNet_", v, ".jar"))
    if (file.exists(file) && unname(tools::md5sum(file)) == r$md5) return(file)
    tmp <- tempfile(fileext = ".jar")
    on.exit(unlink(tmp), add = TRUE)
    old <- options(timeout = max(600, getOption("timeout")))
    on.exit(options(old), add = TRUE)
    st <- tryCatch(suppressWarnings(utils::download.file(r$url, tmp, mode = "wb", quiet = TRUE)),
                   error = function(e) conditionMessage(e))
    if (!identical(st, 0L) || !file.exists(tmp)) {
      stop("Could not download PhyloNet ", v, " from ", r$url, if (is.character(st)) paste0(": ", st), call. = FALSE)
    }
    if (unname(tools::md5sum(tmp)) != r$md5) {
      stop("The file downloaded from ", r$url, " is not the PhyloNet ", v, " tested with this ",
           "package (different MD5 sum), so it was not installed. Try again: the download may ",
           "have been cut off. If a newer version has been released there, download it yourself ",
           "and use set_phylonet().", call. = FALSE)
    }
    if (!file.copy(tmp, file, overwrite = TRUE)) stop("Cannot write to ", dir, call. = FALSE)
    file
  }, "")
  .pn_state$dir <- dir
  message("PhyloNet ", paste(version, collapse = " and "), " installed in ", dir)
  invisible(unname(out))
}

phylonet_dir <- function() tools::R_user_dir("PolyploidNet", "data")

# Undamaged jars downloaded by install_phylonet(), named by version.
installed_jars <- function() {
  f <- unlist(lapply(unique(c(.pn_state$dir, phylonet_dir())), function(d) {
    stats::setNames(file.path(d, paste0("PhyloNet_", .pn_versions$version, ".jar")), .pn_versions$version)
  }))
  f <- f[file.exists(f)]
  ok <- tools::md5sum(f) == .pn_versions$md5[match(names(f), .pn_versions$version)]
  if (any(!ok)) {
    warning("damaged file, not used: ", paste(f[!ok], collapse = ", "),
            ". Run install_phylonet() again.", call. = FALSE)
  }
  f[ok]
}

#' Find the PhyloNet jar
#'
#' Order: the argument, then `getOption("PolyploidNet.phylonet")` (see
#' [set_phylonet()]), then the environment variable `PHYLONET_JAR`, then the
#' jars downloaded by [install_phylonet()]. If one of the first three points
#' to a file that does not exist, that is an error. If it is a version that
#' cannot do what is needed, a suitable downloaded version is used instead, if
#' there is one. Also checks that Java is on the PATH.
#'
#' @param jar Optional path to the jar.
#' @param need What the jar is needed for: `"mdc"` (`engine = "phylonet"`; not
#'   version 3.8.5), `"network"` ([infer_network_phylonet()]; version 3.8.3 or
#'   later) or `"any"`.
#' @return The normalised jar path.
#' @export
phylonet_jar <- function(jar = NULL, need = c("any", "mdc", "network")) {
  need <- match.arg(need)
  from <- "`jar`"
  if (is.null(jar)) {
    jar <- getOption("PolyploidNet.phylonet")
    from <- "the option PolyploidNet.phylonet"
  }
  if (is.null(jar)) {
    env <- Sys.getenv("PHYLONET_JAR")
    if (nzchar(env)) jar <- env
    from <- "the environment variable PHYLONET_JAR"
  }
  if (!is.null(jar) && (!is.character(jar) || length(jar) != 1L || is.na(jar) || !file.exists(jar))) {
    stop(.pn_jar_error, " (", from, " points to a file that does not exist: ", format(jar), ")", call. = FALSE)
  }
  suits <- function(v) need == "any" || isTRUE(.pn_versions[[need]][match(v, .pn_versions$version)]) ||
    v == "unknown"
  usable <- function() {
    f <- installed_jars()
    f[vapply(names(f), suits, TRUE)]
  }
  if (is.null(jar)) {
    jar <- usable()[1L]
    if (is.na(jar)) stop(.pn_jar_error, call. = FALSE)
  } else {
    v <- phylonet_version(jar, warn = FALSE)
    if (!suits(v)) {
      mine <- usable()
      if (!length(mine)) {
        get <- if (need == "network") "3.8.5" else "3.8.2"
        stop("PhyloNet ", v, " (", jar, ") cannot be used here: ",
             if (need == "network") "it does not have InferNetwork_MP_Allopp" else
               "its Infer_ST_MDC stops with an error on some data sets",
             ". Use PhyloNet ", get, ": install_phylonet(\"", get, "\").", call. = FALSE)
      }
      jar <- mine[1L]
    }
  }
  if (!nzchar(Sys.which("java"))) {
    stop("Java not found on PATH; install Java (>= 8).", call. = FALSE)
  }
  normalizePath(unname(jar))
}

#' Identify the PhyloNet version of a jar
#'
#' Uses the MD5 sum of the jar. Unknown jars give `"unknown"` and a warning,
#' once per session per jar.
#'
#' @param jar Path to the jar.
#' @param warn Warn about unknown jars?
#' @return `"3.8.5"`, `"3.8.2"`, `"3.5.0"` or `"unknown"`.
#' @export
phylonet_version <- function(jar, warn = TRUE) {
  md5 <- unname(tools::md5sum(jar))
  v <- .pn_versions$version[match(md5, .pn_versions$md5)]
  if (!is.na(v)) return(v)
  if (warn && is.null(.pn_state[[md5]])) {
    .pn_state[[md5]] <- TRUE
    warning("untested PhyloNet version (MD5 ", md5, "); continuing.", call. = FALSE)
  }
  "unknown"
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
  paste0(if (branch_lengths) "Infer_ST_MDC_Time(" else "Infer_ST_MDC(",
         paste(tree_names, collapse = ","), ") -a <", mapping_string(mapping), ">;")
}

#' Build a PhyloNet command that scores a fixed species tree
#'
#' `DeepCoalCount_tree {<species tree>} (<gene trees>) -a <mapping>;` counts
#' the extra lineages of the gene trees in the species tree named
#' `species_tree` (defined in the TREES block).
#'
#' @param species_tree Name of the species tree in the TREES block.
#' @inheritParams phylonet_command
#' @return A single string.
#' @keywords internal
deepcoal_command <- function(species_tree, tree_names, mapping) {
  paste0("DeepCoalCount_tree {", species_tree, "} (", paste(tree_names, collapse = ","),
         ") -a <", mapping_string(mapping), ">;")
}

mapping_string <- function(mapping) {
  mapping <- mapping[lengths(mapping) > 0L]
  if (length(mapping) == 0L) stop("The species-allele mapping is empty.", call. = FALSE)
  paste0(names(mapping), ":", vapply(mapping, paste, "", collapse = ","), collapse = ";")
}

#' Write a PhyloNet NEXUS file
#'
#' @param trees Named `multiPhylo`; names are the NEXUS tree names.
#' @param commands Character vector of PhyloNet commands.
#' @param file Output path.
#' @param branch_lengths Keep branch lengths. Node labels are always removed.
#' @param comment Optional text written as a NEXUS comment (`[...]`) on the
#'   second line; square brackets in it become parentheses.
#' @param extra_trees Optional named list of further trees (e.g. a species
#'   tree to score), written after `trees` as topology only.
#' @return `file`, invisibly.
#' @keywords internal
write_phylonet_nexus <- function(trees, commands, file, branch_lengths = FALSE,
                                 comment = NULL, extra_trees = NULL) {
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
  xt <- vapply(names(extra_trees), function(n) {
    tr <- extra_trees[[n]]
    tr$node.label <- NULL; tr$edge.length <- NULL; tr$root.edge <- NULL
    paste0("Tree ", n, " = ", ape::write.tree(tr))
  }, "", USE.NAMES = FALSE)
  if (!is.null(comment)) {
    comment <- paste0("[", chartr("[]", "()", paste(comment, collapse = " ")), "]")
  }
  writeLines(c("#NEXUS", comment, "", "BEGIN TREES;", "", tl, xt, "", "END;", "",
               "BEGIN PHYLONET;", "", commands, "", "END;"), file)
  invisible(file)
}

#' Run PhyloNet on a NEXUS file
#'
#' @param nexus_file Input file.
#' @param jar Jar path (as returned by [phylonet_jar()]).
#' @param timeout Seconds after which PhyloNet is stopped (0: no limit).
#' @return Standard output as a character vector; error output in the attribute
#'   `"stderr"` (PhyloNet can fail without an exit status).
#' @keywords internal
run_phylonet <- function(nexus_file, jar, timeout = 0) {
  if (!file.exists(nexus_file)) {
    stop("NEXUS file not found: ", nexus_file, call. = FALSE)
  }
  errfile <- tempfile("phylonet_err")
  on.exit(unlink(errfile), add = TRUE)
  out <- suppressWarnings(system2("java", c("-jar", shQuote(jar), shQuote(nexus_file)),
                                  stdout = TRUE, stderr = errfile, timeout = timeout))
  err <- if (file.exists(errfile)) readLines(errfile, warn = FALSE) else character(0)
  err <- valid_text(err)
  out[] <- valid_text(out)
  err <- err[!startsWith(err, "Picked up ")]
  status <- attr(out, "status")
  if (timeout > 0 && identical(as.integer(status), 124L)) {
    stop("PhyloNet did not finish within ", timeout, " seconds (timeout).", call. = FALSE)
  }
  if (!is.null(status) && status != 0L) {
    stop("PhyloNet failed (exit status ", status, "):\n",
         paste(utils::head(c(err, out), 20), collapse = "\n"), call. = FALSE)
  }
  bad <- grep("^Exception|Error:", out, value = TRUE)
  if (length(bad) > 0L) {
    stop("PhyloNet reported an error:\n",
         paste(utils::head(c(bad, err), 20), collapse = "\n"), call. = FALSE)
  }
  structure(as.character(out), stderr = err)
}

# File names in messages can have letters in another encoding.
valid_text <- function(x) {
  bad <- !validEnc(x)
  x[bad] <- iconv(x[bad], "latin1", "UTF-8")
  x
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
  starts <- block_starts(lines, "^Infer_ST_MDC(_Time)? \\(", n_expected, attach_out)
  ends <- c(starts[-1L] - 1L, length(lines))
  score_re <- "extra lineages:\\s*([0-9.]+)|([0-9.]+) extra lineages in total"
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
      check_echo(blk[1L], commands[i], i, attach_out)
    }
  }
  data.frame(command = command, tree = tree, extra_lineages = score,
             stringsAsFactors = FALSE)
}

#' Parse PhyloNet DeepCoalCount_tree output
#'
#' Reads the one result block of a `DeepCoalCount_tree` command: the
#' `Species_Tree#1 = ...` line and `Total number of extra lineages: N`.
#'
#' @param lines Output lines.
#' @param command Optional submitted command; if given, the echoed
#'   species-allele mapping is checked against it.
#' @return `list(tree, extra_lineages)`; `tree` is the Newick string, whose
#'   branch lengths are the extra lineages per branch.
#' @keywords internal
parse_deepcoal_output <- function(lines, command = NULL) {
  attach_out <- function() paste0("\nPhyloNet output (first 20 lines):\n",
                                  paste(utils::head(lines, 20), collapse = "\n"))
  start <- block_starts(lines, "^DeepCoalCount_tree ", 1L, attach_out)
  blk <- lines[start:length(lines)]
  if (!is.null(command)) check_echo(blk[1L], command, 1L, attach_out)
  tl <- grep("^Species_Tree#1 = ", blk, value = TRUE)
  if (length(tl) == 0L) stop("PhyloNet output block 1 has no tree.", attach_out(), call. = FALSE)
  m <- regmatches(blk, regexec("^Total number of extra lineages:\\s*([0-9.]+)", blk))
  m <- unlist(lapply(m, `[`, -1L))
  if (length(m) == 0L) stop("PhyloNet output block 1 has no score.", attach_out(), call. = FALSE)
  list(tree = trimws(sub("^Species_Tree#1 = ", "", tl[1L])), extra_lineages = as.numeric(m[1L]))
}

block_starts <- function(lines, pattern, n_expected, attach_out) {
  starts <- grep(pattern, lines)
  if (length(starts) != n_expected) {
    stop("PhyloNet output has ", length(starts), " result blocks; expected ",
         n_expected, ".", attach_out(), call. = FALSE)
  }
  starts
}

# Check the species-allele mapping echoed in block `i` against the command.
check_echo <- function(echo, command, i, attach_out) {
  strip_map <- function(x) {
    m <- regmatches(x, regexpr("<[^>]*>", x))
    if (length(m) == 0L) return(NA_character_)
    gsub("\\s+", "", m)
  }
  got <- strip_map(echo)
  if (is.na(got)) {
    stop("PhyloNet output block ", i, " has no species-allele mapping.", attach_out(),
         call. = FALSE)
  }
  if (!identical(got, strip_map(command))) {
    stop("PhyloNet output block ", i, " does not match submitted command ", i,
         " (species-allele mapping differs).", attach_out(), call. = FALSE)
  }
}
