#' How many different parental genomes does each polyploid need?
#'
#' Analyses every polyploid (with the diploids only) with 1, 2, 3, ...
#' subgenomes and compares the extra lineages. One subgenome means that all
#' genomes come from the same parent (autopolyploidy). If a second subgenome
#' saves many extra lineages, the polyploid needs a second parent
#' (allopolyploidy), and so on.
#'
#' This is a useful check of every result, because the best assignment into a
#' fixed number of subgenomes also tends to pull the genomes of an
#' autopolyploid apart when its relatives diverged recently. In simulations
#' with 10 loci, the MUL tree alone suggested two parents for 79% of the
#' autotetraploids when the two closest diploids had split 0.25 coalescent
#' units ago, for 28% at 0.5 and 2% at 1 unit. Asking for a saving of more than
#' 2 extra lineages reduced this to 22%, 8% and 1%, and still recognised 82%,
#' 95% and 100% of the allotetraploids (`inst/scripts/simulations.R`). This
#' limit is a rule of thumb, not a test: it depends on the number of loci and
#' alleles. [simulate_gene_trees()] can be used to examine it for a data set
#' like yours.
#'
#' For high polyploids, the number of subgenomes after which there is little
#' further saving, or after which a further subgenome only goes to a parent
#' that is already there (see the column `parents`), is an estimate of the
#' number of different parents. It can be given to [assign_homoeologs()] as
#' `subgenomes`. More subgenomes can also need more extra lineages, because each
#' of them is one more tip that the gene trees have to fit.
#'
#' @param trees,alleles,outgroup As in [assign_homoeologs()].
#' @param polyploids Names of the polyploids to analyse (default: all).
#' @param k Numbers of subgenomes to try, up to the ploidy. Default: 1 to 6,
#'   but at most ploidy / 2.
#' @param ... Further arguments for [assign_homoeologs()], such as `starts`,
#'   `iterations`, `gene_trees` or `cores`.
#' @param seed Random seed; the state of R's generator is not changed.
#' @return A data frame of class `subgenome_comparison`: `polyploid`,
#'   `subgenomes`, `extra_lineages`, `saved` (compared with one subgenome
#'   less), and `parents` (from [polyploid_origins()]).
#' @examples
#' ex <- read_matlab_input(
#'   system.file("extdata", "example.txt", package = "PolyploidNet"),
#'   polyploids = c(T = 4L))
#' compare_subgenomes(ex$trees, ex$alleles, outgroup = "O")
#' @export
compare_subgenomes <- function(trees, alleles, outgroup, polyploids = NULL, k = 1:6, ..., seed = 1L) {
  default_k <- missing(k)
  if (!is.numeric(k) || !length(k) || anyNA(k) || any(k < 1 | k %% 1 != 0)) {
    stop("`k` must be whole numbers of at least 1.", call. = FALSE)
  }
  args <- list(...)
  if (any(c("subgenomes", "method") %in% names(args)) || identical(args$engine, "phylonet")) {
    stop("`subgenomes`, `method` and engine = \"phylonet\" cannot be used here.", call. = FALSE)
  }
  opt <- run_options(args)
  opt$method <- "search"; opt$refine <- FALSE
  validate_options(outgroup, opt)
  local_seed(seed)
  sets <- as_tree_sets(trees)
  warn_gene_trees(sets, opt$gene_trees)
  ctx <- prepare_input(sets, alleles, outgroup, opt)
  all_names <- vapply(ctx$plans, `[[`, "", "name")
  if (is.null(polyploids)) polyploids <- all_names
  bad <- setdiff(polyploids, all_names)
  if (length(bad)) stop("Not a polyploid of the allele table: ", paste(bad, collapse = ", "), call. = FALSE)
  out <- rbind_all(lapply(polyploids, function(p) {
    q <- match(p, all_names)
    most <- n_subgenomes(ctx$plans[[q]]$ploidy)
    # more than ploidy / 2 only on request
    known <- ctx$tab$known[ctx$tab$species_id == ctx$plans[[q]]$sid]
    k <- k[k >= max(1L, known, na.rm = TRUE)]              # room for the known ones
    ks <- sort(unique(as.integer(k[k <= if (default_k) most else ctx$plans[[q]]$ploidy])))
    if (!length(ks)) {
      stop("`k`: ", p, " has ", max(1L, known, na.rm = TRUE), " to ", ctx$plans[[q]]$ploidy, " subgenomes.", call. = FALSE)
    }
    rbind_all(lapply(ks, function(i) {
      o <- opt
      o$subgenomes <- stats::setNames(i, p)
      cx <- prepare_input(sets, alleles, outgroup, o)
      cx$plans <- cx$plans[q]                       # the other polyploids are left out
      cx$opt <- o
      r <- assign_by_search(native_setup(cx))
      or <- origins_table(r$mul_tree, stats::setNames(i, p))
      data.frame(polyploid = p, subgenomes = i, extra_lineages = r$extra_lineages,
                 parents = paste0(or$closest_diploids, ifelse(or$n_subgenomes > 1L, paste0(" (", or$n_subgenomes, "x)"), ""),
                                  collapse = "; "), stringsAsFactors = FALSE)
    }))
  }))
  saved <- c(NA, -diff(out$extra_lineages))
  saved[!duplicated(out$polyploid) | c(NA, diff(out$subgenomes)) != 1] <- NA
  out <- data.frame(out[1:3], saved = saved, parents = out$parents, stringsAsFactors = FALSE)
  structure(out, class = c("subgenome_comparison", "data.frame"))
}

#' @export
print.subgenome_comparison <- function(x, ...) {
  d <- as.data.frame(x)
  d$extra_lineages <- fmt_num(d$extra_lineages)
  d$saved <- ifelse(is.na(d$saved), "", fmt_num(d$saved))
  # one line per row: shorten the last column to what fits
  left <- sum(vapply(names(d)[1:4], function(n) max(nchar(c(n, d[[n]]))) + 1L, 1L))
  d$parents <- trunc_line(d$parents, max(20L, getOption("width") - left - 3L))
  print.data.frame(d, row.names = FALSE, right = FALSE)
  cat("\n`saved`: extra lineages saved by one more subgenome. Savings of about 2 or\n",
      "less are no evidence for another parent.\n", sep = "")
  invisible(x)
}

#' Plot a comparison of subgenome numbers
#'
#' @param x A [compare_subgenomes()] result.
#' @param ... Passed to [graphics::matplot()].
#' @return `x`, invisibly.
#' @export
plot.subgenome_comparison <- function(x, ...) {
  polys <- unique(x$polyploid)
  ks <- sort(unique(x$subgenomes))
  m <- matrix(NA_real_, length(ks), length(polys), dimnames = list(NULL, polys))
  m[cbind(match(x$subgenomes, ks), match(x$polyploid, polys))] <- x$extra_lineages
  col <- grDevices::hcl.colors(length(polys), "Dark 3")
  args <- list(...)
  def <- list(type = "b", pch = 19, lty = 1, col = col, xlab = "number of subgenomes",
              ylab = "extra lineages", xaxt = "n")
  do.call(graphics::matplot, c(list(ks, m), args, def[setdiff(names(def), names(args))]))
  if (!"xaxt" %in% names(args)) graphics::axis(1, at = ks)
  if (length(polys) > 1L) graphics::legend("topright", legend = polys, col = col, pch = 19, bty = "n")
  invisible(x)
}
