#' Assign polyploid alleles to parental subgenomes
#'
#' Reimplements the permutation / minimising-deep-coalescences method of
#' Oberprieler et al. (2017). For each polyploid accession (ploidy > 2, in
#' table order), the other polyploids are pruned from the gene trees. Step 1
#' chooses, at every locus with at least two alleles, the split of the alleles
#' into pairs with the fewest extra lineages (PhyloNet `Infer_ST_MDC` on that
#' locus). Step 2 tries every assignment of those pairs to the pseudo-diploid
#' subgenomes `<accession>_1 ... <accession>_p` across loci (the first locus is
#' fixed) and keeps the one with the fewest extra lineages over all loci.
#' Assignments that differ only by where the empty pairs go (a locus with
#' fewer alleles than the ploidy) are the same mapping and are run once. A
#' final run on the unpruned trees with every polyploid's chosen assignment
#' gives the MUL tree, which is rooted on the outgroup and scored again
#' (PhyloNet `DeepCoalCount_tree`), because the score depends on the root.
#'
#' A locus where pruning the other polyploids leaves fewer than two tips is
#' left out of that polyploid's steps 1 and 2; a lone allele of the polyploid
#' there goes to its first subgenome untested. Both are reported in `notes`.
#'
#' Ties are broken in the same order as the original MATLAB scripts (the
#' first optimum is kept) and are recorded in `ties`. In step 1 the
#' candidates of a locus are run in the sorted (C locale) order of their
#' mapping strings (`step1$mapping`), because MATLAB sorts the command lines
#' with `unique()`. In step 2 the loci are taken in MATLAB's order: loci with
#' at least two alleles of the polyploid, then loci with one allele, each in
#' gene-tree order. The first of these is fixed, the second varies fastest,
#' and the permutations come identity first, then lexicographic.
#' `step2$assignment` gives the permutation of every other locus in that
#' order (e.g. `"g2=21;g3=12"`: at g2 subgenome 1 gets pair 2).
#'
#' @param trees Gene trees (anything accepted by [read_gene_trees()]).
#' @param alleles An [allele_table()] describing every tip.
#' @param outgroup Diploid species name(s) to root the MUL tree on. If they
#'   are not monophyletic in the MUL tree, a warning is given and the tree is
#'   rooted on the first one instead; if that fails too, it keeps PhyloNet's
#'   rooting. `extra_lineages` is the score of the returned tree either way.
#' @param branch_lengths Use the gene-tree branch lengths
#'   (`Infer_ST_MDC_Time`); every tree must have them.
#' @param jar PhyloNet jar (see [phylonet_jar()]).
#' @param max_runs Stop before any Java call if steps 1 and 2 need more
#'   PhyloNet runs than this (step 2 counts distinct assignments; where the
#'   step-1 choice decides how many pairs are empty, the largest count).
#' @param workdir Folder for the NEXUS files.
#' @param keep_files Keep the files in `workdir`.
#' @return An object of class `polyploid_mdc`: `pairings`, `step1`, `step2`,
#'   `ties`, `mul_tree` (rooted `phylo`; branch lengths are PhyloNet's
#'   per-branch extra-lineage counts for this rooting), `extra_lineages` (the
#'   score of `mul_tree`), `phylonet_extra_lineages` (PhyloNet's score for its
#'   own rooting of the same tree), `notes` (character) and `settings`. With
#'   `branch_lengths = TRUE` the rooted tree cannot be rescored by the same
#'   criterion: both scores are PhyloNet's and a note says so. If the rescore
#'   fails, or with `branch_lengths = TRUE`, the branch lengths are PhyloNet's
#'   own-rooting counts carried over to the returned rooting.
#' @export
assign_homoeologs <- function(trees, alleles, outgroup, branch_lengths = FALSE,
                              jar = NULL, max_runs = 1e5,
                              workdir = tempfile("polyploidnet_"),
                              keep_files = FALSE) {
  cl <- match.call()
  validate_pipeline_args(outgroup, branch_lengths, max_runs, workdir, keep_files)
  trees <- read_gene_trees(trees)
  chk <- check_alleles(trees, alleles, outgroup)
  if (!chk$ok) {
    stop("The gene trees and the allele table do not match:\n",
         paste(utils::capture.output(print(chk)), collapse = "\n"), call. = FALSE)
  }
  alleles <- as.data.frame(alleles, stringsAsFactors = FALSE)
  alleles <- alleles[!duplicated(alleles[c("locus", "allele")]), , drop = FALSE]
  ids <- make_ids(alleles)
  tab <- ids$table
  polys <- unique(tab$accession[tab$ploidy > 2L])
  if (!length(polys)) {
    stop("The allele table has no polyploid accession (ploidy > 2).", call. = FALSE)
  }
  if (!all(outgroup %in% tab$species[tab$ploidy == 2L])) {
    stop("The outgroup must be a diploid species: ",
         paste(setdiff(outgroup, tab$species[tab$ploidy == 2L]), collapse = ", "),
         call. = FALSE)
  }
  if (branch_lengths) {
    nobl <- names(trees)[vapply(trees, function(t) is.null(t$edge.length), TRUE)]
    if (length(nobl)) {
      stop("branch_lengths = TRUE, but these gene trees have no branch lengths: ",
           paste(nobl, collapse = ", "), call. = FALSE)
    }
  }

  ctx <- list(tab = tab, ids = ids, loci = names(trees),
              tnames = paste0("g", seq_along(trees)), branch_lengths = branch_lengths,
              cmd = if (branch_lengths) "Infer_ST_MDC_Time" else "Infer_ST_MDC")
  itrees <- id_trees(trees, ctx)
  plans <- Map(plan_polyploid, polys, seq_along(polys),
               MoreArgs = list(itrees = itrees, ctx = ctx))

  n_runs <- sum(vapply(plans, function(p) p$n_step1 + p$n_step2, 0))
  if (!is.finite(n_runs) || n_runs > max_runs) {
    stop("This analysis needs ", format_run_count(n_runs),
         " PhyloNet runs (steps 1 and 2), more than max_runs = ",
         format(max_runs, scientific = FALSE), ". Use fewer loci or raise max_runs.",
         call. = FALSE)
  }

  ctx$jar <- phylonet_jar(jar)
  version <- phylonet_version(ctx$jar)
  existed <- dir.exists(workdir)
  if (!existed && !dir.create(workdir, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create workdir: ", workdir, call. = FALSE)
  }
  ctx$workdir <- workdir
  ctx$files <- new.env(parent = emptyenv())
  ctx$files$written <- character()
  if (!keep_files) {
    on.exit(if (existed) unlink(ctx$files$written) else unlink(workdir, recursive = TRUE),
            add = TRUE)
  }

  res <- lapply(plans, function(pl) {
    s1 <- run_step1(pl, ctx)
    s2 <- run_step2(pl, s1$chosen, ctx)
    list(step1 = s1, step2 = s2)
  })
  fin <- run_final(res, plans, itrees, outgroup, ctx)

  bind <- function(f) {
    x <- do.call(rbind, unname(lapply(res, f)))
    if (!is.null(x)) rownames(x) <- NULL
    x
  }
  ties <- bind(function(r) rbind(r$step1$ties, r$step2$ties))
  if (is.null(ties)) {
    ties <- data.frame(accession = character(), step = character(),
                       locus = character(), n_tied = integer())
  }
  structure(list(
    pairings = bind(function(r) r$step2$pairings),
    step1 = bind(function(r) r$step1$table),
    step2 = bind(function(r) r$step2$table),
    ties = ties,
    mul_tree = fin$tree,
    extra_lineages = fin$extra_lineages,
    phylonet_extra_lineages = fin$phylonet_extra_lineages,
    notes = as.character(c(unlist(lapply(plans, `[[`, "notes")), fin$notes)),
    settings = list(command = ctx$cmd, branch_lengths = branch_lengths,
                    phylonet_version = version, jar = ctx$jar, call = cl)
  ), class = "polyploid_mdc")
}

validate_pipeline_args <- function(outgroup, branch_lengths, max_runs, workdir, keep_files) {
  flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!is.character(outgroup) || length(outgroup) < 1L || anyNA(outgroup)) {
    stop("`outgroup` must be a character vector of species names.", call. = FALSE)
  }
  if (!flag(branch_lengths)) stop("`branch_lengths` must be TRUE or FALSE.", call. = FALSE)
  if (!flag(keep_files)) stop("`keep_files` must be TRUE or FALSE.", call. = FALSE)
  if (!is.numeric(max_runs) || length(max_runs) != 1L || is.na(max_runs) || max_runs < 1) {
    stop("`max_runs` must be a positive number.", call. = FALSE)
  }
  if (!is.character(workdir) || length(workdir) != 1L || is.na(workdir) || !nzchar(workdir)) {
    stop("`workdir` must be a folder path.", call. = FALSE)
  }
}

format_run_count <- function(n) {
  if (!is.finite(n)) return("more than 10^15")
  format(n, big.mark = ",", scientific = n >= 1e15)
}

# Everything about one polyploid (number `idx`) known before running PhyloNet.
plan_polyploid <- function(acc, idx, itrees, ctx) {
  tab <- ctx$tab
  poly <- tab$ploidy > 2L
  rows <- tab[poly & tab$accession == acc, , drop = FALSE]
  others <- tab$allele_id[poly & tab$accession != acc]
  # loci left with < 2 tips once the other polyploids are pruned are not used
  use <- vapply(itrees, function(t) length(setdiff(t$tip.label, others)) >= 2L, TRUE,
                USE.NAMES = FALSE)
  pruned <- lapply(itrees[use], function(t) {
    d <- intersect(t$tip.label, others)
    if (length(d)) ape::drop.tip(t, d) else t
  })
  pruned <- structure(pruned, names = names(itrees)[use], class = "multiPhylo")
  ploidy <- rows$ploidy[1L]
  al <- lapply(ctx$loci, function(l) rows$allele_id[rows$locus == l])
  n <- lengths(al)
  parts <- lapply(al, pair_partitions, ploidy = ploidy)
  s1 <- which(n >= 2L & use)
  # MATLAB step-2 locus order: loci with >= 2 alleles, then loci with 1 allele
  s2 <- c(s1, which(n == 1L & use))
  if (!length(s2)) {
    stop("Polyploid accession ", acc, " has no locus left with at least 2 tips once ",
         "the other polyploids are pruned.", call. = FALSE)
  }
  notes <- vapply(which(!use), function(i) {
    paste0(acc, ": locus ", ctx$loci[i], " has fewer than 2 tips once the other ",
           "polyploids are pruned and was left out of its steps 1 and 2",
           if (n[i]) paste0("; its allele ", id_to_label(al[[i]], ctx$ids), " was put in ",
                            acc, "_1 untested") else "")
  }, "")
  p <- ploidy %/% 2L
  # distinct assignments per step-2 locus (the largest over the step-1 candidates)
  n2 <- vapply(s2[-1L], function(i) max(vapply(parts[[i]], n_distinct_assignments, 0)), 0)
  list(acc = acc, idx = idx, sid = rows$species_id[1L], p = p, pruned = pruned,
       tnames = names(pruned), parts = parts, s1_loci = s1, s2_loci = s2,
       dropped = which(!use & n > 0L), notes = notes,
       n_step1 = sum(lengths(parts[s1])), n_step2 = prod(n2))
}

# Write one NEXUS file, run PhyloNet once, return the parsed results.
run_commands <- function(trees, commands, file, ctx, comment = NULL) {
  ctx$files$written <- c(ctx$files$written, file)
  write_phylonet_nexus(trees, commands, file, ctx$branch_lengths, comment = comment)
  out <- run_phylonet(file, ctx$jar)
  parse_phylonet_output(out, length(commands), commands)
}

tie_row <- function(acc, step, locus, scores) {
  n <- sum(scores == min(scores))
  if (n < 2L) return(NULL)
  data.frame(accession = acc, step = step, locus = locus, n_tied = n,
             stringsAsFactors = FALSE)
}
