# PolyploidNet and five other programs on the same simulated gene trees.
# Results and discussion: docs/tool-comparison.md in the package repository.
#
#   Rscript tool-comparison.R simulate 50 4 sim      50 data sets per case on 4
#                                                    cores; saved in folder sim
#   Rscript tool-comparison.R run 50 4 sim out       all programs; results in out
#   Rscript tool-comparison.R show 50 4 sim out      prints the tables
#   Rscript tool-comparison.R padre 50 4 sim out     PADRE with other thresholds
#   Rscript tool-comparison.R real 1 4 - out         the published example and the
#                                                    Leucanthemopsis data
#
# A further argument restricts "run" to some programs, e.g. "AllCoPol,MPAllopp".
# "simulate" needs iqtree2 in the search path and the R package phangorn.
# Programs that are not found are left out. Where they are is set by environment
# variables: PHYLONET_JAR (3.8.2, used by AllCoPol), PHYLONET_NETWORK_JAR (3.8.5,
# used for MPAllopp), ALLCOPOL (command), POLYPHEST ("python .../Polyphest.py"),
# GRAMPA ("python .../grampa.py") and PADRE (padre-cli.jar).
# AllCoPol takes by far the longest (2 to 10 minutes per data set), then MPAllopp
# for the octoploid (2 minutes).

library(PolyploidNet)
args <- commandArgs(trailingOnly = TRUE)
part <- args[1]; reps <- as.integer(args[2]); cores <- as.integer(args[3]); sim <- args[4]; out <- args[5]
only <- if (length(args) > 5) strsplit(args[6], ",")[[1]]
dir.create(if (part == "simulate") sim else out, showWarnings = FALSE)
env <- function(x) Sys.getenv(x)
quiet <- function(cmd, args, dir) {
  old <- setwd(dir); on.exit(setwd(old))
  if (system2(cmd, args, stdout = "log.txt", stderr = "err.txt", timeout = 1800) != 0) stop(basename(cmd), " failed")
  readLines("log.txt", warn = FALSE)
}
split_command <- function(x) strsplit(x, " ", fixed = TRUE)[[1]]
diploids <- c("A", "B", "C", "D", "E", "O")

# T is the polyploid, O the outgroup. Branch lengths are in coalescent units. In the
# last three cases with four genomes the polyploid's parents, or its parent and
# the next relative of it, are sister species that had split only 1 or 0.5 units
# before the polyploid formed.
cases <- list(
  "4x allo" = list(ploidy = 4L, tree = "(O:7,(((A:1,T_1:1):1,B:2):2,((C:1,T_2:1):1,D:2):2):3);"),
  "4x auto" = list(ploidy = 4L, tree = "(O:7,(((A:1,T_1:1,T_2:1):1,B:2):2,(C:2,D:2):2):3);"),
  "4x allo, close parents" = list(ploidy = 4L, tree = "(O:7,(((A:1,T_1:1):1,(B:1,T_2:1):1):2,(C:2,D:2):2):3);"),
  "4x allo, very close parents" = list(ploidy = 4L, tree = "(O:7,(((A:1,T_1:1):0.5,(B:1,T_2:1):0.5):2.5,(C:2,D:2):2):3);"),
  "4x auto, very close relative" = list(ploidy = 4L, tree = "(O:7,(((A:1,T_1:1,T_2:1):0.5,B:1.5):2.5,(C:2,D:2):2):3);"),
  "6x allo" = list(ploidy = 6L, tree = "(O:7,(((A:1,T_1:1):1,B:2):2,(((C:1,T_2:1):1,D:2):1,(E:1,T_3:1):2):1):3);"),
  "8x allo, 2 parents" = list(ploidy = 8L, tree = "(O:7,(((A:1,T_1:1,T_2:1):1,B:2):2,((C:1,T_3:1,T_4:1):1,D:2):2):3);"))

## Simulated data -----------------------------------------------------------
# One sequence per genome and per diploid species, because not all programs can
# use more; 10 loci with 500 bp; gene trees by maximum likelihood (IQ-TREE).
n_loci <- 10
sim_file <- function(case, rep) file.path(sim, sprintf("%s-%03d.rds", gsub("[ ,]+", "_", case), rep))
if (part == "simulate") {
  jobs <- expand.grid(rep = seq_len(reps), case = names(cases), stringsAsFactors = FALSE)
  jobs <- jobs[!file.exists(sim_file(jobs$case, jobs$rep)), ]
  x <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
    seed <- 2500000L + 1000L * match(jobs$case[i], names(cases)) + jobs$rep[i]
    set.seed(seed)
    true <- simulate_gene_trees(ape::multi2di(ape::read.tree(text = cases[[jobs$case[i]]]$tree)), n_loci, alleles = 1)
    d <- lapply(seq_along(true), function(l) {
      t <- true[[l]]
      t$tip.label <- sub("_a1$", "", t$tip.label)
      s <- t
      s$edge.length <- s$edge.length * 0.005                   # theta = 0.01
      a <- phangorn::simSeq(s, l = 500, type = "DNA", Q = c(1, 3, 1, 1, 3, 1), bf = c(0.3, 0.2, 0.2, 0.3))
      f <- tempfile("ml"); on.exit(unlink(paste0(f, "*")))
      phangorn::write.phyDat(a, paste0(f, ".phy"), format = "phylip")
      if (system2("iqtree2", c("-s", paste0(f, ".phy"), "-m HKY -nt 1 -redo -quiet -seed", seed), stdout = FALSE, stderr = FALSE) != 0) stop("iqtree2 failed")
      list(true = t, ml = ape::root(ape::read.tree(paste0(f, ".phy.treefile")), "O", resolve.root = TRUE))
    })
    saveRDS(stats::setNames(d, names(true)), sim_file(jobs$case[i], jobs$rep[i]))
    NULL
  }, mc.cores = cores, mc.preschedule = FALSE)
  bad <- Filter(function(y) inherits(y, "try-error"), x)
  if (length(bad)) stop(bad[[1]])
  quit()
}

## Input: gene trees with tips A, B, ..., O and T_1, T_2, ... --------------
one <- function(l) structure(l, class = "multiPhylo", names = paste0("g", seq_along(l)))
plain <- function(t) { t$edge.length <- NULL; t$node.label <- NULL; t }
labels_to <- function(g, f) one(lapply(unclass(g), function(t) { t$tip.label <- f(t$tip.label); plain(t) }))
newick <- function(g) vapply(unclass(g), ape::write.tree, "")

## The programs: each returns a MUL tree with tips T_1, T_2, ... ------------
number_copies <- function(t, label = "T") {
  i <- which(t$tip.label == label)
  if (length(i) == 1L) {            # not doubled: both copies are in one place
    t$tip.label[i] <- "both"
    return(ape::read.tree(text = sub("both", "(T_1,T_2)", ape::write.tree(plain(t)))))
  }
  t$tip.label[i] <- paste0("T_", seq_along(i))
  t
}
species_table <- function(g, ploidy) {
  al <- lapply(g, `[[`, "tip.label"); a <- unlist(al, use.names = FALSE); s <- sub("_.*", "", a)
  allele_table(rep(names(g), lengths(al)), a, s, s, ifelse(s == "T", ploidy, 2L))
}
# infer_parents(); the MUL tree gets one tip per genome, as those of the others
likelihood <- function(g, binary, ploidy, dir) {
  r <- infer_parents(g, species_table(g, ploidy), "O")
  list(mul_tree = one_tip_per_genome(r$trees[[1]]), support = min(max(r$models$support), r$parents$support))
}
# parent_probabilities(): the most probable parents
probabilities <- function(g, binary, ploidy, dir) {
  r <- parent_probabilities(g, species_table(g, ploidy), "O", cycles = 400, chains = 2, precision = NULL)
  t <- r$tree
  t$node.label <- NULL
  list(mul_tree = one_tip_per_genome(t), support = r$scenarios$probability[1])
}
one_tip_per_genome <- function(t) {
  n <- attr(t, "genomes")
  lineage <- if (is.null(names(n))) paste0("T_", seq_along(n)) else names(n)
  k <- 0
  tips <- vapply(n, function(m) { x <- paste0("T#", k + seq_len(m)); k <<- k + m; if (m > 1) paste0("(", paste(x, collapse = ","), ")") else x }, "")
  t <- ape::write.tree(plain(t))
  for (i in seq_along(tips)) t <- sub(paste0(lineage[i], "(?![0-9])"), tips[i], t, perl = TRUE)
  ape::read.tree(text = gsub("#", "_", t))
}
# assign_homoeologs(): the published criterion
polyploidnet <- function(g, binary, ploidy, dir, ...) assign_homoeologs(g, species_table(g, ploidy), "O", ...)

# The same with a check: another subgenome only if compare_subgenomes() finds
# evidence for another parent. Otherwise the copies are left together
# (autopolyploid).
checked <- function(g, binary, ploidy, dir) {
  tab <- species_table(g, ploidy)
  x <- compare_subgenomes(g, tab, "O")
  k <- 1L + sum(cumprod(x$another_parent[-1]))
  r <- assign_homoeologs(g, tab, "O", subgenomes = c(T = k))
  t <- ape::write.tree(plain(r$mul_tree))
  if (k == 1L) t <- sub("T_1", paste0("(", paste0("T_", seq_len(ploidy / 2), collapse = ","), ")"), t)
  list(mul_tree = ape::read.tree(text = t))
}

# hill climbing with restarts and 100 iterations, as its manual recommends for
# single analyses (the Java option only makes its many short runs start faster)
allcopol_settings <- "-t 0 -u 1 -i 100 -m 1 -d 1 -j=-XX:TieredStopAtLevel=1"
allcopol <- function(g, binary, ploidy, dir) {
  u <- one(lapply(seq_along(g), function(i) { t <- g[[i]]; t$tip.label <- paste0(sub("_", "x", t$tip.label), "l", i); plain(t) }))
  writeLines(newick(u), file.path(dir, "trees.nw"))
  a <- unlist(lapply(u, `[[`, "tip.label"), use.names = FALSE); s <- substr(a, 1, 1)
  writeLines(vapply(unique(s), function(k) paste(k, k, paste(a[s == k], collapse = ","), if (k == "T") ploidy else 2, sep = "\t"), ""),
             file.path(dir, "map.txt"))
  x <- quiet(env("ALLCOPOL"), c("-A map.txt -G trees.nw -S 1 -P", env("PHYLONET_JAR"), allcopol_settings, "-o O"), dir)
  t <- ape::read.tree(text = x[grep("^Species tree", x) + 1L])
  t$tip.label <- sub("^T___0*", "T_", t$tip.label)
  list(mul_tree = t, extra_lineages = as.numeric(sub(".*: *", "", grep("^Total number of extra", x, value = TRUE))))
}

# A network as MUL tree: every hybrid is written out below both parents.
unfold <- function(nwk) {
  nwk <- sub(";$", "", gsub(":[^,()]*", "", nwk))
  repeat {
    id <- regmatches(nwk, gregexpr("(?<=\\))#H[0-9]+", nwk, perl = TRUE))[[1]]
    if (!length(id)) break
    ch <- strsplit(nwk, "")[[1]]
    sub_of <- vapply(id, function(h) {
      e <- regexpr(paste0("\\)", h, "(?![0-9])"), nwk, perl = TRUE); d <- 0
      for (i in e:1) { d <- d + (ch[i] == ")") - (ch[i] == "("); if (d == 0) break }
      substr(nwk, i, e)
    }, "")
    k <- which(!grepl("#H", sub_of))[1]                       # innermost hybrid first
    h <- paste0(id[k], "(?![0-9])")
    nwk <- sub(paste0("\\)", h), ")", nwk, perl = TRUE)
    nwk <- gsub(h, sub_of[k], nwk, perl = TRUE)
  }
  ape::collapse.singles(ape::read.tree(text = paste0(nwk, ";")))
}
mpallopp <- function(g, binary, ploidy, dir) {
  n <- infer_network_phylonet(g, species_table(g, ploidy), max_reticulations = ploidy / 2 - 1, timeout = 7200)
  t <- number_copies(unfold(n$newick))
  list(mul_tree = ape::root(t, "O", resolve.root = TRUE), extra_lineages = n$extra_lineages)
}

polyphest <- function(g, binary, ploidy, dir) {
  m <- labels_to(g, function(x) sub("_.*", "", x))
  writeLines(newick(m), file.path(dir, "g.nw"))
  writeLines(m[[1]]$tip.label, file.path(dir, "set.txt"))
  cmd <- split_command(env("POLYPHEST"))
  # settings of the example in its manual
  x <- quiet(cmd[1], c(cmd[-1], "--gene_tree_file g.nw --consensus_multiset_file set.txt --filter_strategy percentile",
                       "--percentile 75 --use_near_isomorphic True --isomorphic_threshold 0.2 --output_dir ."), dir)
  f <- readLines(list.files(dir, "-polyphest.txt$", full.names = TRUE)[1])
  t <- number_copies(ape::read.tree(text = sub("^multree: *", "", grep("^multree:", f, value = TRUE))))
  list(mul_tree = ape::root(t, "O", resolve.root = TRUE))
}

padre <- function(g, binary, ploidy, dir, at_least = ceiling(length(g) / 2)) {
  # fully resolved trees: with polytomies it often crashes
  writeLines(newick(labels_to(binary, function(x) sub("_.*", "", x))), file.path(dir, "g.nw"))
  # clusters that are in at least half of the gene trees (the manual recommends no
  # number; "padre" below tries others), and of all resolved trees with them the
  # one with the fewest hybridisations (its option "-o b" does the same, but
  # often crashes)
  x <- quiet("java", c("-jar", env("PADRE"), "-i g.nw -t", at_least, "-o a"), dir)
  f <- file.path(dir, "g.nw-result")
  if (!file.exists(f)) stop("PADRE crashed")
  t <- lapply(readLines(f, warn = FALSE), function(y) number_copies(ape::read.tree(text = y)))
  h <- vapply(t, function(y) sum(mul_to_network(y, "T")$hybrids$parents - 1), 0)
  list(mul_tree = t[[which.min(h)]])
}

# GRAMPA needs a species tree in which the polyploid is once, next to one of its
# parents: one copy stays there. As the parents are not known, the polyploid is
# tried on every branch of the tree of the diploids (the one with the fewest extra
# lineages), and the result with the best score is taken.
grampa <- function(g, binary, ploidy, dir) {
  writeLines(newick(labels_to(binary, function(x) ifelse(grepl("^T_", x), sub("^T_([0-9]+)$", "\\1_T", x), paste0("1_", x)))),
             file.path(dir, "g.nw"))
  d <- plain(assign_homoeologs(binary, species_table(binary, ploidy), "O", method = "search", subgenomes = c(T = 1L))$mul_tree)
  d <- ape::drop.tip(d, "T_1")
  nodes <- setdiff(seq_len(length(d$tip.label) + d$Nnode), c(match("O", d$tip.label), length(d$tip.label) + 1L))
  trees <- lapply(nodes, function(v) {
    d$edge.length <- rep(1, nrow(d$edge))
    plain(ape::bind.tree(d, structure(list(edge = matrix(c(2L, 1L), 1), tip.label = "T", edge.length = 1, Nnode = 1L),
                                      class = "phylo"), where = v, position = 0.5))
  })
  cmd <- split_command(env("GRAMPA"))
  best <- NULL
  for (k in seq_along(trees)) {
    ape::write.tree(ape::collapse.singles(trees[[k]]), file.path(dir, "s.nw"))
    quiet(cmd[1], c(cmd[-1], "-s s.nw -g g.nw -h1 T -v 0 --overwrite -o", paste0("o", k)), dir)
    s <- utils::read.delim(file.path(dir, paste0("o", k), "grampa-scores.txt"), stringsAsFactors = FALSE)
    s <- s[order(s$score), ][1, ]
    if (is.null(best) || s$score < best$score) best <- s
  }
  t <- ape::read.tree(text = paste0(gsub("<[^>]*>", "", best$labeled.tree), ";"))
  t$tip.label <- sub("^T[+*]?$", "T", t$tip.label)
  list(mul_tree = number_copies(t))
}

tools <- list("infer_parents" = likelihood, "parent_probabilities" = probabilities, "assign_homoeologs" = polyploidnet, "assign_homoeologs + check" = checked)
if (nzchar(env("ALLCOPOL"))) tools[["AllCoPol"]] <- allcopol
if (nzchar(env("PHYLONET_NETWORK_JAR"))) tools[["MPAllopp"]] <- function(...) {
  options(PolyploidNet.phylonet = env("PHYLONET_NETWORK_JAR")); mpallopp(...)
}
if (nzchar(env("POLYPHEST"))) tools[["Polyphest"]] <- polyphest
if (nzchar(env("GRAMPA"))) tools[["GRAMPA"]] <- grampa
if (nzchar(env("PADRE"))) tools[["PADRE"]] <- padre

topology <- function(t) {
  lab <- sub("^T_[0-9]+$", "T", t$tip.label)
  f <- function(v) if (v <= length(lab)) lab[v] else
    paste0("(", paste(sort(vapply(t$edge[t$edge[, 1] == v, 2], f, "")), collapse = ","), ")")
  f(length(lab) + 1L)
}

## Real data: several alleles per species, so only three programs -----------
if (part == "real") {
  ex <- read_matlab_input(system.file("extdata", "example.txt", package = "PolyploidNet"), polyploids = c(T = 4L))
  poly <- c(LPS119_7 = 4L, LPS150_1 = 4L, LPS168_9 = 6L, LPS189 = 6L)
  le <- suppressMessages(read_matlab_input(system.file("extdata", "Input_Mainz.txt", package = "PolyploidNet"), polyploids = poly))
  le$trees <- suppressMessages(root_gene_trees(le$trees, le$alleles, "IA2170"))
  data <- c(list(list(name = "example", polyploid = "T", outgroup = "O", x = ex)),
            lapply(names(poly), function(p) list(name = "Leucanthemopsis", polyploid = p, outgroup = "IA2170", x = le)))
  # only one polyploid and the diploids
  data <- lapply(data, function(d) {
    a <- as.data.frame(d$x$alleles)
    a <- a[a$ploidy == 2 | a$accession == d$polyploid, ]
    d$trees <- one(lapply(names(d$x$trees), function(l) ape::keep.tip(d$x$trees[[l]], intersect(d$x$trees[[l]]$tip.label, a$allele[a$locus == l]))))
    names(d$trees) <- names(d$x$trees)
    d$tab <- a[paste(a$locus, a$allele) %in% unlist(lapply(names(d$trees), function(l) paste(l, d$trees[[l]]$tip.label))), ]
    d
  })
  acp <- function(d, dir) {
    clean <- function(x) gsub("[^A-Za-z0-9]", "x", x)
    u <- one(lapply(seq_along(d$trees), function(i) { t <- plain(d$trees[[i]]); t$tip.label <- paste0(clean(t$tip.label), "l", i); t$root.edge <- NULL; t }))
    writeLines(newick(u), file.path(dir, "trees.nw"))
    id <- paste0(clean(d$tab$allele), "l", match(d$tab$locus, names(d$trees)))
    k <- split(seq_along(id), d$tab$accession)
    writeLines(vapply(k, function(i) paste(clean(d$tab$accession[i[1]]), clean(d$tab$species[i[1]]), paste(id[i], collapse = ","),
                                           d$tab$ploidy[i[1]], sep = "\t"), ""), file.path(dir, "map.txt"))
    x <- quiet(env("ALLCOPOL"), c("-A map.txt -G trees.nw -S 1 -P", env("PHYLONET_JAR"), allcopol_settings, "-o", clean(d$outgroup)), dir)
    as.numeric(sub(".*: *", "", grep("^Total number of extra", x, value = TRUE)))
  }
  jobs <- expand.grid(tool = c("PolyploidNet", "PolyploidNet, search", "AllCoPol", "MPAllopp"), d = seq_along(data), stringsAsFactors = FALSE)
  r <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    d <- data[[jobs$d[j]]]; n <- unname(d$tab$ploidy[d$tab$accession == d$polyploid][1])
    dir <- tempfile("tool"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE))
    parents <- ""
    time <- system.time(score <- tryCatch(switch(jobs$tool[j],
      "PolyploidNet" = assign_homoeologs(d$trees, d$tab, d$outgroup)$extra_lineages,
      "PolyploidNet, search" = assign_homoeologs(d$trees, d$tab, d$outgroup, method = "search")$extra_lineages,
      "AllCoPol" = acp(d, dir),
      "MPAllopp" = infer_network_phylonet(d$trees, d$tab, max_reticulations = n / 2 - 1, jar = env("PHYLONET_NETWORK_JAR"),
                                          timeout = 1200)$extra_lineages),
      error = function(e) { message(jobs$tool[j], ", ", d$polyploid, ": ", conditionMessage(e)); NA }))[[3]]
    data.frame(data = d$name, polyploid = d$polyploid, ploidy = n, tool = jobs$tool[j], extra_lineages = score, seconds = round(time, 1))
  }, mc.cores = cores, mc.preschedule = FALSE)
  r <- do.call(rbind, r)
  saveRDS(r, file.path(out, "real.RDS"))
  print(r[order(r$data, r$polyploid), ], row.names = FALSE)
  quit()
}

# Gene trees of one data set: `g` with polytomies, `binary` fully resolved.
input_trees <- function(case, input, rep) {
  d <- readRDS(sim_file(case, rep))
  if (input == "true trees") { g <- one(lapply(d, `[[`, "true")); return(list(g = g, binary = g)) }
  binary <- one(lapply(d, `[[`, "ml"))
  # branches without any substitution are arbitrary: polytomies for the programs
  # that can use them
  list(g = collapse_branches(binary, length = 1e-5), binary = binary)
}
same_parents <- function(t, truth) {
  o <- polyploid_origins(t, "T"); p <- polyploid_origins(truth, "T")
  identical(sort(rep(o$closest_diploids, o$n_subgenomes)), sort(rep(p$closest_diploids, p$n_subgenomes)))
}

## PADRE with other thresholds ----------------------------------------------
if (part == "padre") {
  jobs <- expand.grid(at_least = 2:7, input = c("true trees", "ML trees"), case = names(cases), rep = seq_len(reps),
                      stringsAsFactors = FALSE)
  jobs$result <- unlist(parallel::mclapply(seq_len(nrow(jobs)), function(i) {
    x <- jobs[i, ]; y <- input_trees(x$case, x$input, x$rep)
    dir <- tempfile("tool"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE))
    t <- tryCatch(padre(y$g, y$binary, cases[[x$case]]$ploidy, dir, x$at_least)$mul_tree, error = function(e) NULL)
    if (is.null(t)) "crashed" else if (same_parents(t, ape::read.tree(text = cases[[x$case]]$tree))) "right" else "wrong"
  }, mc.cores = cores))
  jobs$case <- factor(jobs$case, names(cases))
  for (k in c("right", "crashed")) {
    cat("\n", k, ", by the number of gene trees that must have a cluster\n", sep = "")
    print(stats::ftable(tapply(jobs$result == k, jobs[c("case", "input", "at_least")], sum)))
  }
  quit()
}

if (part == "run") {
  jobs <- expand.grid(tool = names(tools), input = c("ML trees", "true trees"), case = names(cases),
                      rep = seq_len(reps), stringsAsFactors = FALSE)
  # GRAMPA knows one doubling; two programs are too slow for all data sets
  jobs <- jobs[!(jobs$tool == "GRAMPA" & !grepl("4x", jobs$case)) &
                 !(jobs$tool == "MPAllopp" & grepl("8x", jobs$case) & jobs$rep > 20) &
                 !(jobs$tool == "AllCoPol" & (jobs$input == "true trees" | jobs$rep > 20 | grepl("8x", jobs$case))), ]
  if (!is.null(only)) jobs <- jobs[jobs$tool %in% only, ]
  jobs$file <- file.path(out, sprintf("%s-%s-%s-%03d.rds", gsub("[^A-Za-z0-9]", "", jobs$tool), gsub("[^A-Za-z0-9]", "", jobs$input),
                                      gsub("[ ,]+", "_", jobs$case), jobs$rep))
  jobs <- jobs[!file.exists(jobs$file), ]
  x <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
    x <- jobs[i, ]; case <- cases[[x$case]]
    truth <- ape::read.tree(text = case$tree)
    y <- input_trees(x$case, x$input, x$rep)
    dir <- tempfile("tool"); dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE))
    time <- system.time(r <- tryCatch(suppressMessages(tools[[x$tool]](y$g, y$binary, case$ploidy, dir)), error = identity))[[3]]
    res <- cbind(x[c("tool", "input", "case", "rep")], seconds = time, failed = inherits(r, "error"), parents = NA, mul_tree = NA,
                 allo = NA, extra_lineages = NA, support = NA, message = if (inherits(r, "error")) conditionMessage(r) else "")
    if (!res$failed) {
      res$parents <- same_parents(r$mul_tree, truth)
      # (the order of three equally old branches cannot be right or wrong)
      if (!grepl("auto|8x", x$case)) res$mul_tree <- topology(r$mul_tree) == topology(truth)
      res$allo <- polyploid_origins(r$mul_tree, "T")$origin[1] == "allo"
      if (!is.null(r$extra_lineages)) res$extra_lineages <- r$extra_lineages
      if (!is.null(r$support)) res$support <- r$support
      attr(res, "tree") <- ape::write.tree(plain(r$mul_tree))
    }
    saveRDS(res, x$file)
    NULL
  }, mc.cores = cores, mc.preschedule = FALSE)
}

saved <- lapply(list.files(out, "\\.rds$", full.names = TRUE), readRDS)
r <- do.call(rbind, saved)
r$topology <- vapply(saved, function(x) if (is.null(attr(x, "tree"))) "none" else topology(ape::read.tree(text = attr(x, "tree"))), "")
r$tool <- factor(r$tool, levels = names(tools)); r$case <- factor(r$case, levels = names(cases))
show <- function(what, title, fun = mean, d = r, digits = 2) {
  cat("\n", title, "\n", sep = "")
  print(round(with(d, tapply(d[[what]], list(tool, input, case), fun)), digits), na.print = "-")
}
r$parents[r$failed] <- FALSE; r$mul_tree[r$failed & !grepl("auto|8x", r$case)] <- FALSE
show("rep", "Data sets", length)
show("parents", "All parents of the polyploid and their numbers of genomes right")
r$kind <- !r$failed & r$allo == !grepl("auto", r$case)
show("kind", "Auto- or allopolyploid right")
show("mul_tree", "Whole MUL tree right", d = droplevels(r[!grepl("auto|8x", r$case), ]))
l <- r[r$tool == "infer_parents", ]
l$sure <- cut(l$support, c(0, 0.8, 0.95, 1), c("< 0.8", "0.8-0.95", "> 0.95"))
cat("\ninfer_parents(): right results by the lowest support (number of parents, every parent)\n"); print(with(l, table(sure, right = parents, input)))
show("failed", "Failed", sum)
show("seconds", "Seconds per data set (median)", stats::median)
a <- merge(r[r$tool == "assign_homoeologs", c("input", "case", "rep", "extra_lineages")],
           r[r$tool == "AllCoPol", c("input", "case", "rep", "extra_lineages")], by = c("input", "case", "rep"))
if (nrow(a)) {
  cat("\nExtra lineages of AllCoPol compared with PolyploidNet\n")
  print(table(factor(sign(a$extra_lineages.y - a$extra_lineages.x), -1:1, c("fewer", "same", "more")), paste(a$case, a$input, sep = ", ")))
}
if (any(r$failed)) print(unique(r[r$failed, c("tool", "message")]))
cat("\nMUL trees\n")
k <- as.data.frame(table(r[c("topology", "tool", "input", "case")]), responseName = "data_sets")
k <- k[k$data_sets > 0, c("case", "input", "tool", "data_sets", "topology")]
print(k[order(k$case, k$input, k$tool, -k$data_sets), ], row.names = FALSE, right = FALSE)
