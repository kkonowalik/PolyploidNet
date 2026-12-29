# How much accuracy is lost if the gene trees are estimated from sequences, and
# which kind of gene trees is best? Results: docs/validation.md in the package
# repository.
#
#   Rscript estimated-trees.R simulate 20 4 out     20 data sets per setting on
#                                                   4 cores, saved in folder out
#   Rscript estimated-trees.R analyse 20 4 out      the analyses of these trees
#   Rscript estimated-trees.R infer 20 4 out        infer_parents() with these trees
#   Rscript estimated-trees.R support 20 4 out      are the support values right?
#   Rscript estimated-trees.R probabilities 20 4 out  parent_probabilities() with these trees
#                                                   (every result is saved, so it can be started again)
#
# Needs iqtree2 and mb (MrBayes) in the search path and the R package phangorn.
# "simulate" takes about one minute per data set.

library(PolyploidNet)
args <- commandArgs(trailingOnly = TRUE)
part <- args[1]; reps <- as.integer(args[2]); cores <- as.integer(args[3]); out <- args[4]
dir.create(out, showWarnings = FALSE)

# Species trees in coalescent units (2 Ne generations). In all of them B is the
# sister species of A, and D that of C; the split is 1 unit older than the
# polyploid T, or 0.5 units in the "close" cases.
cases <- list(
  "4x allo" = list(ploidy = 4L, n = c(A = 1, C = 1), tree =
    "(O:7,(((A:1,T_1:1):1,B:2):2,((C:1,T_2:1):1,D:2):2):3);"),
  "4x auto" = list(ploidy = 4L, n = c(A = 2), tree =
    "(O:7,(((A:1,T_1:1,T_2:1):1,B:2):2,(C:2,D:2):2):3);"),
  "6x allo" = list(ploidy = 6L, n = c(A = 1, C = 1, E = 1), tree =
    "(O:7,(((A:1,T_1:1):1,B:2):2,(((C:1,T_2:1):1,D:2):1,(E:1,T_3:1):2):1):3);"),
  "4x allo close" = list(ploidy = 4L, n = c(A = 1, C = 1), tree =
    "(O:7,(((A:0.5,T_1:0.5):0.5,B:1):1,((C:0.5,T_2:0.5):0.5,D:1):1):5);"),
  "4x auto close" = list(ploidy = 4L, n = c(A = 2), tree =
    "(O:7,(((A:0.5,T_1:0.5,T_2:0.5):0.5,B:1):1,(C:1,D:1):1):5);"))
settings <- expand.grid(rep = seq_len(reps), sites = c(200, 500, 1500), case = names(cases), stringsAsFactors = FALSE)
# long sequences only for the first three (their gene trees are almost the true ones)
settings <- settings[!(settings$sites == 1500 & grepl("close", settings$case)), ]
settings$id <- sprintf("%s_%d_%03d", gsub(" ", "_", settings$case), as.integer(settings$sites), settings$rep)
n_loci <- 10
unit <- 0.005         # substitutions per site in one coalescent unit (theta = 0.01)

int <- function(x) format(x, scientific = FALSE, trim = TRUE)     # MrBayes reads 1e+05 as 1

estimate <- function(true, sites, seed, dir) {
  t <- true
  t$edge.length <- t$edge.length * unit
  set.seed(seed)
  # HKY model, transitions 3 times as frequent as transversions
  s <- phangorn::simSeq(t, l = sites, type = "DNA", Q = c(1, 3, 1, 1, 3, 1), bf = c(0.3, 0.2, 0.2, 0.3))
  f <- file.path(dir, "a")
  phangorn::write.phyDat(s, paste0(f, ".phy"), format = "phylip")
  phangorn::write.phyDat(s, paste0(f, ".nex"), format = "nexus")
  run <- function(cmd, args) {
    if (system2(cmd, args, stdout = FALSE, stderr = FALSE) != 0) stop(cmd, " failed in ", dir)
  }
  # maximum likelihood with 1000 ultrafast bootstrap trees
  run("iqtree2", c("-s", paste0(f, ".phy"), "-m HKY -B 1000 -wbtl -nt 1 -redo -quiet -seed", int(seed)))
  # Bayesian: 2 runs, 200,000 generations, first quarter as burn-in
  writeLines(c("begin mrbayes;", paste0("set autoclose=yes nowarn=yes seed=", int(seed), " swapseed=", int(seed), ";"),
    paste0("execute ", f, ".nex;"), "lset nst=2;", "prset brlenspr=unconstrained:exp(50);",
    paste0("mcmcp ngen=200000 samplefreq=500 printfreq=200000 diagnfreq=100000 nruns=2 nchains=2 filename=", f, ";"),
    "mcmc;", "sumt burninfrac=0.25;", "quit;", "end;"), paste0(f, ".mb"))
  run("mb", paste0(f, ".mb"))
  gen <- length(grep("^ *tree ", readLines(paste0(f, ".run1.t"))))
  if (gen < 400) stop("MrBayes stopped early in ", dir, ": ", gen, " trees")
  # parsimony: all equally parsimonious trees that the ratchet finds
  # (with branch lengths, because it does not collapse branches without changes)
  mp <- suppressMessages(phangorn::pratchet(s, trace = 0, all = TRUE, minit = 50, k = 20))
  if (inherits(mp, "phylo")) mp <- structure(list(mp), class = "multiPhylo")
  mp <- suppressMessages(phangorn::acctran(mp, s))
  mp <- structure(lapply(unclass(ape::.uncompressTipLabel(structure(mp, class = "multiPhylo"))), function(x) {
    attributes(x) <- attributes(x)[c("names", "class", "order")]; x }), class = "multiPhylo")
  one <- function(file) read_gene_trees(c(x = file))[[1]]
  mc <- utils::read.table(paste0(f, ".mcmc"), header = TRUE, comment.char = "[", fill = TRUE)
  list(true = true, ml = one(paste0(f, ".phy.treefile")), bayes = one(paste0(f, ".con.tre")),
       boot = read_tree_sets(list(x = paste0(f, ".phy.ufboot")), burnin = 0, n = 100)[[1]],
       posterior = read_tree_sets(list(x = paste0(f, c(".run1.t", ".run2.t"))), burnin = 0.25, n = 100)[[1]],
       mp = mp, variable = sum(apply(as.character(s), 2, function(x) length(unique(x)) > 1)),
       asdsf = mc[nrow(mc), ncol(mc)])
}

if (part == "simulate") {
  todo <- which(!file.exists(file.path(out, paste0(settings$id, ".rds"))))
  # one replicate of every setting first, so that partial results are balanced
  todo <- todo[order(settings$rep[todo])]
  r <- parallel::mclapply(todo, function(i) tryCatch({
    x <- settings[i, ]
    case <- match(x$case, names(cases))
    set.seed(1000 * x$rep + case)                           # same true trees for all lengths
    st <- ape::multi2di(ape::read.tree(text = cases[[x$case]]$tree))
    g <- simulate_gene_trees(st, n_loci)
    res <- lapply(seq_len(n_loci), function(l) {
      dir <- tempfile("locus"); dir.create(dir)
      on.exit(unlink(dir, recursive = TRUE))
      estimate(g[[l]], x$sites, 1e6 * x$rep + 1e5 * case + 10 * x$sites + l, dir)
    })
    names(res) <- names(g)
    saveRDS(res, file.path(out, paste0(x$id, ".rds")))
    "ok"
  }, error = function(e) conditionMessage(e)), mc.cores = cores, mc.preschedule = FALSE)
  print(table(unlist(r)))
}

one <- function(l) structure(l, class = "multiPhylo")
# Allele table of a data set: tips T_1, T_2, ... belong to the polyploid T.
table_for <- function(d, ploidy) {
  tips <- lapply(d, function(y) y$true$tip.label)
  allele <- unlist(tips, use.names = FALSE)
  sp <- sub("^T_.*", "T", sub("_a[0-9]+$", "", allele))
  allele_table(rep(names(d), lengths(tips)), allele, sp, sp, ifelse(sp == "T", ploidy, 2L))
}

if (part == "analyse") {
  # the kinds of gene trees that are compared
  kinds <- function(d, tab) {
    get <- function(what) lapply(d, `[[`, what)
    root <- function(x) suppressMessages(root_gene_trees(x, tab, "O"))
    ml <- root(one(get("ml"))); bayes <- root(one(get("bayes")))
    mp <- tree_sets(get("mp")); mp0 <- collapse_branches(mp, length = 1e-5); post <- tree_sets(get("posterior"))
    list("true trees" = one(get("true")),
      "ML" = ml, "ML, length" = collapse_branches(ml, length = 1e-5),
      "ML, length + 50%" = collapse_branches(ml, support = 50, length = 1e-5),
      "ML, length + 70%" = collapse_branches(ml, support = 70, length = 1e-5),
      "ML, length + 95%" = collapse_branches(ml, support = 95, length = 1e-5),
      "bootstrap trees" = root(tree_sets(get("boot"))),
      "bootstrap trees, length" = root(collapse_branches(tree_sets(get("boot")), length = 1e-5)),
      "Bayes consensus" = bayes, "Bayes consensus 0.95" = collapse_branches(bayes, support = 0.95),
      "posterior sample" = root(post),
      "one MP tree" = root(one(lapply(get("mp"), `[[`, 1))), "all MP trees" = root(mp),
      # without branches that have no change (PAUP* and TNT leave them out)
      "one MP tree, length" = root(one(lapply(unclass(mp0), `[[`, 1))), "all MP trees, length" = root(mp0),
      "MP strict consensus, length" = root(consensus_gene_trees(mp0, 1)))
  }
  # splits that are not in the true gene tree, and true ones that are missing
  splits <- function(t) {
    t$root.edge <- NULL
    if (ape::is.rooted(t)) t <- ape::unroot(t)
    vapply(ape::prop.part(ape::root(t, "O_a1", resolve.root = TRUE)),
           function(i) paste(sort(t$tip.label[i]), collapse = " "), "")
  }
  # Topology without the arbitrary numbers of the subgenomes
  topology <- function(t) {
    lab <- sub("^T_[0-9]+$", "T", t$tip.label)
    f <- function(v) if (v <= length(lab)) lab[v] else
      paste0("(", paste(sort(vapply(t$edge[t$edge[, 1] == v, 2], f, "")), collapse = ","), ")")
    f(length(lab) + 1L)
  }
  # kinds of trees that are in the results already are not analysed again
  old <- if (file.exists(file.path(out, "results.rds"))) readRDS(file.path(out, "results.rds"))
  done <- as.character(unique(old$trees))
  files <- file.path(out, paste0(settings$id, ".rds"))
  todo <- which(file.exists(files))
  r <- parallel::mclapply(todo, function(i) {
    d <- readRDS(files[i]); x <- settings[i, ]; case <- cases[[x$case]]
    truth <- ape::read.tree(text = case$tree)
    n <- sum(case$n)
    parent <- polyploid_origins(truth, "T")
    parent_of <- stats::setNames(rep(parent$closest_diploids, parent$n_subgenomes), unlist(strsplit(parent$subgenomes, ", ")))
    tab <- table_for(d, case$ploidy)
    k <- kinds(d, tab)
    k <- k[!names(k) %in% done]
    jobs <- expand.grid(kind = names(k), loci = c(5, 10), stringsAsFactors = FALSE)
    do.call(rbind, lapply(seq_len(nrow(jobs)), function(j) {
      kind <- jobs$kind[j]
      use <- names(d)[seq_len(jobs$loci[j])]
      g <- k[[kind]][use]
      tab <- tab[tab$locus %in% use, ]
      time <- system.time(a <- assign_homoeologs(g, tab, "O", method = "search", starts = 5, iterations = 10))[[3]]
      o <- polyploid_origins(a)
      found <- stats::setNames(rep(o$closest_diploids, o$n_subgenomes), unlist(strsplit(o$subgenomes, ", ")))
      p <- a$pairings
      members <- strsplit(p$alleles, ",", fixed = TRUE)
      right <- rep(found[paste0(p$polyploid, "_", p$subgenome)], lengths(members)) ==
        parent_of[sub("_a[0-9]+$", "", trimws(unlist(members)))]
      two <- if (n == 2L) compare_subgenomes(g, tab, "O", k = 1:2, starts = 3, iterations = 5)$saved[2] else NA
      e <- if (inherits(g, "tree_sets")) c(NA, NA) else rowMeans(vapply(use, function(l) {
        s <- splits(g[[l]]); t <- splits(d[[l]]$true)
        c(sum(!s %in% t), sum(!t %in% s))
      }, c(0, 0)))
      data.frame(case = x$case, sites = x$sites, rep = x$rep, loci = jobs$loci[j], trees = kind, wrong_branches = e[1], missing_branches = e[2],
                 mul_tree = topology(a$mul_tree) == topology(truth),
                 parents = identical(sort(unname(found)), sort(unname(parent_of))),
                 alleles = mean(right), allo = o$origin[1] == "allo", saved = two, seconds = time)
    }))
  }, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(r, inherits, TRUE, "try-error")
  if (any(bad)) print(r[bad])
  r <- rbind(old, do.call(rbind, r[!bad]))
  r$trees <- factor(r$trees, levels = unique(r$trees))
  saveRDS(r, file.path(out, "results.rds"))
}

## infer_parents() with every kind of tree ----------------------------------
if (part == "infer") {
  files <- file.path(out, paste0(settings$id, ".rds"))
  use <- which(file.exists(files) & settings$sites < 1500)
  kinds <- c("true trees", "ML, as they are", "ML", "ML, support < 70% removed", "ML, support < 95% removed", "MrBayes consensus",
             "consensus of 100 posterior trees", "average of 10 posterior trees", "consensus of all MP trees", "average of up to 10 MP trees")
  jobs <- expand.grid(kind = kinds, loci = c(5, 10), i = use, stringsAsFactors = FALSE)
  jobs <- jobs[!(grepl("average", jobs$kind) & grepl("6x", settings$case[jobs$i])), ]        # these take long
  r <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    x <- settings[jobs$i[j], ]; case <- cases[[x$case]]
    d <- readRDS(files[jobs$i[j]])[seq_len(jobs$loci[j])]
    tab <- table_for(d, case$ploidy)
    get <- function(what, n = NULL) {
      t <- lapply(d, `[[`, what)
      if (!is.null(n)) t <- tree_sets(lapply(t, function(y) y[unique(round(seq(1, length(y), length.out = n)))])) else t <- one(t)
      suppressMessages(root_gene_trees(t, tab, "O"))
    }
    g <- switch(jobs$kind[j], "true trees" = get("true"), "ML, as they are" = , "ML" = get("ml"),
                "ML, support < 70% removed" = collapse_branches(get("ml"), support = 70), "ML, support < 95% removed" = collapse_branches(get("ml"), support = 95),
                "MrBayes consensus" = get("bayes"), "consensus of 100 posterior trees" = get("posterior", 100),
                "average of 10 posterior trees" = get("posterior", 10),
                "consensus of all MP trees" = get("mp", 1000), "average of up to 10 MP trees" = get("mp", 10))
    time <- system.time(q <- infer_parents(g, tab, "O", min_length = if (jobs$kind[j] != "ML, as they are") 1e-5,
                                          sets = if (grepl("average", jobs$kind[j])) "average" else "consensus"))[[3]]
    truth <- polyploid_origins(ape::read.tree(text = case$tree), "T")
    data.frame(case = x$case, sites = x$sites, rep = x$rep, loci = jobs$loci[j], trees = jobs$kind[j],
               right = setequal(q$parents$closest_diploids, truth$closest_diploids) && nrow(q$parents) == nrow(truth),
               support = min(max(q$models$support), q$parents$support), seconds = time)
  }, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(r, inherits, TRUE, "try-error")
  if (any(bad)) print(unique(unlist(r[bad])))
  r <- do.call(rbind, r[!bad])
  r$trees <- factor(r$trees, levels = kinds)
  r$origin <- ifelse(grepl("auto", r$case), "auto", "allo")
  saveRDS(r, file.path(out, "infer.rds"))
  cat("infer_parents(): proportion of data sets with all parents right\n")
  print(round(stats::ftable(tapply(r$right, r[c("trees", "origin", "sites", "loci")], mean)), 2))
  cat("Right results by support\n")
  r$sure <- cut(r$support, c(0, 0.8, 0.95, 1), c("< 0.8", "0.8-0.95", "> 0.95"))
  print(stats::ftable(table(r[c("trees", "sure", "right")])))
  print(round(tapply(r$seconds, r[c("trees", "case")], stats::median), 2))
}

## parent_probabilities(): one final tree per locus, or a posterior sample? -------
if (part == "probabilities") {
  files <- file.path(out, paste0(settings$id, ".rds"))
  dir.create(file.path(out, "probabilities"), showWarnings = FALSE)
  kinds <- c("true trees", "ML", "ML, support < 50% removed", "consensus of 100 posterior trees", "average of 100 posterior trees")
  jobs <- expand.grid(kind = seq_along(kinds), i = which(file.exists(files) & settings$sites < 1500), loci = 5, stringsAsFactors = FALSE)
  jobs$file <- file.path(out, "probabilities", sprintf("%s_%d_%d.rds", settings$id[jobs$i], jobs$loci, jobs$kind))
  todo <- which(!file.exists(jobs$file))
  todo <- todo[order(settings$rep[jobs$i[todo]])]
  bad <- unlist(parallel::mclapply(todo, function(j) tryCatch({
    x <- settings[jobs$i[j], ]; case <- cases[[x$case]]; kind <- kinds[jobs$kind[j]]
    d <- readRDS(files[jobs$i[j]])[seq_len(jobs$loci[j])]
    tab <- table_for(d, case$ploidy)
    get <- function(what) {
      t <- lapply(d, `[[`, what)
      suppressMessages(root_gene_trees(if (what == "posterior") tree_sets(t) else one(t), tab, "O"))
    }
    g <- switch(kind, "true trees" = get("true"), "ML" = get("ml"), "ML, support < 50% removed" = collapse_branches(get("ml"), support = 50), get("posterior"))
    time <- system.time(q <- parent_probabilities(g, tab, "O", sets = if (grepl("average", kind)) "average" else "consensus",
                                                 precision = NULL, cycles = 200, chains = 2))[[3]]
    truth <- paste(sort(names(case$n)), collapse = " x ")
    sc <- q$scenarios
    p <- sum(sc$probability[sc$parents == truth])
    saveRDS(data.frame(case = x$case, sites = x$sites, rep = x$rep, loci = jobs$loci[j], trees = kind, truth = p, best = sc$parents[1],
                       p_best = sc$probability[1], right = sc$parents[1] == truth, seconds = time), jobs$file[j])
    NULL
  }, error = function(e) paste(jobs$file[j], conditionMessage(e))), mc.cores = cores, mc.preschedule = FALSE))
  if (length(bad)) print(bad)
  r <- do.call(rbind, lapply(jobs$file[file.exists(jobs$file)], readRDS))
  # only data sets with all kinds of trees
  id <- paste(r$case, r$sites, r$rep, r$loci)
  r <- r[id %in% names(which(table(id) == length(kinds))), ]
  r$trees <- factor(r$trees, levels = kinds)
  saveRDS(r, file.path(out, "probabilities.rds"))
  cat("parent_probabilities():", nrow(r) / length(kinds), "data sets\n")
  print(do.call(rbind, lapply(split(r, list(r$trees, r$sites), drop = TRUE), function(z)
    data.frame(trees = z$trees[1], sites = z$sites[1], n = nrow(z), right = mean(z$right), p_truth = mean(z$truth), log_score = mean(log(pmax(z$truth, 0.001))),
               sure = sum(z$p_best > 0.9), sure_right = mean(z$right[z$p_best > 0.9]), seconds = stats::median(z$seconds)))), digits = 2, row.names = FALSE)
}

if (part %in% c("analyse", "show")) {
  r <- readRDS(file.path(out, "results.rds"))
  cat("Data sets per setting:\n")
  print(table(unique(r[c("case", "sites", "rep")])[c("case", "sites")]))
  r$over2 <- r$saved > 2
  show <- function(what, title, d) {
    cat("\n", title, "\n", sep = "")
    d <- d[!is.na(d[[what]]), ]
    if (!nrow(d)) return(invisible())
    print(round(with(d, tapply(d[[what]], list(trees = droplevels(trees), "loci x sites" = paste(loci, "x", sites)[drop = TRUE] |>
      factor(levels = unique(paste(loci, "x", sites)[order(loci, sites)]))), mean)), 2), na.print = "-")
  }
  ten <- r[r$loci == 10, ]
  show("wrong_branches", "Wrong branches per gene tree", ten)
  show("missing_branches", "Missing branches per gene tree", ten)
  for (p in setdiff(names(cases), c("4x auto", "4x auto close"))) {
    show("alleles", paste0(p, ": alleles given to the right parent"), r[r$case == p, ])
    show("parents", paste0(p, ": all parents right"), r[r$case == p, ])
    show("mul_tree", paste0(p, ": whole MUL tree right"), r[r$case == p, ])
  }
  for (p in c("4x auto", "4x auto close")) {
    show("allo", paste0(p, ": MUL tree wrongly says allopolyploid"), r[r$case == p, ])
    show("over2", paste0(p, ": second subgenome saves more than 2 (wrong)"), r[r$case == p, ])
  }
  for (p in c("4x allo", "4x allo close")) show("over2", paste0(p, ": second subgenome saves more than 2 (right)"), r[r$case == p, ])
  cat("\nSeconds per analysis with 10 loci\n")
  print(round(tapply(ten$seconds, ten$trees, mean), 2))
}

# Support of the closest diploid of every subgenome, from bootstrapping the loci
# (ML trees without branches of zero length), or from drawing trees from the
# posterior samples as well. How often are parents with a given support right?
if (part == "support") {
  todo <- which(file.exists(file.path(out, paste0(settings$id, ".rds"))) & settings$sites < 1500)
  jobs <- merge(data.frame(i = todo), expand.grid(loci = c(5, 10), type = c("bootstrap", "both"), stringsAsFactors = FALSE))
  r <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    x <- settings[jobs$i[j], ]; case <- cases[[x$case]]
    d <- readRDS(file.path(out, paste0(x$id, ".rds")))[seq_len(jobs$loci[j])]
    tab <- table_for(d, case$ploidy)
    g <- if (jobs$type[j] == "both") tree_sets(lapply(d, `[[`, "posterior")) else one(lapply(d, `[[`, "ml"))
    g <- suppressMessages(root_gene_trees(g, tab, "O"))
    if (jobs$type[j] != "both") g <- collapse_branches(g, length = 1e-5)
    s <- homoeolog_support(g, tab, "O", type = jobs$type[j], replicates = 50, starts = 3, iterations = 5)$closest
    s <- s[order(-s$frequency), ]
    s <- s[!duplicated(s$subgenome), ]
    data.frame(x[c("case", "sites", "rep")], jobs[j, c("loci", "type")], frequency = s$frequency,
               right = s$closest_diploids %in% names(case$n), row.names = NULL)
  }, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(r, inherits, TRUE, "try-error")
  if (any(bad)) print(r[bad])
  saveRDS(do.call(rbind, r[!bad]), file.path(out, "support.rds"))
}
if (part %in% c("support", "show") && file.exists(file.path(out, "support.rds"))) {
  r <- readRDS(file.path(out, "support.rds"))
  r$support <- cut(r$frequency, c(0, 0.5, 0.7, 0.9, 0.95, 1), right = FALSE, include.lowest = TRUE)
  for (t in unique(r$type)) {
    cat("\nSupport (", t, "): proportion of right parents, and number of subgenomes\n", sep = "")
    d <- r[r$type == t, ]
    k <- ifelse(grepl("close", d$case), "close parents", "distant parents")
    print(round(tapply(d$right, list(d$support, k), mean), 2)); print(table(d$support, k))
  }
}
