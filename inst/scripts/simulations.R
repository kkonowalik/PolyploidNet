# Simulations that show what PolyploidNet can and cannot resolve. Results and
# discussion: docs/validation.md in the package repository.
#
#   Rscript simulations.R paper 25     the simulation design of Oberprieler et
#                                      al. (2017), 25 replicates per setting
#   Rscript simulations.R ploidy 10    4x to 22x, 10 replicates each
#   Rscript simulations.R auto 100     auto- against allotetraploids
#   Rscript simulations.R chance 100   infer_parents() and the rule of
#                                      compare_subgenomes(), 3x to 12x
#   Rscript simulations.R parents 50   polyploids as parents of polyploids
#
# An optional third argument is the number of processor cores. The parts "ploidy"
# and "chance" can be restricted with a fourth one, e.g. "split == 1". They save
# the result of every data set in the file given by the environment variable SAVE.

library(PolyploidNet)
args <- commandArgs(trailingOnly = TRUE)
part <- if (length(args) >= 1) args[1] else "auto"
reps <- if (length(args) >= 2) as.integer(args[2]) else 20L
cores <- if (length(args) >= 3) as.integer(args[3]) else 1L
if (.Platform$OS.type == "windows") cores <- 1L

# Allele table for simulated gene trees: tips T_1, T_2, ... belong to polyploid T.
table_for <- function(g, ploidy) {
  tips <- lapply(g, function(t) t$tip.label)
  allele <- unlist(tips, use.names = FALSE)
  sp <- sub("^T_.*", "T", sub("_a[0-9]+$", "", allele))
  allele_table(rep(names(g), lengths(tips)), allele, sp, sp, ifelse(sp == "T", ploidy, 2L))
}
run <- function(jobs, fun) do.call(rbind, parallel::mclapply(jobs, fun, mc.cores = cores))
num <- function(x) format(x, digits = 12, trim = TRUE, scientific = FALSE)

## The design of the 2017 paper (Table 2) ---------------------------------
# Diploids A, B, C and the outgroup O split 100,000, 200,000 and 300,000
# generations ago; the tetraploid T formed t2 generations after its parents
# split from the diploids (three scenarios), two alleles per species.
paper_tree <- function(scenario, t2, Ne) {
  t3 <- if (scenario < 3) 1e5 - t2 else 2e5 - t2
  s <- switch(scenario,
    "((((A:@t3,T_1:@t3):@t2,(B:@t3,T_2:@t3):@t2):@1,C:@2):@1,O:@3);",
    "((((A:@t3,T_1:@t3):@t2,B:@1):@1,(C:@t3,T_2:@t3):@r2):@1,O:@3);",
    "((((A:@1,B:@1):@r1,T_1:@t3):@t2,(C:@t3,T_2:@t3):@t2):@1,O:@3);")
  v <- c("@t3" = t3, "@t2" = t2, "@r2" = 2e5 - t3, "@r1" = t3 - 1e5, "@1" = 1e5, "@2" = 2e5, "@3" = 3e5)
  for (k in names(v)) s <- gsub(k, num(v[[k]] / (2 * Ne)), s, fixed = TRUE)
  ape::read.tree(text = s)
}
# topology without the arbitrary subgenome numbers
topology <- function(t) {
  lab <- sub("^T_[0-9]+$", "T", t$tip.label)
  f <- function(v) if (v <= length(lab)) lab[v] else
    paste0("(", paste(sort(vapply(t$edge[t$edge[, 1] == v, 2], f, "")), collapse = ","), ")")
  f(length(lab) + 1L)
}
table2 <- c(.73,.98,.99,.32,.61,.61,.15,.21,.23,.94,1,1,.36,.81,.80,.15,.26,.30,1,1,1,.50,.88,.92,.16,.25,.34,
            1,1,1,.72,.93,.92,.17,.41,.39,.89,.99,1,.36,.61,.81,.15,.20,.18,.98,1,1,.54,.87,.90,.20,.20,.23,
            1,1,1,.66,.97,.99,.16,.34,.37,1,1,1,.85,.99,.99,.15,.32,.39,.74,1,1,.23,.44,.61,.05,.08,.03,
            .93,1,1,.27,.72,.83,.05,.07,.07,.98,1,1,.25,.67,.84,.03,.03,.07,.87,1,1,.29,.65,.70,.04,.03,.05)

if (part == "paper") {
  d <- expand.grid(loci = c(2, 6, 10), Ne = c(1e4, 1e5, 1e6), t2 = c(2e4, 4e4, 6e4, 8e4), scenario = 1:3)
  jobs <- expand.grid(rep = seq_len(reps), i = seq_len(nrow(d)))
  m <- run(seq_len(nrow(jobs)), function(j) {
    x <- d[jobs$i[j], ]
    set.seed(j)
    st <- paper_tree(x$scenario, x$t2, x$Ne)
    g <- simulate_gene_trees(st, x$loci)
    tab <- table_for(g, 4L)
    a <- assign_homoeologs(g, tab, "O", method = "permutation")
    b <- assign_homoeologs(g, tab, "O", method = "search", starts = 3, iterations = 5)
    c(permutation = topology(a$mul_tree) == topology(st), search = topology(b$mul_tree) == topology(st),
      search_lower = b$extra_lineages < a$extra_lineages, search_higher = b$extra_lineages > a$extra_lineages)
  })
  a <- stats::aggregate(as.data.frame(m), list(i = jobs$i), mean)
  d <- cbind(d, paper = table2, a[-1])
  mean2 <- function(f) print(stats::aggregate(f, d, function(x) round(mean(x), 2)))
  cat("Proportion of data sets with the correct MUL tree\n")
  mean2(cbind(paper, permutation, search) ~ loci + Ne)
  mean2(cbind(paper, permutation, search) ~ scenario)
  cat("All settings:", paste(names(d)[5:7], round(colMeans(d[5:7]), 3)), "\n")
  cat("Correlation of the 108 settings with the paper:", round(stats::cor(d$paper, d$permutation), 3), "\n")
  cat("The search method found a lower score than the permutation method in ",
      round(100 * mean(d$search_lower), 1), "% of the data sets, a higher one in ",
      round(100 * mean(d$search_higher), 1), "%\n", sep = "")
}

## High ploidies -----------------------------------------------------------
# Ten diploids in five sister pairs plus an outgroup. The polyploid's genomes
# come from up to six of them; `gap` is the time (in coalescent units) between
# the formation of the polyploid and the split of its parent from the sister
# species. A share of the alleles can be missing.
if (part == "ploidy") {
  parents <- list("4x" = c(A = 1, C = 1), "6x" = c(A = 2, C = 1), "8x" = c(A = 2, C = 1, E = 1),
                  "12x" = c(A = 2, C = 2, E = 1, G = 1), "16x" = c(A = 3, C = 2, E = 2, G = 1),
                  "22x" = c(A = 3, C = 3, E = 2, G = 1, H = 1, I = 1))
  sim_tree <- function(p, gap) {
    s <- "(O:9,((((A:@,B:@):1,(C:@,D:@):1):1,((E:@,F:@):1,(G:@,H:@):1):1):1,(I:@,J:@):3):1);"
    j <- 0
    for (d in LETTERS[1:10]) {
      n <- if (d %in% names(p)) p[[d]] else 0
      new <- if (n) sprintf("(%s):%s", paste0(c(d, paste0("T_", j + seq_len(n))), ":0.2", collapse = ","), num(gap)) else
        paste0(d, ":", num(gap + 0.2))
      j <- j + n
      s <- sub(paste0(d, ":@"), new, s, fixed = TRUE)
    }
    ape::multi2di(ape::read.tree(text = s))
  }
  # sequences per genome; with two, a 22x polyploid has 22 alleles per locus
  d <- expand.grid(ploidy = names(parents), gap = c(1, 0.25), missing = c(0, 0.4), sequences = 1:2, stringsAsFactors = FALSE)
  if (length(args) >= 4) d <- d[eval(parse(text = args[4]), d), ]            # e.g. "sequences == 1 & gap == 1"
  jobs <- expand.grid(rep = seq_len(reps), i = seq_len(nrow(d)))
  jobs <- jobs[order(jobs$rep, -jobs$i), ]
  m <- run(seq_len(nrow(jobs)), function(j) {
    x <- d[jobs$i[j], ]
    set.seed(1000 * as.integer(rownames(x)) + jobs$rep[j])
    p <- parents[[x$ploidy]]
    n <- as.integer(sub("x", "", x$ploidy))
    st <- sim_tree(p, x$gap)
    g <- simulate_gene_trees(st, 8, alleles = stats::setNames(ifelse(startsWith(st$tip.label, "T_"), x$sequences, 2), st$tip.label))
    for (i in seq_along(g)) {
      t <- g[[i]]$tip.label
      drop <- t[startsWith(t, "T_") & stats::runif(length(t)) < x$missing]
      if (length(drop)) g[[i]] <- ape::drop.tip(g[[i]], drop)
    }
    tab <- table_for(g, n)
    truth <- stats::setNames(rep(names(p), p), paste0("T_", seq_len(sum(p))))
    origin <- function(allele) truth[sub("_a[0-9]+$", "", allele)]
    right <- function(o, sets) identical(rep(o$closest_diploids, sets)[order(rep(o$closest_diploids, sets))], sort(unname(truth)))
    # closest diploid of the subgenome of every allele against the true parent
    t1 <- system.time(r <- assign_homoeologs(g, tab, "O", method = "search", starts = 4, iterations = 5))[["elapsed"]]
    o <- polyploid_origins(r)
    near <- stats::setNames(rep(o$closest_diploids, o$n_subgenomes), unlist(strsplit(o$subgenomes, ", ")))
    al <- strsplit(r$pairings$alleles, ",")
    t2 <- system.time(q <- infer_parents(g, tab, "O"))[["elapsed"]]
    c(assign_alleles = mean(near[paste0("T_", rep(r$pairings$subgenome, lengths(al)))] == origin(unlist(al))),
      infer_alleles = mean(q$alleles$parent == origin(q$alleles$allele)),
      assign_all = right(o, o$n_subgenomes), infer_all = right(q$parents, q$parents$sets / 2),
      infer_which = setequal(q$parents$closest_diploids, names(p)), infer_support = max(q$models$support),
      assign_s = t1, infer_s = t2)
  })
  if (nzchar(Sys.getenv("SAVE"))) saveRDS(cbind(d[jobs$i, ], rep = jobs$rep, m), Sys.getenv("SAVE"))
  a <- stats::aggregate(as.data.frame(m), list(i = jobs$i), mean)
  cat("assign_homoeologs() and infer_parents(): alleles assigned to the right parent; all parents and their numbers of\n",
      "genomes right; all parents right; support; seconds\n", sep = "")
  print(cbind(d, round(a[-1], 2)), row.names = FALSE)
}

## Autopolyploid or allopolyploid? ----------------------------------------
# A and B split x coalescent units ago; T formed at 0.3 x from A alone (auto)
# or from A and B (allo). Compared: the MUL tree alone, and the extra lineages
# saved by a second subgenome (compare_subgenomes()).
if (part == "auto") {
  d <- expand.grid(origin = c("auto", "allo"), split = c(0.25, 0.5, 1), loci = c(5, 10), stringsAsFactors = FALSE)
  jobs <- expand.grid(rep = seq_len(reps), i = seq_len(nrow(d)))
  m <- run(seq_len(nrow(jobs)), function(j) {
    x <- d[jobs$i[j], ]
    set.seed(j)
    s <- if (x$origin == "auto") "((((A:0.3,(T_1:0.15,T_2:0.15):0.15):0.7,B:1):1,C:2):2,O:4);" else
      "((((A:0.3,T_1:0.3):0.7,(B:0.3,T_2:0.3):0.7):1,C:2):2,O:4);"
    st <- ape::read.tree(text = s)
    st$edge.length <- st$edge.length * x$split
    g <- simulate_gene_trees(st, x$loci)
    tab <- table_for(g, 4L)
    r <- assign_homoeologs(g, tab, "O")
    k <- compare_subgenomes(g, tab, "O", starts = 4, iterations = 5)
    c(tree_says_allo = polyploid_origins(r)$origin[1] == "allo", saved_over_2 = k$saved[2] > 2)
  })
  a <- stats::aggregate(as.data.frame(m), list(i = jobs$i), mean)
  cat("Proportion of data sets called allopolyploid\n")
  print(cbind(d, round(a[-1], 2)))
}

# How often do infer_parents() and the column `another_parent` of
# compare_subgenomes() find another parent? Polyploids with
# `genomes` genomes from A alone (auto) or about half from A and half from its
# sister species B (allo), with 1 or 2 sequences per genome (`poly`; 1.5: a
# triploid with 2 + 1), 1, 2 or 4 pooled accessions, 1 or 2 sequences per diploid
# species, and some missing alleles. A third subgenome (`k` = 3) never has a parent
# of its own.
if (part == "chance") {
  full <- function(..., diploids = 2, split = c(0.5, 1)) expand.grid(
    diploids = diploids, origin = c("auto", "allo"), split = split, loci = c(5, 10, 20), ..., stringsAsFactors = FALSE)
  d <- rbind(full(genomes = c(2, 3, 4, 6), poly = 1:2, accessions = 1, missing = 0),
             full(genomes = 2, poly = 1, accessions = c(2, 4), missing = 0),
             full(genomes = 2:3, poly = 2, accessions = 1, missing = 0.25),
             full(genomes = 3, poly = 1, accessions = c(2, 4), missing = 0),
             full(genomes = 2, poly = 1.5, accessions = 1, missing = 0),
             full(genomes = 2, poly = 1, accessions = 1, missing = 0, diploids = 1),
             full(genomes = 2, poly = 1:2, accessions = 1, missing = 0, split = 0.25))
  if (length(args) >= 4) d <- d[eval(parse(text = args[4]), d), ]            # e.g. "genomes == 2"
  jobs <- expand.grid(rep = seq_len(reps), i = seq_len(nrow(d)))
  jobs <- jobs[order(jobs$rep), ]                       # spread the slow ones over the cores
  clade <- function(v) if (length(v) > 1) paste0("(", paste0(v, ":0.15", collapse = ","), "):0.15") else paste0(v, ":0.3")
  m <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    x <- d[jobs$i[j], ]
    set.seed(1000 * as.integer(rownames(x)) + jobs$rep[j])
    tips <- paste0("T_", seq_len(x$genomes)); a <- seq_len(ceiling(x$genomes / 2))
    st <- ape::read.tree(text = if (x$origin == "auto") paste0("((((A:0.3,", clade(tips), "):0.7,B:1):1,C:2):2,O:4);") else
      paste0("((((A:0.3,", clade(tips[a]), "):0.7,(B:0.3,", clade(tips[-a]), "):0.7):1,C:2):2,O:4);"))
    st$edge.length <- st$edge.length * x$split
    n <- if (x$poly == 1.5) 2:1 else rep(x$poly * x$accessions, x$genomes)
    g <- simulate_gene_trees(st, x$loci, alleles = c(stats::setNames(rep(x$diploids, 4), c("A", "B", "C", "O")), stats::setNames(n, tips)))
    if (x$missing > 0) g[] <- lapply(g, function(t) {
      p <- grep("^T_", t$tip.label, value = TRUE)
      gone <- utils::head(p[stats::runif(length(p)) < x$missing], length(p) - 2)       # at least 2 stay
      if (length(gone)) ape::drop.tip(t, gone) else t
    })
    tab <- as.data.frame(table_for(g, if (x$poly == 1.5) 3L else 2L * as.integer(x$genomes)))
    p <- tab$species == "T"
    tab$accession[p] <- paste0("T", (as.integer(sub(".*_a", "", tab$allele[p])) - 1) %% x$accessions)
    k <- compare_subgenomes(g, tab, "O", k = seq_len(min(3, x$genomes)), starts = 3, iterations = 5, pool_accessions = x$accessions > 1)[-1, ]
    time <- system.time(q <- infer_parents(g, tab, "O", pool_accessions = x$accessions > 1))[["elapsed"]]
    data.frame(x, k = k$subgenomes, infer_parents = sum(q$models$best * q$models$n_parents) >= k$subgenomes,
               right = identical(q$parents$closest_diploids[order(q$parents$closest_diploids)], if (x$origin == "auto") "A" else c("A", "B")),
               support = max(q$models$support), seconds = time, saved = k$saved, by_chance = k$by_chance, more_saved = k$saved > k$by_chance,
               another_parent = k$another_parent, row.names = NULL)
  }, mc.cores = cores)
  m <- do.call(rbind, m)
  a <- stats::aggregate(m[c("infer_parents", "right", "support", "seconds", "saved", "by_chance", "another_parent")],
                        m[c("origin", "k", "genomes", "poly", "accessions", "missing", "diploids", "split", "loci")], mean)
  cat("Means and proportions of data sets\n")
  print(cbind(a[1:9], round(a[-(1:9)], 2))[do.call(order, a[1:9]), ], row.names = FALSE)
  if (nzchar(Sys.getenv("SAVE"))) saveRDS(m, Sys.getenv("SAVE"))
}

## Polyploids as parents of polyploids ------------------------------------
# T is a tetraploid from A and B. The other polyploids come from it, except in
# "independent", where the octoploid X comes from A and B as well, at the same
# time as T but on its own. All times are multiplied by `scale`.
if (part == "parents") {
  cases <- list(
    "8x = 4x doubled" = list(ploidy = c(T = 4L, X = 8L), true = "T (2x)", tree =
      "(O:9,(((A:2,(T_1:1,X_1:1,X_2:1):1):2,(B:2,(T_2:1,X_3:1,X_4:1):1):2):2,(C:4,D:4):2):3);"),
    "6x = 4x + 2x" = list(ploidy = c(T = 4L, X = 6L), true = "T; near C", tree =
      "(O:9,(((A:2,(T_1:1,X_1:1):1):2,(B:2,(T_2:1,X_2:1):1):2):2,((C:1,X_3:1):3,D:4):2):3);"),
    "12x = 8x + 4x, 8x = 4x + 4x" = list(ploidy = c(T = 4L, U = 4L, E = 8L, X = 12L), true = "E; T", tree = paste0(
      "(O:12,(((A:3,((T_1:1,X_5:1):1,(E_1:1,X_1:1):1):1):2,(B:3,((T_2:1,X_6:1):1,(E_2:1,X_2:1):1):1):2):2,",
      "((C:3,(U_1:2,(E_3:1,X_3:1):1):1):2,(D:3,(U_2:2,(E_4:1,X_4:1):1):1):2):2):5);")),
    "8x and 4x independent" = list(ploidy = c(T = 4L, X = 8L), true = NA, tree =
      "(O:9,(((A:2,T_1:2,(X_1:1,X_2:1):1):2,(B:2,T_2:2,(X_3:1,X_4:1):1):2):2,(C:4,D:4):2):3);"))
  d <- expand.grid(case = names(cases), scale = c(0.5, 1), loci = c(5, 10), stringsAsFactors = FALSE)
  jobs <- expand.grid(rep = seq_len(reps), i = seq_len(nrow(d)))
  m <- run(seq_len(nrow(jobs)), function(j) {
    x <- d[jobs$i[j], ]; case <- cases[[x$case]]
    set.seed(j)
    st <- ape::multi2di(ape::read.tree(text = case$tree))
    st$edge.length <- st$edge.length * x$scale
    g <- simulate_gene_trees(st, x$loci)
    tips <- lapply(g, function(t) t$tip.label)
    sp <- sub("_.*", "", unlist(tips))
    tab <- allele_table(rep(names(g), lengths(tips)), unlist(tips), sp, sp,
                        ifelse(sp %in% names(case$ploidy), case$ploidy[sp], 2L))
    r <- assign_homoeologs(g, tab, "O", method = "search", starts = 4, iterations = 5)
    # bootstrap with a quick search; too slow to repeat often for the 12x
    f <- NA
    if (max(case$ploidy) < 12) {
      s <- homoeolog_support(g, tab, "O", replicates = 20, method = "search", starts = 2, iterations = 2)
      s <- s$polyploid_parents
      f <- sum(s$frequency[s$polyploid == "X" & s$parent == "T"])
    }
    p <- polyploid_parents(r)
    p <- p[p$polyploid == "X", ]
    c(correct = !is.na(case$true) && identical(paste0(ifelse(p$type == "polyploid", "", "near "), p$parent,
                                                      ifelse(p$copies > 1, paste0(" (", p$copies, "x)"), ""), collapse = "; "), case$true),
      T_is_parent = "T" %in% p$parent[p$type == "polyploid"], support_for_T = f, T_with_support_70 = f >= 0.7)
  })
  a <- stats::aggregate(as.data.frame(m), list(i = jobs$i), mean)
  cat("Highest polyploid: all parents right; T named as a parent; mean support for T as a parent; support of at least 70%\n")
  print(cbind(d, round(a[-1], 2)))
}
