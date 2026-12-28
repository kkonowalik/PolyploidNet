# How good are the probabilities of parent_probabilities()?
# Results: docs/validation.md, section 7, in the package repository.
#
#   Rscript parent-probabilities.R run 10 4 out      10 data sets per case and number
#                                                    of loci on 4 cores; saved in out
#   Rscript parent-probabilities.R show 10 4 out     prints the table
#
# A further argument restricts "run" to some cases, e.g. "q6,q44".

library(PolyploidNet)
args <- commandArgs(trailingOnly = TRUE)
part <- args[1]; reps <- as.integer(args[2]); cores <- as.integer(args[3]); out <- args[4]
only <- if (length(args) > 4) strsplit(args[5], ",")[[1]]
dir.create(out, showWarnings = FALSE)

## Species trees -------------------------------------------------------------
# Four diploids A to D and the outgroup O. P is the polyploid in question; Q and R
# are other polyploids of the data set. Every parental genome is a tip. Branch
# lengths are in coalescent units. A and B, and C and D, are sister species that
# separated 2 units ago, 1 unit after their ancestors.
base <- function(A = "A:2", B = "B:2", C = "C:2", D = "D:2") {
  sprintf("(((%s,%s):1,(%s,%s):1):1,O:5);", A, B, C, D)
}
# genome i of polyploid `who` comes from a relative of diploid X
from <- function(X, i, who = "P") sprintf("(%s:.5,%s_%d:.5):1.5", X, who, i)
# genome i of Q comes from a relative of X, and genome p of P from Q
through <- function(X, i, p = NULL, who = "Q") {
  if (is.null(p)) sprintf("(%s:.8,%s_%d:.8):1.2", X, who, i)
  else sprintf("(%s:.8,(%s_%d:.3,P_%d:.3):.5):1.2", X, who, i, p)
}
# genome i of Q and genome p of P come from relatives of X independently
apart <- function(X, i, p, who = "Q") sprintf("((%s:.4,P_%d:.4):.4,%s_%d:.8):1.2", X, p, who, i)

cases <- list(
  auto4 = list(what = "autotetraploid", tree = base(from("A", 1)), ploidy = c(P = 4), truth = "A"),
  allo4 = list(what = "allotetraploid", tree = base(from("A", 1), from("B", 2)), ploidy = c(P = 4), truth = "A x B"),
  q6 = list(what = "6x from 4x and 2x", tree = base(through("A", 1, 1), through("B", 2, 2), from("C", 3)),
            ploidy = c(Q = 4, P = 6), truth = "C x Q"),
  ind6 = list(what = "6x and 4x with common diploid parents", tree = base(apart("A", 1, 1), apart("B", 2, 2), from("C", 3)),
              ploidy = c(Q = 4, P = 6), truth = "A x B x C"),
  q44 = list(what = "8x from 4x and 4x",
             tree = base(through("A", 1, 1), through("B", 2, 2), through("C", 1, 3, "R"), through("D", 2, 4, "R")),
             ploidy = c(Q = 4, R = 4, P = 8), truth = "Q x R"),
  q62 = list(what = "8x from 6x and 2x", tree = base(through("A", 1, 1), through("B", 2, 2), through("C", 3, 3), from("D", 4)),
             ploidy = c(Q = 6, P = 8), truth = "D x Q"),
  q42_3x = list(what = "3x from 4x and 2x", tree = base(through("A", 1, 1), through("B", 2, 2), from("C", 3)),
                ploidy = c(Q = 4, P = 3), truth = "C x Q"),
  q64_5x = list(what = "5x from 6x and 4x",
                tree = base(through("A", 1, 1), "((B:.8,(Q_2:.3,P_2:.3):.5):.4,(R_1:.4,P_4:.4):.8):.8", through("C", 3, 3), through("D", 2, 5, "R")),
                ploidy = c(Q = 6, R = 4, P = 5), truth = "Q x R"),
  # P and S are two accessions of the species T
  acc_one = list(what = "two accessions with one origin", tree = base(through("A", 1, 1, "S"), through("B", 2, 2, "S")),
                 ploidy = c(P = 4, S = 4), species = "T", truth = "A x B"),
  acc_same = list(what = "two accessions, the same cross twice", tree = base(apart("A", 1, 1, "S"), "((B:.4,S_2:.4):.4,P_2:.8):1.2"),
                  ploidy = c(P = 4, S = 4), species = "T", truth = "A x B"),
  acc_two = list(what = "two accessions with one common parent", tree = base(apart("A", 1, 1, "S"), from("B", 2), from("C", 2, "S")),
                 ploidy = c(P = 4, S = 4), species = "T", truth = "A x B"),
  # the parent was the sister of C, which is all that the data can show
  extinct = list(what = "4x, one parent an extinct sister of C", tree = base(from("A", 1), D = "P_2:2"), ploidy = c(P = 4), truth = "A x C"),
  extinct2 = list(what = "4x, one parent an extinct sister of A", tree = base(B = "P_2:2", C = from("C", 1)), ploidy = c(P = 4), truth = "A x C"),
  deep = list(what = "4x, one parent an extinct sister of A + B", tree = "((((A:2,B:2):.5,P_2:2.5):1,(C:2,(D:.5,P_1:.5):1.5):1.5):1,O:5);",
              ploidy = c(P = 4), truth = "(A + B) x D"),
  hybrid = list(what = "4x, and a diploid hybrid H", tree = base("((A:.5,P_1:.5):.5,H_1:1):1", from("B", 2), "(C:.5,H_2:.5):1.5"),
                ploidy = c(P = 4), truth = "A x B", hybrid = TRUE),
  hybpar = list(what = "4x from D and a diploid hybrid H", tree = base("(A:1,(H_1:.3,P_1:.3):.7):1", C = "(C:1,(H_2:.3,P_3:.3):.7):1", D = from("D", 2)),
                ploidy = c(P = 4), truth = "D x H", hybrid = TRUE, mosaic = TRUE))

## Data sets -----------------------------------------------------------------
# One sequence per genome of a polyploid and two per diploid species. Each copy of a
# hybrid diploid comes from one of its two lineages, with equal chances.
gene_trees <- function(x, loci) {
  t <- ape::read.tree(text = x$tree); tips <- t$tip.label
  stopifnot(!anyDuplicated(tips), diff(range(ape::node.depth.edgelength(t)[which(tips != "O")])) < 1e-8)
  g <- lapply(seq_len(loci), function(l) {
    n <- stats::setNames(rep(2L, length(tips)), tips)
    n[sub("_.*", "", tips) %in% names(x$ploidy)] <- 1L
    if (isTRUE(x$hybrid)) { z <- stats::runif(2) < .5; n["H_1"] <- sum(z); n["H_2"] <- sum(!z) }
    if (isTRUE(x$mosaic)) { z <- stats::runif(1) < .5; n["P_1"] <- as.integer(z); n["P_3"] <- as.integer(!z) }
    s <- if (any(n == 0L)) ape::drop.tip(t, names(n)[n == 0L]) else t
    simulate_gene_trees(s, 1, alleles = n[s$tip.label])[[1]]
  })
  structure(g, names = paste0("L", seq_len(loci)), class = "multiPhylo")
}
species_table <- function(g, x) {
  ploidy <- x$ploidy
  al <- lapply(g, `[[`, "tip.label"); a <- unlist(al, use.names = FALSE); s <- sub("_.*", "", a)
  allele_table(rep(names(g), lengths(al)), a, s, if (is.null(x$species)) s else ifelse(s %in% names(ploidy), x$species, s), ifelse(s %in% names(ploidy), ploidy[s], 2L))
}

## Analysis --------------------------------------------------------------------
one <- function(case, loci, rep, hybrids) {
  x <- cases[[case]]
  seed <- rep + 1000L * match(case, names(cases)) + 100000L * loci
  set.seed(seed)
  g <- gene_trees(x, loci)
  time <- system.time(r <- parent_probabilities(g, species_table(g, x), outgroup = "O", cycles = 200, chains = 2, precision = NULL,
                                                hybrids = hybrids, seed = seed))[["elapsed"]]
  o <- r$origin[r$origin$polyploid == "P", ]
  s <- r$scenarios[r$scenarios$polyploid == "P", ]
  q <- r$polyploid_parents; q <- q[q$polyploid == "P", ]
  of <- function(other) if (other %in% q$other) q$parent[q$other == other] else NA
  data.frame(case, loci, rep, hybrids, right = s$parents[1] == x$truth, p_best = s$probability[1],
             p_true = sum(s$probability[s$parents == x$truth]), allo = o$allo, unsampled = o$unsampled,
             Q = of("Q"), R = of("R"), H = if (hybrids) r$hybrids$hybrid[r$hybrids$species == "H"] else NA,
             one_origin = r$taxa$one_origin[1], same_parents = r$taxa$same_parents[1],
             other_hybrids = if (hybrids) max(r$hybrids$hybrid[r$hybrids$species != "H"]) else NA, seconds = time)
}

if (part == "run") {
  jobs <- expand.grid(rep = seq_len(reps), loci = c(10L, 20L), hybrids = c(FALSE, TRUE), case = names(cases), stringsAsFactors = FALSE)
  jobs <- jobs[!jobs$hybrids | jobs$case %in% names(Filter(function(x) isTRUE(x$hybrid), cases)), ]
  if (!is.null(only)) jobs <- jobs[jobs$case %in% only, ]
  jobs$file <- file.path(out, sprintf("%s-%d-%s-%03d.rds", jobs$case, jobs$loci, jobs$hybrids, jobs$rep))
  jobs <- jobs[!file.exists(jobs$file), ]
  invisible(parallel::mclapply(seq_len(nrow(jobs)), function(i) with(jobs[i, ], saveRDS(one(case, loci, rep, hybrids), file)),
                               mc.cores = cores, mc.preschedule = FALSE))
}

r <- do.call(rbind, lapply(list.files(out, "\\.rds$", full.names = TRUE), readRDS))
if (is.null(r)) quit()
a <- stats::aggregate(r[c("right", "p_best", "p_true", "allo", "unsampled", "Q", "R", "one_origin", "same_parents", "H", "other_hybrids", "seconds")],
                      r[c("loci", "hybrids", "case")], mean, na.rm = TRUE)
a$n <- stats::aggregate(r$rep, r[c("loci", "hybrids", "case")], length)$x
a <- a[order(match(a$case, names(cases)), a$hybrids, a$loci), ]
a$case <- vapply(cases[a$case], `[[`, "", "what")
print(format(a, digits = 2), row.names = FALSE)
cat("\nWas the most probable combination of parents right?\n")
r$probability <- cut(r$p_best, c(0, 0.5, 0.7, 0.9, 0.98, 1))
print(cbind(data_sets = table(r$probability), mean_probability = round(tapply(r$p_best, r$probability, mean), 2),
            right = round(tapply(r$right, r$probability, mean), 2)))
