# Simulated data with the structure of the Leucanthemum data, and their analysis
#
# The numbers of species, accessions, loci, alleles and informative sites are those of
#   Konowalik K (2015) Dissertation, Universitaet Regensburg, chapters 1 and 2. doi:10.5283/epub.30913
# The history of the species is drawn at random: it is NOT that of Leucanthemum.
#
# 19 diploid species (39 accessions), some of them hybrids; 38 polyploids from 4x to 22x (69 accessions);
# nine nuclear loci and, with "cpDNA", the combined chloroplast regions as a tenth marker: one haplotype per
# accession, inherited from the mother. Polyploids come from diploids and from other polyploids, by any cross that
# the ploidies allow, or from another species of the same ploidy.
#
# Needs the packages ape and phangorn, and for the gene trees the program iqtree2 (fast) or MrBayes (mb; better support values).
#
#   Rscript leucanthemum-like-data.R simulate <seed> <file.rds> [polyploids, for example 2,5,6,9,17,19,24,30,34, or all] [cpDNA]
#   Rscript leucanthemum-like-data.R trees    <file.rds> [mrbayes] [cores]
#   Rscript leucanthemum-like-data.R analyse  <file.rds> <true|estimated> <result.rds> [cores]
#   Rscript leucanthemum-like-data.R compare  <result.rds>

suppressMessages({
  library(ape)
  library(PolyploidNet)
})

# ---- the structure of the real data ----

# accessions of the diploid species, and ploidy and accessions of the polyploids (tables 2, 10 and 15)
diploid_accessions <- c(2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 2, 2, 3, 2, 2, 3, 2, 2)
polyploid_table <- rbind(
  data.frame(ploidy = 4L, acc = c(1, 1, 1, 2, 4, 1, 2, 2, 2, 2, 1, 2, 2, 2)),
  data.frame(ploidy = 6L, acc = c(2, 2, 2, 2, 1, 2, 2, 2, 2, 2, 3, 2, 2)),
  data.frame(ploidy = 8L, acc = c(2, 1, 2, 2, 2)),
  data.frame(ploidy = 10L, acc = c(2, 2, 1, 1)),
  data.frame(ploidy = 12L, acc = 2),
  data.frame(ploidy = 22L, acc = 1)
)
# length of the loci (table 14), shape of the variation of the rate (table 11), informative sites (table 16)
locus_table <- data.frame(
  name = c("A39", "B12", "B20", "C12", "C20", "C33", "D18", "D23", "D27"),
  sites = c(310, 353, 320, 343, 237, 330, 292, 352, 267),
  shape = c(.545, .448, .544, .72, 1.144, 3.349, .301, .421, 2.765),
  informative = c(74, 122, 101, 104, 47, 97, 98, 77, 17)
)
chloroplast <- data.frame(name = "cpDNA", sites = 1600, shape = .271, informative = 43)

# ---- a random history ----

# a new tip that branches off at this age from the way between a tip and the root
attach_tip <- function(tr, near, new, age) {
  d <- node.depth.edgelength(tr)
  H <- max(d)
  v <- match(near, tr$tip.label)
  repeat {
    p <- tr$edge[tr$edge[, 2] == v, 1]
    if (H - d[p] > age) break
    v <- p
  }
  tip <- structure(list(edge = matrix(c(2L, 1L), 1), tip.label = new, edge.length = age, Nnode = 1L), class = "phylo")
  bind.tree(tr, tip, where = v, position = age - (H - d[v]))
}

# tree of the diploids (D01, D02, ...) with an outgroup; lengths in coalescent units
random_diploids <- function(n, depth, outgroup) {
  h <- c(sort(runif(n - 2, 0.15, 1)), 1) * depth
  tr <- reorder(rcoal(n, tip.label = sprintf("D%02d", sample(n)), br = "coalescent"), "postorder")
  bt <- branching.times(tr)
  bt[order(bt)] <- h
  age <- c(rep(0, n), bt)
  tr$edge.length <- age[tr$edge[, 1]] - age[tr$edge[, 2]]
  read.tree(text = sprintf("(OUT:%g,%s:%g);", outgroup, sub(";$", "", write.tree(tr)), outgroup - depth))
}

# `keep`: rows of `polyploid_table`; `depth`: age of the diploids; `same`: share of the polyploid species that
# separated from another one of the same ploidy
random_history <- function(seed, keep = seq_len(nrow(polyploid_table)), depth = 3, outgroup = 7, hybrids = 3, same = 0.4) {
  set.seed(seed)
  pol <- polyploid_table[keep, ]
  pol <- pol[order(pol$ploidy), ]
  tr <- random_diploids(length(diploid_accessions), depth, outgroup)
  dip <- setdiff(tr$tip.label, "OUT")
  # a hybrid has a second lineage close to another diploid; every allele comes from it with the probability `share`
  share <- NULL
  for (i in seq_len(hybrids)) {
    h <- sample(setdiff(dip, names(share)), 1)
    o <- sample(setdiff(dip, c(h, names(share))), 1)
    tr <- attach_tip(tr, o, paste0(h, "_h"), 0.12)
    share[[h]] <- runif(1, 0.3, 0.7)
  }
  free <- setdiff(dip, names(share))
  name <- paste0("P", pol$ploidy, letters[ave(pol$ploidy, pol$ploidy, FUN = seq_along)])
  ploidy <- setNames(pol$ploidy, name)
  age <- c()
  plan <- truth <- list()
  for (k in seq_along(name)) {
    P <- ploidy[[k]]
    have <- c(setNames(rep(2, length(free)), free), ploidy[seq_len(k - 1)])
    relatives <- names(have)[have == P]
    if (length(relatives) && runif(1) < same) {
      x <- sample(rep(relatives, 2), 1)
      now <- age[[x]] * runif(1, 0.3, 0.7)
      from <- list(list(of = x, sets = P))
      truth[[name[k]]] <- paste0("=", x)
    } else {
      repeat {
        x <- sample(names(have), 1)
        y <- if (runif(1) < 0.12) x else sample(names(have), 1)
        if (have[[x]] + have[[y]] == P && !(P > 4 && x == y && x %in% free)) break
      }
      now <- if (P == 4) runif(1, 0.12, 0.35) else min(c(age[intersect(c(x, y), names(age))], 0.3)) * runif(1, 0.4, 0.8)
      from <- if (x != y) list(list(of = x, sets = have[[x]]), list(of = y, sets = have[[y]]))
              else if (P > 4) list(list(of = x, sets = P / 2), list(of = x, sets = P / 2))
              else list(list(of = x, sets = P))
      truth[[name[k]]] <- unique(c(x, y))
    }
    age[name[k]] <- now
    plan[[k]] <- list(name = name[k], ploidy = P, age = now, from = from)
  }
  list(tree = tr, plan = plan, truth = truth, hybrids = share, acc = setNames(pol$acc, name), ploidy = ploidy, age = age)
}

# The tree with all lineages of the polyploids. The accessions of a species separated `apart` before today.
lineages <- function(h, apart = 0.05) {
  tr <- h$tree
  known <- all <- list()
  for (p in h$plan) {
    new <- NULL
    k <- mother <- 0
    for (f in p$from) {
      if (!is.null(known[[f$of]])) {
        q <- known[[f$of]]
        use <- q$tip
        n <- pmax(1, round(q$genomes * f$sets / (2 * sum(q$genomes))))
        while (sum(n) > f$sets / 2) {
          i <- which.max(n)
          if (n[i] > 1) n[i] <- n[i] - 1 else n <- n[-i]
          use <- use[seq_along(n)]
        }
        while (sum(n) < f$sets / 2) { i <- which.min(n); n[i] <- n[i] + 1 }
      } else {
        use <- f$of
        n <- f$sets / 2
      }
      # the first parent is the mother (the order is random). A polyploid mother has the chloroplast of its own mother
      if (!k) mother <- if (is.null(known[[f$of]])) 1 else max(1, match(known[[f$of]]$tip[known[[f$of]]$mother], use, nomatch = 1))
      for (i in seq_along(use)) {
        k <- k + 1
        id <- sprintf("%s.1_%d", p$name, k)
        tr <- attach_tip(tr, use[i], id, p$age)
        new <- rbind(new, data.frame(tip = id, genomes = n[i]))
      }
    }
    new$mother <- seq_len(nrow(new)) == mother
    known[[p$name]] <- new
    for (a in seq_len(max(h$acc))) {
      id <- sub("\\.1_", sprintf(".%d_", a), new$tip)
      if (a > 1) for (i in seq_along(id)) tr <- attach_tip(tr, new$tip[i], id[i], min(apart, 0.8 * p$age))
      all[[paste0(p$name, ".", a)]] <- data.frame(species = p$name, accession = paste0(p$name, ".", a), ploidy = p$ploidy, tip = id, genomes = new$genomes, mother = new$mother)
    }
  }
  L <- do.call(rbind, all)
  use <- as.integer(sub(".*\\.", "", L$accession)) <= h$acc[L$species]
  list(tree = drop.tip(tr, L$tip[!use]), lineages = L[use, ])
}

# ---- gene trees, sequences and alleles ----

# Two copies per genome. Identical copies of an accession are one allele, and a share `lost` of the alleles is
# not found, but at least one per accession. `theta`: differences between two alleles of a species at an average locus.
simulate_data <- function(h, seed, theta = 2.5, lost = 0.15, cpDNA = FALSE) {
  force(h) # (drawing the history sets a seed, too)
  set.seed(seed)
  x <- lineages(h)
  L <- x$lineages
  D <- setdiff(x$tree$tip.label, c(L$tip, paste0(names(h$hybrids), "_h"), "OUT"))
  dip <- setNames(rep_len(diploid_accessions, length(D)), sort(D))
  tables <- sequences <- true <- list()
  loci <- rbind(locus_table, if (cpDNA) chloroplast)
  for (l in seq_len(nrow(loci))) {
    loc <- loci[l, ]
    haploid <- loc$name == chloroplast$name
    n <- setNames(numeric(length(x$tree$tip.label)), x$tree$tip.label)
    n[names(dip)] <- 2 * dip
    n["OUT"] <- 4
    n[L$tip] <- 2 * L$genomes
    if (haploid) {
      n[names(dip)] <- dip
      n["OUT"] <- 2
      n[L$tip] <- as.integer(L$mother)
    }
    second <- lapply(names(h$hybrids), function(s) rbinom(n[[s]], 1, h$hybrids[[s]]))
    names(second) <- names(h$hybrids)
    for (s in names(second)) {
      n[[paste0(s, "_h")]] <- sum(second[[s]])
      n[[s]] <- n[[s]] - sum(second[[s]])
    }
    # (only half as many copies of the chloroplast as of a nuclear gene are passed on: branches are twice as long
    # in coalescent units)
    st <- x$tree
    if (haploid) st$edge.length <- 2 * st$edge.length
    g <- simulate_gene_trees(st, 1, n)[[1]]
    if (haploid) g$edge.length <- g$edge.length / 2
    from <- sub("_a[0-9]+$", "", g$tip.label)
    i <- match(from, L$tip)
    poly <- !is.na(i)
    species <- ifelse(poly, L$species[i], sub("_h$", "", from))
    accession <- ifelse(poly, L$accession[i], NA)
    j <- ave(seq_along(species), species, FUN = function(v) sample(length(v)))
    accession[!poly] <- paste0(species[!poly], ".", if (haploid) j[!poly] else (j[!poly] + 1) %/% 2)
    # sequences: HKY model with four classes of sites
    t <- g
    t$edge.length <- t$edge.length * theta / 2 / loc$sites * loc$informative / mean(locus_table$informative)
    rate <- phangorn::discrete.gamma(loc$shape, 4)
    size <- rmultinom(1, loc$sites, rep(1, 4))
    s <- do.call(cbind, lapply(1:4, function(k) {
      as.character(phangorn::simSeq(t, l = max(1, size[k]), Q = c(1, 3.2, .8, .9, 3, 1), bf = c(.3, .18, .18, .34), rate = rate[k]))
    }))
    key <- apply(s, 1, paste, collapse = "")[g$tip.label]
    ok <- !duplicated(paste(accession, key))
    k <- which(ok & !accession %in% c("OUT.1", "OUT.2"))
    k <- if (haploid) integer() else k[runif(length(k)) < lost]
    for (a in unique(accession[k])) {
      v <- which(ok & accession == a)
      w <- intersect(k, v)
      if (length(w) == length(v)) w <- setdiff(w, v[sample.int(length(v), 1)])
      ok[w] <- FALSE
    }
    allele <- paste0(accession, "_", ave(seq_along(accession), accession, FUN = function(v) cumsum(ok[v])))
    tables[[l]] <- data.frame(locus = loc$name, allele = allele, species = species, accession = accession,
                              ploidy = ifelse(poly, L$ploidy[i], 2L), true = from)[ok, ]
    q <- s[g$tip.label[ok], ]
    rownames(q) <- allele[ok]
    sequences[[loc$name]] <- q
    gt <- keep.tip(g, g$tip.label[ok])
    gt$tip.label <- allele[ok][match(gt$tip.label, g$tip.label[ok])]
    true[[loc$name]] <- gt
  }
  class(true) <- "multiPhylo"
  list(true_trees = true, alleles = do.call(rbind, tables), sequences = sequences, truth = x, plan = h$truth, hybrids = h$hybrids, history = h)
}

# Gene trees from the sequences: quick search with approximate Bayes support. Branches with a support
# below 0.5 or without length are removed, so the trees have large polytomies, like the real ones.
estimate_trees <- function(r) {
  g <- lapply(seq_along(r$sequences), function(l) {
    d <- tempfile("iq")
    dir.create(d)
    on.exit(unlink(d, recursive = TRUE))
    f <- file.path(d, "a.phy")
    phangorn::write.phyDat(phangorn::phyDat(r$sequences[[l]], type = "DNA"), f, format = "phylip")
    system2("iqtree2", c("-s", f, "-m HKY+G4 --abayes --fast -T 1 --redo --quiet --keep-ident --seed", l))
    t <- read.tree(paste0(f, ".treefile"))
    t$node.label <- sub("^/", "", t$node.label)
    t
  })
  names(g) <- names(r$sequences)
  class(g) <- "multiPhylo"
  collapse_branches(root_gene_trees(g, r$alleles[1:5], "OUT"), support = 0.5, length = 1e-5)
}

# Gene trees from MrBayes: 200 trees per locus from the second half of two runs, rooted. The analysis uses their majority consensus.
posterior_trees <- function(r, cores = 1L, generations = 1e6) {
  sets <- parallel::mclapply(names(r$sequences), function(l) {
    m <- toupper(r$sequences[[l]])
    d <- tempfile("mb")
    dir.create(d)
    on.exit(unlink(d, recursive = TRUE))
    old <- setwd(d)
    on.exit(setwd(old), add = TRUE, after = FALSE)
    id <- sprintf("t%03d", seq_len(nrow(m)))
    writeLines(c("#NEXUS", "begin data;", sprintf("dimensions ntax=%d nchar=%d;", nrow(m), ncol(m)), "format datatype=dna missing=? gap=-;", "matrix",
                 paste(id, apply(m, 1, paste, collapse = "")), ";", "end;", "begin mrbayes;", "set autoclose=yes nowarn=yes seed=1 swapseed=1;",
                 "lset nst=2 rates=gamma;", sprintf("mcmcp ngen=%.0f nruns=2 nchains=3 temp=0.05 samplefreq=%.0f printfreq=%.0f diagnfreq=%.0f relburnin=yes burninfrac=0.5 filename=a;",
                                                    generations, generations / 500, generations / 20, generations / 10), "mcmc;", "end;"), "a.nex")
    system2("mb", "a.nex", stdout = "a.log")
    last <- strsplit(utils::tail(readLines("a.mcmc"), 1L), "[[:space:]]+")[[1L]]
    message(l, ": difference between the two runs (average standard deviation of the split frequencies) ", last[length(last)])
    s <- read_tree_sets(stats::setNames(list(c("a.run1.t", "a.run2.t")), l), burnin = 0.5, n = 200)
    structure(lapply(unclass(s[[1L]]), function(t) { t$tip.label <- rownames(m)[match(t$tip.label, id)]; t }), class = "multiPhylo")
  }, mc.cores = cores)
  names(sets) <- names(r$sequences)
  root_gene_trees(tree_sets(sets), r$alleles[1:5], outgroup = "OUT")
}

# ---- comparison with the true history ----

# The closest diploids of some tips in the true tree. (A lineage that split off before two diploids separated has both
# as its closest: "D03 + D08" is right then, and D03 alone is not. The two tips of a hybrid count as one species.)
closest_diploids <- function(tree, tips) {
  vapply(tips, function(t) {
    v <- match(t, tree$tip.label)
    repeat {
      v <- tree$edge[tree$edge[, 2] == v, 1]
      d <- grep("^D[0-9]+(_h)?$", extract.clade(tree, v)$tip.label, value = TRUE)
      if (length(d)) return(paste(sort(unique(sub("_h$", "", d))), collapse = " + "))
    }
  }, "", USE.NAMES = FALSE)
}

# For every polyploid the probabilities of all closest diploids in the true tree, and of the polyploid parents of its
# history. An origin is right if each of them has a probability above 0.5, and nothing else has. (A species that
# separated from another one of the same ploidy has the same origin: both are the same parent for others, and so are their
# ancestor and a relative of only one of them.)
compare <- function(x) {
  r <- x$data
  y <- x$result
  origin_of <- function(p) {
    while (p %in% names(r$plan) && length(r$plan[[p]]) == 1L && startsWith(r$plan[[p]], "=")) p <- sub("^=", "", r$plan[[p]])
    p
  }
  origins <- vapply(names(r$plan), origin_of, "")
  sorted <- function(v) vapply(strsplit(v, " + ", fixed = TRUE), function(z) paste(sort(z), collapse = " + "), "")
  species <- function(v) lapply(strsplit(v, " + ", fixed = TRUE), sub, pattern = "[.][0-9]+$", replacement = "")
  members <- function(v) lapply(v, function(q) if (q %in% names(y$groups_of)) unique(unlist(species(y$groups_of[[q]]))) else species(q)[[1L]])
  out <- do.call(rbind, lapply(y$origin$polyploid, function(p) {
    s <- species(p)[[1L]]
    tips <- r$truth$lineages$tip[r$truth$lineages$species == s & (p == s | r$truth$lineages$accession == p)]
    diploids <- unique(closest_diploids(r$truth$tree, unique(tips)))
    parents <- setdiff(intersect(r$plan[[origins[[s]]]], names(r$plan)), s)
    alike <- lapply(parents, function(q) names(origins)[origins == origins[[q]]])
    d <- y$parents[y$parents$polyploid == p, ]
    l <- y$links[y$links$polyploid == p & !grepl("^D[0-9]", y$links$parent), ]
    found <- c(vapply(diploids, function(g) sum(d$probability[sorted(d$closest_diploids) == g]), 0),
               vapply(alike, function(g) min(1, sum(l$probability[vapply(members(l$parent), function(z) all(z %in% g), NA)])), 0))
    wrong <- c(setdiff(sorted(d$closest_diploids[d$probability > 0.5]), diploids),
               l$parent[l$probability > 0.5 & !vapply(members(l$parent), function(z) any(z %in% unlist(alike)), NA)])
    o <- y$origin[y$origin$polyploid == p, ]
    # the table `where` (the smallest group of at most four relatives with 0.9 or more): exactly one for every true lineage, with a common species?
    w <- species(y$where$group[y$where$polyploid == p & y$where$species <= 4L])
    common <- outer(w, species(diploids), Vectorize(function(a, b) any(a %in% b)))
    near <- length(w) == length(diploids) && all(rowSums(common) > 0) && all(colSums(common) > 0)
    data.frame(polyploid = p, ploidy = o$ploidy, true = paste(c(diploids, parents), sprintf("%.2f", found), collapse = "; "), lowest = min(found),
               type = if (length(diploids) > 1L) o$allo else o$auto, wrong = paste(wrong, collapse = "; "), right = all(found > 0.5) && !length(wrong), near = near)
  }))
  old <- options(width = 250L)
  on.exit(options(old))
  print(out, digits = 2, row.names = FALSE, right = FALSE)
  cat(sprintf("\nright: %d of %d; auto- or allopolyploid right: %d; mean of the lowest probabilities %.2f\n", sum(out$right), nrow(out), sum(out$type > 0.5), mean(out$lowest)))
  cat(sprintf("closest diploids of all lineages right, if close relatives count as one (`near`): %d of %d\n", sum(out$near), nrow(out)))
  h <- y$hybrids
  if (!is.null(h)) {
    true <- names(r$hybrids)
    cat("true hybrids among the diploids:", paste(true, sprintf("%.2f", h$hybrid[match(true, h$species)]), collapse = ", "), "\n")
    more <- h[!h$species %in% true & h$hybrid > 0.1, ]
    cat("others:", if (nrow(more)) paste(more$species, sprintf("%.2f", more$hybrid), collapse = ", ") else "none above 0.10", "\n")
  }
  invisible(out)
}

a <- commandArgs(TRUE)
if (length(a)) switch(a[1],
  simulate = {
    cp <- "cpDNA" %in% a
    b <- a[!a %in% c("cpDNA", "all")]
    keep <- if (length(b) > 3) as.integer(strsplit(b[4], ",")[[1]]) else seq_len(nrow(polyploid_table))
    saveRDS(simulate_data(random_history(as.integer(a[2]), keep), as.integer(a[2]), cpDNA = cp), a[3])
  },
  trees = {
    r <- readRDS(a[2])
    r$est <- if ("mrbayes" %in% a) posterior_trees(r, if (length(a) > 3L) as.integer(a[4]) else 1L) else estimate_trees(r)
    saveRDS(r, a[2])
  },
  analyse = {
    r <- readRDS(a[2])
    x <- parent_probabilities(if (a[3] == "true") r$true_trees else r$est, r$alleles[1:5], outgroup = "OUT", hybrids = TRUE, precision = 0.05,
                              cores = if (length(a) > 4) as.integer(a[5]) else 4L, progress = TRUE, file = paste0(a[4], ".state"))
    saveRDS(list(result = x, data = r), a[4])
  },
  compare = compare(readRDS(a[2])),
  stop("the first argument must be simulate, trees, analyse or compare")
)
