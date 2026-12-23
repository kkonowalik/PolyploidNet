# The built-in MDC engine against (1) stored PhyloNet results, (2) the
# definition, (3) all possible species trees.

read_nexus_commands <- function(file) {
  x <- readLines(file, warn = FALSE)
  tr <- grep("^Tree ", x, value = TRUE)
  trees <- lapply(sub("^Tree [^=]*= *", "", tr), function(s) ape::read.tree(text = trimws(s)))
  names(trees) <- sub("^Tree ([^ =]*) *=.*", "\\1", tr)
  list(trees = trees, commands = grep("^Infer_ST_MDC", x, value = TRUE))
}

# Engine input for a PhyloNet command.
engine_input <- function(d, cmd) {
  g <- strsplit(sub("^[^(]*\\(([^)]*)\\).*", "\\1", cmd), ", *")[[1]]
  m <- strsplit(strsplit(sub(".*<([^>]*)>.*", "\\1", cmd), "; *")[[1]], ":")
  al <- lapply(m, function(p) strsplit(p[2], ",")[[1]])
  labels <- vapply(m, `[`, "", 1)
  tips <- unique(unlist(lapply(d$trees[g], `[[`, "tip.label")))
  list(enc = encode_trees(d$trees[g], tips), labels = labels,
       sp = rep(seq_along(labels), lengths(al))[match(tips, unlist(al))])
}

test_that("PhyloNet's trees get PhyloNet's scores, and the best tree is never worse", {
  for (f in c("T_step1", "T_step2", "final_run_step3")) {
    d <- read_nexus_commands(fixture("pn350", paste0(f, ".nex")))
    pn <- parse_phylonet_output(readLines(fixture("pn382", paste0(f, ".txt"))), length(d$commands))
    use <- if (f == "T_step2") seq(1, 512, by = 7) else seq_along(d$commands)
    for (i in use) {
      x <- engine_input(d, d$commands[i])
      tree <- ape::read.tree(text = pn$tree[i])
      expect_equal(engine_score_tree(x$enc, x$sp, x$labels, tree)$extra_lineages, pn$extra_lineages[i])
      best <- engine_mdc(x$enc, x$sp, x$labels)
      expect_lte(best$score, pn$extra_lineages[i])
      expect_equal(sum(best$tree$edge.length), best$score)
      if (f != "T_step1") expect_equal(best$score, pn$extra_lineages[i])
    }
  }
})

test_that("scores follow the definition", {
  set.seed(1)
  for (i in 1:40) {
    labels <- LETTERS[seq_len(sample(4:7, 1))]
    al <- unlist(lapply(labels, function(s) paste0(s, seq_len(sample(1:3, 1)))))
    sp <- stats::setNames(sub("[0-9]", "", al), al)
    gene <- random_tree(sample(al, max(3, round(length(al) * 0.8))))
    st <- random_tree(labels)
    enc <- encode_trees(list(gene), al)
    want <- slow_extra_lineages(gene, sp, st)
    expect_equal(engine_score_tree(enc, match(sp, labels), labels, st)$extra_lineages, want)
    expect_equal(engine_eval_tree(enc, match(sp, labels), labels, st), want)
  }
})

test_that("a polytomy is resolved in the best way for the species tree", {
  set.seed(2)
  for (i in 1:15) {
    labels <- LETTERS[1:5]
    al <- paste0(rep(labels, each = 2), 1:2)
    sp <- stats::setNames(rep(labels, each = 2), al)
    st <- random_tree(labels)
    # one node with four children: the best of its 15 resolutions
    parts <- split(sample(al), rep(1:4, c(3, 3, 2, 2)))
    sub <- vapply(parts, function(p) sub(";", "", ape::write.tree(random_tree(p))), "")
    star <- ape::read.tree(text = paste0("(", paste(sub, collapse = ","), ");"))
    all <- vapply(all_rooted_trees(paste0("X", 1:4)), function(s) {
      for (k in 1:4) s <- sub(paste0("X", k), sub[k], s, fixed = TRUE)
      slow_extra_lineages(ape::read.tree(text = paste0(s, ";")), sp, st)
    }, 0)
    enc <- encode_trees(list(star), al)
    expect_equal(engine_score_tree(enc, match(sp, labels), labels, st)$extra_lineages, min(all))
    expect_equal(engine_eval_tree(enc, match(sp, labels), labels, st), min(all))
  }
})

test_that("an unrooted gene tree gets the score of its best root", {
  set.seed(3)
  for (i in 1:15) {
    labels <- LETTERS[1:5]
    al <- paste0(rep(labels, each = 2), 1:2)
    sp <- stats::setNames(rep(labels, each = 2), al)
    gene <- ape::unroot(random_tree(al)); st <- random_tree(labels)
    e <- nrow(gene$edge); gene$edge.length <- rep(1, e)
    roots <- lapply(seq_len(e), function(k) {
      n <- gene$edge[k, 2]
      if (n <= length(al)) ape::root(gene, outgroup = gene$tip.label[n], resolve.root = TRUE) else
        ape::root(gene, node = n, resolve.root = TRUE)
    })
    want <- min(vapply(roots, slow_extra_lineages, 0, species_of = sp, st = st))
    enc <- encode_trees(list(gene), al)
    expect_equal(engine_score_tree(enc, match(sp, labels), labels, st, unrooted = TRUE)$extra_lineages, want)
    expect_equal(engine_eval_tree(enc, match(sp, labels), labels, st, unrooted = TRUE), want)
  }
})

test_that("the exact search finds the best of all species trees and all ties", {
  set.seed(4)
  labels <- LETTERS[1:5]
  cand <- lapply(all_rooted_trees(labels), function(s) ape::read.tree(text = paste0(s, ";")))
  expect_length(cand, 105)
  for (i in 1:6) {
    al <- paste0(rep(labels, each = 2), 1:2)
    enc <- encode_trees(lapply(1:3, function(k) random_tree(al, 0.2)), al, weights = c(1, 2, 0.5))
    sp <- rep(1:5, each = 2)
    s <- vapply(cand, function(t) engine_score_tree(enc, sp, labels, t)$extra_lineages, 0)
    r <- engine_mdc(enc, sp, labels, control = engine_control(10L), max_trees = 200L)
    expect_true(r$exact)
    expect_equal(r$score, min(s))
    expect_equal(r$n_opt, sum(s < min(s) + 1e-9))
    expect_length(r$alternatives, r$n_opt)
    expect_setequal(vapply(r$alternatives, tree_key, ""), vapply(cand[s < min(s) + 1e-9], tree_key, ""))
    # with a fixed outgroup
    ok <- vapply(cand, function(t) ape::is.monophyletic(t, setdiff(labels, "B")), TRUE)
    o <- engine_mdc(enc, sp, labels, outgroup = 2L, control = engine_control(10L), max_trees = 200L)
    expect_equal(o$score, min(s[ok]))
    expect_equal(o$n_opt, sum(s[ok] < min(s[ok]) + 1e-9))
  }
})

test_that("the heuristic search reaches the exact optimum", {
  set.seed(5)
  labels <- paste0("S", 1:12)
  al <- paste0(rep(labels, each = 2), "_", 1:2)
  for (i in 1:5) {
    enc <- encode_trees(lapply(1:4, function(k) random_tree(al, 0.2)), al)
    sp <- rep(1:12, each = 2)
    exact <- engine_mdc(enc, sp, labels, control = engine_control(12L))
    heur <- engine_mdc(enc, sp, labels, control = engine_control(0L, restarts = 100L))
    expect_true(exact$exact); expect_false(heur$exact)
    expect_equal(heur$score, exact$score)
    expect_equal(engine_batch(enc, cbind(sp, sp), 12L), rep(exact$score, 2))
  }
})

test_that("more than 64 and more than 128 species work", {
  set.seed(6)
  for (n in c(70, 140)) {
    labels <- paste0("S", seq_len(n))
    t <- random_tree(labels)
    r <- engine_mdc(encode_trees(list(t, t), labels), seq_len(n), labels, control = engine_control(10L))
    expect_equal(r$score, 0)
    expect_equal(tree_key(r$tree), tree_key(t))
  }
  labels <- paste0("S", 1:300)
  expect_error(engine_mdc(encode_trees(list(random_tree(labels)), labels), 1:300, labels), "256")
})

test_that("alleles can be left out", {
  t <- ape::read.tree(text = "(((a1,b1),(a2,x)),(c1,x2));")
  al <- t$tip.label
  sp <- c(1, 2, 1, NA, 3, NA)
  p <- ape::drop.tip(t, c("x", "x2"))
  full <- engine_mdc(encode_trees(list(t), al), sp, LETTERS[1:3])
  cut <- engine_mdc(encode_trees(list(p), al), sp, LETTERS[1:3])
  expect_equal(full$score, cut$score)
  expect_equal(tree_key(full$tree), tree_key(cut$tree))
})

test_that("an interrupt inside the engine is an interrupt for R", {
  local_mocked_bindings(.Call = function(...) stop("interrupted by the user"), .package = "base")
  x <- tryCatch(call_engine(1), interrupt = function(e) "stopped", error = function(e) "error")
  expect_equal(x, "stopped")
})
