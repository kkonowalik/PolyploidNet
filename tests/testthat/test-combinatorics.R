test_that("pair partition counts match the paper (N_apc)", {
  expect_length(pair_partitions(letters[1:4], 4), 3)
  expect_length(pair_partitions(letters[1:6], 6), 15)
  expect_length(pair_partitions(letters[1:8], 8), 105)
})

test_that("missing alleles are padded and deduplicated", {
  expect_length(pair_partitions(c("a", "b", "c"), 4), 3)
  expect_length(pair_partitions(c("a", "b"), 4), 2) # {ab,-} and {a,b}
  expect_equal(pair_partitions(letters[1:4], 4)[[1]],
               list(c("a", "b"), c("c", "d")))
})

test_that("enumeration order is pinned for 4 slots", {
  expect_equal(
    pair_partitions(letters[1:4], 4),
    list(
      list(c("a", "b"), c("c", "d")),
      list(c("a", "c"), c("b", "d")),
      list(c("a", "d"), c("b", "c"))
    )
  )
})

test_that("padding yields character(0) pairs and keeps first occurrence", {
  expect_equal(
    pair_partitions(c("a", "b"), 4),
    list(list(c("a", "b"), character(0)),
         list("a", "b"))
  )
  for (p in pair_partitions(c("a", "b", "c"), 4)) expect_length(p, 2)
})

test_that("0 or 1 alleles give a single partition", {
  expect_equal(pair_partitions(character(0), 4),
               list(list(character(0), character(0))))
  expect_equal(pair_partitions("a", 4),
               list(list("a", character(0))))
  expect_equal(pair_partitions("a", 2), list(list("a")))
})

test_that("invalid input is rejected", {
  expect_error(pair_partitions(letters[1:3], 3), "even")
  expect_error(pair_partitions("a", 0), "even")
  expect_error(pair_partitions(letters[1:5], 4), "more alleles than ploidy")
  expect_error(pair_partitions(c("a", "a"), 4), "uplicate")
})

test_that("subgenome permutations: identity first, then lexicographic", {
  expect_equal(nrow(subgenome_permutations(3)), 6)
  expect_equal(subgenome_permutations(3)[1, ], 1:3)
  expect_equal(
    subgenome_permutations(3),
    rbind(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3),
          c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  )
  expect_equal(subgenome_permutations(1), matrix(1, 1, 1))
  expect_equal(dim(subgenome_permutations(4)), c(24, 4))
})

test_that("permutations of empty pairs are given once, in the same order", {
  # all permutations, then the first of those with the same pairs
  slow <- function(p, empty) {
    m <- subgenome_permutations(p)
    key <- apply(m, 1L, function(r) paste(ifelse(r %in% empty, 0L, r), collapse = " "))
    m[!duplicated(key), , drop = FALSE]
  }
  for (p in 1:5) for (e in 0:p) {
    empty <- utils::tail(seq_len(p), e)
    expect_equal(subgenome_permutations(p, empty), slow(p, empty))
  }
  expect_equal(subgenome_permutations(4, c(1, 3)), slow(4, c(1, 3)))
  expect_equal(dim(subgenome_permutations(11, 2:11)), c(11L, 11L))     # a 22x
})

test_that("few alleles of a high polyploid are split without delay", {
  # as many as counted, and the same as splitting the padded alleles
  for (n in 0:6) expect_length(pair_partitions(letters[seq_len(n)], 8), n_partitions(n, 4))
  expect_length(pair_partitions(c("a", "b"), 22), 2L)
  expect_length(pair_partitions(letters[1:3], 22), 4L)
})

test_that("combinations are generated only as far as needed", {
  n <- c(2, 3, 1, 4)
  all <- as.matrix(expand.grid(lapply(n, seq_len), KEEP.OUT.ATTRS = FALSE)); dimnames(all) <- NULL
  expect_equal(first_combinations(n, Inf), all)
  expect_equal(first_combinations(n, 5), all[1:5, ])
  expect_equal(dim(first_combinations(rep(1e5, 6), 10)), c(10L, 6L))
})
