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

test_that("step-2 counts match N_tuples", {
  expect_equal(n_step2_combinations(3, 10), 6^9)
  expect_equal(n_step2_combinations(2, 1), 1)
})

test_that("distinct_assignments keeps the first row of each distinct mapping", {
  # hexaploid-like locus with one allele: two empty pairs, 3 distinct of 6
  part <- list("a", character(0), character(0))
  expect_equal(distinct_assignments(part), c(1L, 3L, 4L))
  # one empty pair among three: all 6 permutations are distinct
  expect_equal(distinct_assignments(list(c("a", "b"), "c", character(0))), 1:6)
  # tetraploid: never any duplicate
  expect_equal(distinct_assignments(list(c("a", "b"), character(0))), 1:2)
  expect_equal(distinct_assignments(list("a", "b")), 1:2)
  # order within a pair does not matter
  perms <- subgenome_permutations(3)
  expect_equal(distinct_assignments(list(c("b", "a"), character(0), character(0)), perms),
               c(1L, 3L, 4L))
  expect_equal(n_distinct_assignments(part), 3)
  expect_equal(n_distinct_assignments(list(c("a", "b"), "c", character(0))), 6)
  expect_equal(n_distinct_assignments(list("a", character(0), character(0), character(0))), 4)
  expect_equal(length(distinct_assignments(list("a", character(0), character(0), character(0)))), 4L)
})
