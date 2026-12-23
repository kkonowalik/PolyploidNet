test_that("best_matching solves the assignment problem", {
  set.seed(1)
  for (n in c(1, 2, 3, 5, 6)) for (i in 1:5) {
    w <- matrix(sample(0:9, n * n, TRUE), n)
    p <- subgenome_permutations(n)
    best <- max(apply(p, 1, function(r) sum(w[cbind(seq_len(n), r)])))
    m <- best_matching(w)
    expect_setequal(m, seq_len(n))
    expect_equal(sum(w[cbind(seq_len(n), m)]), best)
  }
  expect_equal(best_matching(matrix(0, 0, 0)), integer())
})
