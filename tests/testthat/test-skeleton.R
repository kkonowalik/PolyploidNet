test_that("example data ships with the package", {
  expect_true(file.exists(system.file("extdata", "example.txt", package = "PolyploidNet")))
})
