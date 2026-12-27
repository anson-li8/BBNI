test_that("lagged fits require a transition", {
  X <- matrix(c(0, 1), 2, 1)
  expect_error(run_bbni(X, num_update = 1), "SampleSize")
  expect_error(GenerateSample(matrix(0, 2, 2), SampleSize = 1), "SampleSize")
  expect_s3_class(run_bbni(X, num_update = 1, timeseries = FALSE), "bbni")
  expect_equal(dim(GenerateSample(matrix(0, 2, 2), SampleSize = 1, timeseries = FALSE)), c(2, 1))
})

test_that("prior shapes must be positive and finite", {
  X <- matrix(c(0, 1, 1, 0), 2, 2)
  for (value in c(0, -1, Inf, -Inf, NA, NaN)) {
    p <- matrix(1, 3, 2)
    p[3, 2] <- value
    expect_error(run_bbni(X, prior_para = p, num_update = 1), "prior_para")
  }
})
