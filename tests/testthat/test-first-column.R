test_that("transition probabilities sum to one given any initial column", {
  prior <- rbind(c(2, 5), c(5, 2), c(2, 8))
  grid <- as.matrix(expand.grid(0:1, 0:1))
  for (r in c(0, 11, 12)) {
    A <- matrix(0, 2, 2)
    A[2, 1] <- r
    for (i in 1:4) {
      mass <- 0
      for (j in 1:4) {
        X <- unname(cbind(grid[i, ], grid[j, ]))
        v <- Error_LLH(A, X, 2, 2, prior, 1, TRUE)[[1]]
        mass <- mass + exp(v[length(v)]) * if (r == 0) 1 else 2
      }
      expect_equal(mass, 1, tolerance = 1e-12)
    }
  }
})

test_that("candidate weights and recorded scores use the same time window", {
  X <- rbind(c(1, 1, 0, 0), c(0, 1, 1, 0))
  prior <- rbind(c(2, 5), c(5, 2), c(2, 8))
  set.seed(627)
  v <- run_bbni(X, prior_para = prior, num_update = 20, penalty = 1)
  p <- lbeta(3, 7) + lbeta(7, 3) - lbeta(2, 5) - lbeta(5, 2)
  expect_equal(v$log_posterior[1], p, tolerance = 1e-12)
  expect_true(all(is.finite(v$log_posterior)))
})
