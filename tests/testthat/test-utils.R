test_that("update_ancestor_matrix computes correct transitive closure", {
  # Chain: node 1 (root) -> node 2 -> node 3
  # incid_matrix[i, j] == 1 means node j is a parent of node i
  incid_matrix <- matrix(0, nrow = 3, ncol = 3)
  incid_matrix[2, 1] <- 1 # node 1 is a parent of node 2
  incid_matrix[3, 2] <- 1 # node 2 is a parent of node 3

  ances <- update_ancestor_matrix(incid_matrix)

  expect_equal(ances[2, 1], 1)
  expect_equal(ances[3, 2], 1)
  expect_equal(ances[3, 1], 1) # transitive: node 1 is an ancestor of node 3
  expect_equal(sum(diag(ances)), 0) # should be acyclic and have no self-ancestry
})

test_that("check_ances_matrix detects a directed cycle", {
  # 2-node cycle: 1 -> 2 -> 1
  incid_matrix <- matrix(c(0, 1, 1, 0), nrow = 2, byrow = TRUE)
  ances <- update_ancestor_matrix(incid_matrix)

  expect_gt(check_ances_matrix(ances), 0)
})

test_that("check_ances_matrix reports zero loops for a valid DAG", {
  incid_matrix <- matrix(0, nrow = 3, ncol = 3)
  incid_matrix[2, 1] <- 1
  incid_matrix[3, 2] <- 1
  ances <- update_ancestor_matrix(incid_matrix)

  expect_equal(check_ances_matrix(ances), 0)
})

test_that("GenerateNetwork produces valid DAGs with a maximum in-degree of 2", {
  # test different network sizes to ensure robustness
  for (n in c(5, 10, 20)) {
    set.seed(35) # ensure reproducibility
    net <- GenerateNetwork(num.node = n)
    # structural check: must be a square matrix of size n x n
    expect_equal(nrow(net), n, info = paste("Failed for n =", n))
    expect_equal(ncol(net), n, info = paste("Failed for n =", n))
    # DAG validity check: transitive closure must have zero on the diagonal
    incid <- (net > 0) * 1
    ances <- update_ancestor_matrix(incid)
    expect_equal(sum(diag(ances)), 0, info = paste("Network of size", n, "contains a cycle"))
    # In-degree constraint check: no node should have more than 2 parents
    in_degrees <- rowSums(incid)
    expect_true(all(in_degrees <= 2), info = paste("Network of size", n, "has a node with in-degree > 2"))
  }
})

test_that("GenerateNetwork produces valid two-node networks", {
  for (seed in 1:20) {
    set.seed(seed)
    net <- GenerateNetwork(2)
    expect_equal(dim(net), c(2, 2))
    expect_true(all(diag(net) == 0) && sum(net != 0) <= 1)
    expect_true(all(net %in% c(0, 11, 12)))
  }
})

test_that("GenerateNetwork retries on cyclic proposals", {
  assign("bbni_retried", FALSE, envir = .GlobalEnv)
  on.exit({
    untrace("check_ances_matrix", where = asNamespace("BBNI"))
    rm("bbni_retried", envir = .GlobalEnv)
  }, add = TRUE)
  trace("check_ances_matrix",
        exit = quote(
          if (returnValue() > 0)
            assign("bbni_retried", TRUE, envir = .GlobalEnv)
        ),
        where = asNamespace("BBNI"), print = FALSE)
  for (s in 1:50) {
    set.seed(s)
    GenerateNetwork(3)
    if (get("bbni_retried", envir = .GlobalEnv)) break
  }
  expect_true(get("bbni_retried", envir = .GlobalEnv))
})

test_that("draw_pair matches exact joint probabilities", {
  net <- matrix(0, nrow = 3, ncol = 3)
  net[3, 1] <- 11
  choices <- list(
    rbind(c(0, 0, 0, 0, -10), c(2, 2, 11, 4, -3), c(2, 2, 12, 4, -3), c(3, 3, 11, 1, -3)),
    rbind(c(0, 0, 0, 0, -10), c(1, 1, 11, 3, -3), c(3, 3, 11, 5, -3), c(3, 3, 12, 5, -3))
  )
  grid <- expand.grid(1:4, 1:4)
  score <- apply(grid, 1, function(g) {
    first <- choices[[1]][g[1], ]
    second <- choices[[2]][g[2], ]
    net[1, first[1:2]] <- first[3]
    net[2, second[1:2]] <- second[3]
    if (check_ances_matrix(update_ancestor_matrix((net > 0) * 1)) > 0) {
      return(-Inf)
    }
    errors <- 2 + first[4] + second[4]
    total <- 10 * sum(rowSums(net) > 0)
    first[5] + second[5] + lbeta(errors + 2, total - errors + 10)
  })
  exact <- exp(score - max(score)) / sum(exp(score - max(score)))
  key <- function(first, second) paste(c(first[c(1, 3)], second[c(1, 3)]), collapse = " ")
  keys <- apply(grid, 1, function(g) key(choices[[1]][g[1], ], choices[[2]][g[2], ]))
  set.seed(1)
  draws <- replicate(5000, {
    picks <- draw_pair(choices, 1:2, net, 2, 10, c(2, 10))
    key(picks[1, ], picks[2, ])
  })
  observed <- as.numeric(table(factor(draws, levels = keys))) / 5000
  expect_equal(observed[exact == 0], rep(0, sum(exact == 0)))
  expect_lt(max(abs(observed - exact)), 0.03)
})
