#' Calculate Transitive Closure of Adjacency Matrix
#'
#' Calculates the transitive closure of the network's directed adjacency matrix
#' to locate all ancestor-descendant relationships. This is used by the MCMC
#' algorithm to ensure proposed network topologies represent directed acyclic
#' graphs (DAGs) and to prevent illegal cyclic moves when adding or swapping parents.
#' @param incid_matrix A square binary adjacency matrix representing the current network topology.
#'
#' @returns A binary matrix of the same dimensions as `incid_matrix`. An entry of 1 at (i, k) indicates that node i is an ancestor of node k through one or more directed edges.
#' @noRd
update_ancestor_matrix <- function(incid_matrix) {
  n <- nrow(incid_matrix)
  R <- incid_matrix
  steps <- ceiling(log2(n))
  for (s in seq_len(steps)) {
    R <- (R %*% R + R) > 0
  }
  storage.mode(R) <- "double"
  return(R)
}

#' Check Ancestor Matrix for Cyclic Loops
#'
#' Ensures that the proposed network topology fulfills the directed acyclic graph
#' (DAG) constraint by checking the diagonal of the ancestor matrix for illegal
#' cyclic loops. This enforces the requirement that adding or swapping parents
#' cannot lead to a cyclic graph during MCMC topology updates.
#'
#' @param ances_matrix A binary transitive closure matrix of the network topology, where an entry of 1 at (i, j) means node i is an ancestor of node j.
#'
#' @return An integer count of the number of nodes that are ancestors of themselves. A value greater than 0 indicates the proposed topology has cyclic loops and must be rejected.
#' @noRd
check_ances_matrix <- function(ances_matrix) {
  # vectorized
  sum(diag(ances_matrix) == 1)
}

#' Draw Two Nodes' Parents and Rules Jointly
#'
#' Draws the parents and Boolean rules of two nodes jointly from their exact
#' joint full conditional posterior. Unlike a single-node Gibbs update, this can
#' reverse an edge's direction in one draw.
#'
#' @param choices List of two option matrices, one per node. Each matrix has one
#'   row per candidate parent-set/rule combination, with its mismatch count and
#'   log-prior score.
#' @param pair Length-2 integer vector of the node indices to redraw.
#' @param trans_func_matrix Current transition-function matrix, with the rows for
#'   `pair` zeroed so the pair is excluded from the fixed part.
#' @param mismatch Single number; the total mismatches over all nodes outside
#'   `pair`. The pair's own counts are set to 0 before the call.
#' @param n_obs Number of observations per node.
#' @param noise_prior Length-two numeric vector of Beta parameters for the global
#'   noise rate.
#'
#' @return A two-row matrix, one row per node: columns 1-2 are the sampled
#'   parents, column 3 the rule code, column 4 the mismatch count, and column 5
#'   the score.
#' @noRd
draw_pair <- function(choices, pair, trans_func_matrix, mismatch, n_obs, noise_prior) {
  below <- update_ancestor_matrix((trans_func_matrix > 0) * 1)[, pair]
  below[cbind(pair, 1:2)] <- 1
  has_parent_in <- function(choice, nodes) {
    c(0, nodes)[choice[, 1] + 1] + c(0, nodes)[choice[, 2] + 1] > 0
  }
  groups <- list()
  for (j in 1:2) {
    choice <- choices[[j]]
    choice <- choice[!has_parent_in(choice, below[, j]), , drop = FALSE]
    crosses <- has_parent_in(choice, below[, 3 - j])
    key <- 6 * choice[, 4] + 2 * ((choice[, 1] > 0) + (choice[, 2] != choice[, 1])) + crosses
    id <- match(key, unique(key))
    first <- !duplicated(id)
    groups[[j]] <- list(choice = choice, id = id, crosses = crosses[first], errors = choice[first, 4],
                        used = choice[first, 1] > 0, score = choice[first, 5] + log(tabulate(id)))
  }
  a <- groups[[1]]
  b <- groups[[2]]
  errors <- mismatch + outer(a$errors, b$errors, "+")
  total <- (sum(rowSums(trans_func_matrix) > 0) + outer(a$used, b$used, "+")) * n_obs
  score <- outer(a$score, b$score, "+") + lbeta(errors + noise_prior[1], total - errors + noise_prior[2])
  score[outer(a$crosses, b$crosses, "&")] <- -Inf
  weight <- cumsum(exp(score - max(score)))
  pick <- arrayInd(sum(weight <= runif(1) * weight[length(weight)]) + 1, dim(score))
  t(sapply(1:2, function(j) {
    rows <- which(groups[[j]]$id == pick[j])
    groups[[j]]$choice[rows[sample.int(length(rows), 1)], ]
  }))
}
