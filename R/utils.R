#' Calculate Transitive Closure of Adjacency Matrix
#'
#' Calculates the transitive closure of the network's directed adjacency matrix
#' to locate all ancestor-descendant relationships. This is used by the MCMC
#' algorithm to ensure proposed network topologies represent directed acyclic
#' graphs (DAGs) and to prevent illegal cyclic moves when adding or swapping parents.
#' @param incid_matrix A square binary adjacency matrix representing the current network topology.
#'
#' @returns A binary matrix of the same dimensions as `incid_matrix`. An entry of 1 at (i, k) indicates that node k is an ancestor of node i through one or more directed edges.
#' @noRd
update_ancestor_matrix <- function(incid_matrix) {
  n <- nrow(incid_matrix)
  reachable <- incid_matrix
  steps <- ceiling(log2(n))
  for (i in seq_len(steps)) {
    reachable <- (reachable %*% reachable + reachable) > 0
  }
  storage.mode(reachable) <- "double"
  return(reachable)
}

#' Check Ancestor Matrix for Cyclic Loops
#'
#' Ensures that the proposed network topology fulfills the directed acyclic graph
#' (DAG) constraint by checking the diagonal of the ancestor matrix for illegal
#' cyclic loops. This enforces the requirement that adding or swapping parents
#' cannot lead to a cyclic graph during MCMC topology updates.
#'
#' @param ances_matrix A binary transitive closure matrix of the network topology, where an entry of 1 at (i, j) means node j is an ancestor of node i.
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
  descendants <- update_ancestor_matrix((trans_func_matrix > 0) * 1)[, pair]
  descendants[pair[1], 1] <- 1
  descendants[pair[2], 2] <- 1
  has_parent_in <- function(node_choices, nodes) {
    is_member <- c(FALSE, nodes > 0)
    is_member[node_choices[, 1] + 1] | is_member[node_choices[, 2] + 1]
  }
  groups <- list()
  for (j in 1:2) {
    node_choices <- choices[[j]]
    makes_cycle <- has_parent_in(node_choices, descendants[, j])
    node_choices <- node_choices[!makes_cycle, , drop = FALSE]
    links_to_other <- has_parent_in(node_choices, descendants[, 3 - j])
    parent1 <- node_choices[, 1]
    parent2 <- node_choices[, 2]
    node_mismatches <- node_choices[, 4]
    node_score <- node_choices[, 5]
    n_parents <- (parent1 > 0) + (parent2 != parent1)
    group_key <- 6 * node_mismatches + 2 * n_parents + links_to_other
    group_id <- match(group_key, unique(group_key))
    is_first <- !duplicated(group_id)
    group_size <- tabulate(group_id)
    groups[[j]] <- list(
      node_choices = node_choices,
      group_id = group_id,
      links_to_other = links_to_other[is_first],
      mismatches = node_mismatches[is_first],
      has_parents = parent1[is_first] > 0,
      score = node_score[is_first] + log(group_size)
    )
  }
  node1 <- groups[[1]]
  node2 <- groups[[2]]
  total_mismatches <- mismatch + outer(node1$mismatches, node2$mismatches, "+")
  n_nonroot <- sum(rowSums(trans_func_matrix) > 0) + outer(node1$has_parents, node2$has_parents, "+")
  n_predictions <- n_nonroot * n_obs
  score <- outer(node1$score, node2$score, "+") +
    lbeta(total_mismatches + noise_prior[1], n_predictions - total_mismatches + noise_prior[2])
  both_link <- outer(node1$links_to_other, node2$links_to_other, "&")
  score[both_link] <- -Inf
  cumulative_weight <- cumsum(exp(score - max(score)))
  cutoff <- runif(1) * cumulative_weight[length(cumulative_weight)]
  picked_cell <- sum(cumulative_weight <= cutoff) + 1
  picked_groups <- arrayInd(picked_cell, dim(score))
  new_choices <- list()
  for (j in 1:2) {
    rows <- which(groups[[j]]$group_id == picked_groups[j])
    picked <- rows[sample.int(length(rows), 1)]
    new_choices[[j]] <- groups[[j]]$node_choices[picked, ]
  }
  return(do.call(rbind, new_choices))
}

apply_boolean_rule <- function(rule, parent_states) {
  parent1 <- parent_states[1, ]
  if (rule == 11) {
    return(parent1)
  }
  if (rule == 12) {
    return(1 - parent1)
  }
  parent2 <- parent_states[2, ]
  switch(rule,
    bitwAnd(parent1, parent2),
    1 - bitwAnd(parent1, parent2),
    bitwOr(parent1, parent2),
    1 - bitwOr(parent1, parent2),
    bitwOr(1 - parent1, parent2),
    bitwOr(parent1, 1 - parent2),
    bitwAnd(1 - parent1, parent2),
    bitwAnd(parent1, 1 - parent2),
    bitwXor(parent1, parent2),
    1 - bitwXor(parent1, parent2)
  )
}
