#' Calculate Collapsed Posterior Log-Probability
#'
#' Calculates the collapsed posterior log-probability of a proposed network
#' topology (\eqn{T}{T}) and its Boolean functions (\eqn{F}{F}) given the observed data (\eqn{G}{G}).
#' It parses the transition function matrix (TRFUM) into root and non-root nodes,
#' predicts each node's value based on its Boolean rule, counts mismatches, and
#' evaluates the Beta-Binomial collapsed likelihood. By integrating out Bernoulli
#' parameters \eqn{\theta = \{p_E, p_i\}}{\theta = {p_E, p_i}} under Beta priors, the function computes
#' \eqn{\log p(T, F \mid G)}{\log p(T, F | G)}, the model score for the MCMC algorithm.
#'
#' @param TRFUM A matrix combining the current network topology and the specific Boolean logic functions assigned to each node (integer codes 1-12).
#' @param GeneData A matrix of the observed binary gene expression time-series dataset (rows = nodes, columns = time points).
#' @param SampleSize An integer representing the total number of time points/samples in `GeneData`.
#' @param num.node An integer representing the total number of genes/nodes in the network.
#' @param prior_para A matrix of Beta distribution hyperparameters (\eqn{\alpha, \beta}{\alpha, \beta}) for root nodes and the global noise parameter \eqn{e}{e}.
#' @param penalty Structural-prior hyperparameter in \eqn{(0, 1]}{(0, 1]}. A value of \code{1} corresponds to a uniform prior over valid network topologies; values below \code{1} apply an edge-count penalty that favors sparser networks.
#'
#' @return A list of two vectors evaluating model fit. `results[[1]]` contains `[ErrorFactor, RootFactor, likelihood, post_para, log_post_model]`, where `log_post_model` is the collapsed posterior metric \eqn{\log p(T, F \mid G)}{\log p(T, F | G)}. `results[[2]]` contains `[para_sample, mismatch, Perror]`, providing point estimates of the root ON-probabilities, total mismatches, and estimated noise error rate \eqn{e}{e}.
#' @noRd
Error_LLH <- function(TRFUM, GeneData, SampleSize, num.node, prior_para, penalty, timeseries = TRUE) {
  if (timeseries) {
    idx_child <- 2:SampleSize
    idx_parent <- 1:(SampleSize - 1)
  } else {
    idx_child <- 1:SampleSize
    idx_parent <- 1:SampleSize
  }
  n_obs <- length(idx_child)
  # speedup. vectorized row processing w/ pre-allocated memory instead of nested loops
  # drops time complexity from O(N^2) -> O(N)
  n <- nrow(TRFUM)
  row_has_parent <- rowSums(TRFUM != 0) > 0
  root_node <- which(!row_has_parent)
  nonroot_rows <- which(row_has_parent)
  InOutPair <- vector("list", length(nonroot_rows))
  for (idx in seq_along(nonroot_rows)) {
    i <- nonroot_rows[idx]
    jj <- which(TRFUM[i, ] != 0)
    p <- TRFUM[i, jj]
    InOutPair[[idx]] <- c(i, jj, p[length(p)])
  }
  n_nonroot <- length(InOutPair)
  mismatch <- 0
  gene_row_sums <- rowSums(GeneData[, idx_child, drop = FALSE])
  if (n_nonroot > 0) {
    for (i in seq_along(InOutPair)) {
      # reduce need of constant list indexing / length calls
      pair <- InOutPair[[i]]
      rule <- pair[length(pair)]
      out_node <- pair[1]
      child <- GeneData[out_node, idx_child]
      # handle node extraction based on the rule threshold
      if (rule <= 10) {
        parent1 <- GeneData[pair[2], idx_parent]
        parent2 <- GeneData[pair[3], idx_parent]
      } else {
        parent1 <- GeneData[pair[2], idx_parent]
      }
      # switch case
      mismatch <- mismatch + switch(rule,
      # 1
      sum(bitwXor(child, bitwAnd(parent1, parent2))),
      # 2
      sum(bitwXor(child, 1 - bitwAnd(parent1, parent2))),
      # 3
      sum(bitwXor(child, bitwOr(parent1, parent2))),
      # 4
      sum(bitwXor(child, 1 - bitwOr(parent1, parent2))),
      # 5
      sum(bitwXor(child, bitwOr(1 - parent1, parent2))),
      # 6
      sum(bitwXor(child, bitwOr(parent1, 1 - parent2))),
      # 7
      sum(bitwXor(child, bitwAnd(1 - parent1, parent2))),
      # 8
      sum(bitwXor(child, bitwAnd(parent1, 1 - parent2))),
      # 9
      sum(bitwXor(child, bitwXor(parent1, parent2))),
      # 10
      sum(bitwXor(child, 1 - bitwXor(parent1, parent2))),
      # 11
      sum(bitwXor(child, parent1)),
      # 12
      sum(bitwXor(child, 1 - parent1))
      )
    }
  }
  pseudo_count <- 0.0001
  raw_mismatch <- mismatch
  mismatch <- raw_mismatch + pseudo_count
  # use effective observation count for noise calculations
  if (n_nonroot > 0) {
    Perror <- mismatch / (n_nonroot * n_obs + pseudo_count)
    ErrorFactor <- mismatch * log(Perror) + (n_nonroot * n_obs - mismatch + pseudo_count) * log(1 - Perror)
    ErrorPrior <- (prior_para[num.node + 1, 1] - 1) * log(Perror) + (prior_para[num.node + 1, 2] - 1) * log(1 - Perror)
  } else {
    Perror <- NA
    ErrorFactor <- NA
    ErrorPrior <- 0
  }
  RootFactor <- numeric()
  RootPrior <- numeric()
  succ_count <- numeric()
  succ_prob <- numeric()
  for (i in seq_along(root_node)) {
    succ_count[i] <- gene_row_sums[root_node[i]] + pseudo_count
    succ_prob[i] <- succ_count[i] / (n_obs + pseudo_count)
    RootFactor[i] <- succ_count[i] * log(succ_prob[i]) + (n_obs + pseudo_count - succ_count[i]) * log(1 - succ_prob[i])

    RootPrior[i] <- (prior_para[root_node[i], 1] - 1) * log(succ_prob[i]) + (prior_para[root_node[i], 2] - 1) * log(1 - succ_prob[i])
  }
  if (n_nonroot == 0) { # all nodes are root nodes
    likelihood <- sum(RootFactor)
    post_para <- sum(RootFactor) + sum(RootPrior)
    log_post_model <- 0
    for (i in seq_len(nrow(TRFUM))) {
      nume <- lbeta(prior_para[i, 1] + gene_row_sums[i], prior_para[i, 2] + n_obs - gene_row_sums[i])
      deno <- lbeta(prior_para[i, 1], prior_para[i, 2])
      log_post_model <- log_post_model + nume - deno
    }
    log_post_model <- log_post_model + length(TRFUM[TRFUM>0]) * log(penalty)
    ErrorFactor <- NA
    Perror <- NA
    mismatch <- NA
  }
  if (n_nonroot > 0) { # exist non root nodes
    likelihood <- ErrorFactor + sum(RootFactor)
    post_para <- ErrorFactor + sum(RootFactor) + sum(RootPrior) + ErrorPrior
    log_post_model <- 0
    for (i in seq_along(root_node)) {
      index <- root_node[i]
      nume <- lbeta(prior_para[index, 1] + gene_row_sums[index], prior_para[index, 2] + n_obs - gene_row_sums[index])
      deno <- lbeta(prior_para[index, 1], prior_para[index, 2])
      log_post_model <- log_post_model + nume - deno
    }
    noise_nume <- lbeta(raw_mismatch + prior_para[num.node + 1, 1], n_nonroot * n_obs - raw_mismatch + prior_para[num.node + 1, 2])
    noise_deno <- lbeta(prior_para[num.node + 1, 1], prior_para[num.node + 1, 2])
    log_post_model <- log_post_model + noise_nume - noise_deno
    log_post_model <- log_post_model + length(TRFUM[TRFUM>0]) * log(penalty)
    log_post_model <- log_post_model - sum(log(c(1, 2, 10))[rowSums(TRFUM > 0) + 1])
  }
  result <- list()
  result[[1]] <- c(ErrorFactor, RootFactor, likelihood, post_para, log_post_model)
  para_sample <- rep(NA, num.node)
  para_sample[root_node] <- succ_prob
  result[[2]] <- c(para_sample, mismatch, Perror)
  return(result)
}
