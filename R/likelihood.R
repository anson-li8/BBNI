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
    child_cols <- 2:SampleSize
    parent_cols <- 1:(SampleSize - 1)
  } else {
    child_cols <- 1:SampleSize
    parent_cols <- 1:SampleSize
  }
  n_obs <- length(child_cols)
  noise_prior <- prior_para[num.node + 1, ]
  has_parent <- rowSums(TRFUM != 0) > 0
  root_nodes <- which(!has_parent)
  nonroot_nodes <- which(has_parent)
  n_nonroot <- length(nonroot_nodes)
  n_mismatch <- 0
  for (node in nonroot_nodes) {
    parents <- which(TRFUM[node, ] != 0)
    rule <- TRFUM[node, parents[1]]
    predicted <- apply_boolean_rule(rule, GeneData[parents, parent_cols, drop = FALSE])
    n_mismatch <- n_mismatch + sum(GeneData[node, child_cols] != predicted)
  }
  pseudo_count <- 0.0001
  n_ones <- rowSums(GeneData[, child_cols, drop = FALSE])
  RootFactor <- numeric(length(root_nodes))
  RootPrior <- numeric(length(root_nodes))
  on_prob <- numeric(length(root_nodes))
  log_post_model <- 0
  for (i in seq_along(root_nodes)) {
    node <- root_nodes[i]
    on_count <- n_ones[node] + pseudo_count
    on_prob[i] <- on_count / (n_obs + pseudo_count)
    RootFactor[i] <- on_count * log(on_prob[i]) + (n_obs + pseudo_count - on_count) * log(1 - on_prob[i])
    RootPrior[i] <- (prior_para[node, 1] - 1) * log(on_prob[i]) + (prior_para[node, 2] - 1) * log(1 - on_prob[i])
    log_post_model <- log_post_model +
      lbeta(prior_para[node, 1] + n_ones[node], prior_para[node, 2] + n_obs - n_ones[node]) -
      lbeta(prior_para[node, 1], prior_para[node, 2])
  }
  if (n_nonroot > 0) {
    n_predictions <- n_nonroot * n_obs
    mismatch <- n_mismatch + pseudo_count
    Perror <- mismatch / (n_predictions + pseudo_count)
    ErrorFactor <- mismatch * log(Perror) + (n_predictions - mismatch + pseudo_count) * log(1 - Perror)
    ErrorPrior <- (noise_prior[1] - 1) * log(Perror) + (noise_prior[2] - 1) * log(1 - Perror)
    likelihood <- ErrorFactor + sum(RootFactor)
    post_para <- ErrorFactor + sum(RootFactor) + sum(RootPrior) + ErrorPrior
    log_post_model <- log_post_model +
      lbeta(n_mismatch + noise_prior[1], n_predictions - n_mismatch + noise_prior[2]) -
      lbeta(noise_prior[1], noise_prior[2])
    n_parents <- rowSums(TRFUM > 0)
    n_rules <- c(1, 2, 10)[n_parents + 1]
    log_post_model <- log_post_model + sum(n_parents) * log(penalty)
    log_post_model <- log_post_model - sum(log(n_rules))
  } else { # all nodes are root nodes
    mismatch <- NA
    Perror <- NA
    ErrorFactor <- NA
    likelihood <- sum(RootFactor)
    post_para <- sum(RootFactor) + sum(RootPrior)
  }
  para_sample <- rep(NA, num.node)
  para_sample[root_nodes] <- on_prob
  result <- list()
  result[[1]] <- c(ErrorFactor, RootFactor, likelihood, post_para, log_post_model)
  result[[2]] <- c(para_sample, mismatch, Perror)
  return(result)
}
