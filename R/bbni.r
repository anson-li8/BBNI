#' Execute Gibbs MCMC Sampler for Boolean Networks
#'
#' Executes a Gibbs Markov chain Monte Carlo (MCMC) algorithm to sample
#' from the joint posterior distribution of Directed Acyclic Graph (DAG) topologies (\eqn{T}{T}) and
#' Boolean logic transition functions (\eqn{F}{F}). In each iteration, randomly selected
#' gene pairs are first jointly updated, followed by individual updates for each gene.
#' For every node, the update resamples the node's parent set (at most two parents) together
#' with its Boolean rule, stored as codes 1--12 in the transition matrix. Candidate parent-set/rule
#' combinations are restricted to those that are consistent with the DAG constraint and are drawn
#' from their exact conditional posterior. No proposals or accept/reject steps are needed.
#'
#' @param GeneData A binary empirical observation matrix (\eqn{G}{G}), where rows represent individual network nodes (genes) and columns represent independent samples or sequential time points.
#' @param num.node An integer representing the total number of network nodes. Defaults to \code{nrow(GeneData)} if not specified.
#' @param SampleSize An integer representing the total number of time points or independent samples in the dataset. Must be at least two for time-series data and at least one for independent data. Defaults to \code{ncol(GeneData)} if not specified.
#' @param prior_para A matrix (with dimensions `(num.node + 1) x 2`) of Beta prior hyperparameters \eqn{\alpha}{\alpha} and \eqn{\beta}{\beta} for root node probabilities and the global noise parameter \eqn{e}{e}. All entries must be strictly positive and finite. Defaults to a flat prior if not specified.
#' @param num_update An integer representing the total number of MCMC iterations to perform. Defaults to 4000 if not specified.
#' @param penalty Structural-prior hyperparameter in \eqn{(0, 1]}{(0, 1]}. A value of \code{1} corresponds to a uniform prior over valid network topologies; values below \code{1} apply an edge-count penalty that favors sparser networks. Defaults to 0.1 if not specified.
#' @param prop.ratio Deprecated. Has no effect and is kept only so that existing code still runs.
#' @param verbose Logical. If TRUE, prints verbose MCMC iteration progress to the console. Default is FALSE.
#' @param timeseries Logical. If TRUE, the algorithm assumes a time-series dataset; the likelihood conditions on the first observation and evaluates all nodes from the second observation onward. The first observation remains available as a predictor. If FALSE, the algorithm assumes independent samples. Default is TRUE.
#' @param burn_in A numeric value greater than or equal to 0 and less than 1 representing the proportion of initial outer iterations to discard as burn-in. Defaults to 0.7 if not specified.
#'
#' @details Posterior edge probabilities (\code{post_edge_prob}) are computed
#' from one thinned sample per outer iteration (a full Gibbs sweep) after
#' discarding \code{burn_in}, as designed in the original method paper.
#'
#' @return A list containing the recorded states of the MCMC chain. Specifically, \code{networks} (a list of sampled transition function matrices) and \code{log_posterior} (a numeric vector of log-posterior scores at initialization and after each single-node update; joint updates of gene pairs are not recorded separately). These represent samples drawn from the posterior distribution \eqn{P(T,F|G)}{P(T,F|G)} used for Bayesian model averaging. Additionally, the \code{post_edge_prob} (matrix of marginal posterior edge probabilities) and \code{burn_in} ratio are returned in the list.
#' The result is a classed \code{bbni} object, so \code{print()}, \code{summary()}, and \code{plot()} methods are available (see \code{?bbni_class}).
#'
#' @examples
#' # 1. Define network parameters
#' set.seed(235)
#' num_nodes <- 8
#' sample_size <- 50
#'
#' # 2. Generate true network and simulate data
#' true_network <- GenerateNetwork(num.node = num_nodes)
#'
#' # Set up Beta priors for root-node probabilities and the noise rate
#' prior_para <- matrix(3, nrow = num_nodes + 1, ncol = 2)
#' prior_para[num_nodes + 1, 1] <- 2
#' prior_para[num_nodes + 1, 2] <- 100
#'
#' # Simulate parameters
#' para <- numeric(num_nodes + 1)
#' for (i in 1:(num_nodes + 1)) {
#'   para[i] <- stats::rbeta(1, prior_para[i, 1], prior_para[i, 2])
#' }
#' para[num_nodes + 1] <- 0.1 # Fixed noise rate for simulation
#'
#' error_matrix <- matrix(stats::rbinom(num_nodes * sample_size, 1, para[num_nodes + 1]),
#'   nrow = num_nodes, ncol = sample_size
#' )
#'
#' dummy_data <- GenerateSample(
#'   trans_matrix = true_network,
#'   SampleSize = sample_size,
#'   para = para,
#'   error = error_matrix
#' )
#'
#' # 3. Run the MCMC sampler (silently)
#' mcmc_results <- run_bbni(
#'   GeneData = dummy_data,
#'   prior_para = prior_para,
#'   num_update = 80 # Scaled down for example speed
#' )
#'
#' # 4. Visualize results
#' plot_bbni(mcmc_results, true_network = true_network, threshold = 0.5)
#' plot_trace(mcmc_results)
#'
#' @importFrom utils setTxtProgressBar txtProgressBar
#' @export
run_bbni <- function(GeneData, num.node = nrow(GeneData), SampleSize = ncol(GeneData), prior_para = NULL,
                     num_update = 4000, penalty = 0.1, prop.ratio = 0.1, verbose = FALSE, timeseries = TRUE, burn_in = 0.7) {
  # Generate flat priors if not provided by user
  if (is.null(prior_para)) {
    prior_para <- matrix(1, nrow = num.node + 1, ncol = 2)
  }
  # validate penalty: must be in (0, 1]
  if (!is.numeric(penalty) || length(penalty) != 1 || penalty <= 0 || penalty > 1) {
    stop("'penalty' must be a single numeric value in (0, 1]. Use penalty = 1 for a uniform topology prior.", call. = FALSE)
  }
  # validate prop.ratio
  if (!is.numeric(prop.ratio) || length(prop.ratio) != 1 || prop.ratio < 0 || prop.ratio > 1) {
    stop("'prop.ratio' must be a single numeric value in [0, 1].", call. = FALSE)
  }
  if (!missing(prop.ratio)) {
    warning("'prop.ratio' is deprecated and has no effect.", call. = FALSE)
  }
  # validate GeneData
  if (!is.matrix(GeneData) || !is.numeric(GeneData)) {
    stop("'GeneData' must be a numeric matrix of binary (0/1) expression states.", call. = FALSE)
  }
  if (anyNA(GeneData)) {
    stop("'GeneData' contains missing values. BBNI requires complete data.", call. = FALSE)
  }
  if (!all(GeneData %in% c(0, 1))) {
    stop("'GeneData' must contain only binary values (0 or 1).", call. = FALSE)
  }
  if (!is.numeric(num.node) || length(num.node) != 1 || num.node < 1 || num.node != round(num.node)) {
    stop("'num.node' must be a single positive integer.", call. = FALSE)
  }
  # validate Sample Size
  if (!is.numeric(SampleSize) || length(SampleSize) != 1 || SampleSize < 1 || SampleSize != round(SampleSize)) {
    stop("'SampleSize' must be a single positive integer.", call. = FALSE)
  }
  # validate that num.node and SampleSize match the dimensions of GeneData
  if (num.node != nrow(GeneData)) {
    stop(sprintf("'num.node' (%d) must equal nrow(GeneData) (%d).", num.node, nrow(GeneData)), call. = FALSE)
  }
  if (SampleSize != ncol(GeneData)) {
    stop(sprintf("'SampleSize' (%d) must equal ncol(GeneData) (%d).", SampleSize, ncol(GeneData)), call. = FALSE)
  }
  # validate prior_para
  if (!is.null(prior_para)) {
    if (!is.matrix(prior_para) || !is.numeric(prior_para) ||
        nrow(prior_para) != num.node + 1 || ncol(prior_para) != 2) {
      stop("'prior_para' must be a numeric matrix with dimensions (num.node + 1) x 2.", call. = FALSE)
    }
    if (any(!is.finite(prior_para)) || any(prior_para <= 0)) {
      stop("'prior_para' must have positive finite entries.", call. = FALSE)
    }
  }
  # validate num_update
  if (!is.numeric(num_update) || length(num_update) != 1 || num_update < 1 || num_update != round(num_update)) {
    stop("'num_update' must be a single positive integer.", call. = FALSE)
  }
  # validate verbose and timeseries
  if (!is.logical(verbose) || length(verbose) != 1) {
    stop("'verbose' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(timeseries) || length(timeseries) != 1 || is.na(timeseries)) {
    stop("'timeseries' must be TRUE or FALSE.", call. = FALSE)
  }
  if (timeseries && SampleSize < 2) {
    stop("'SampleSize' must be at least 2 for time series.", call. = FALSE)
  }
  # validate burn_in
  if (!is.numeric(burn_in) || length(burn_in) != 1 || burn_in < 0 || burn_in >= 1) {
    stop("'burn_in' must be a single numeric value in [0, 1).", call. = FALSE)
  }
  n_obs <- if (timeseries) SampleSize - 1 else SampleSize
  parents <- GeneData[, seq_len(n_obs), drop = FALSE] == 1
  children <- GeneData[, seq_len(n_obs) + SampleSize - n_obs, drop = FALSE] == 1
  choices <- list()
  for (i in seq_len(num.node)) {
    ones <- sum(children[i, ])
    root_score <- lbeta(prior_para[i, 1] + ones, prior_para[i, 2] + n_obs - ones) - lbeta(prior_para[i, 1], prior_para[i, 2])
    node_choices <- list(c(0, 0, 0, 0, root_score))
    for (a in seq_len(num.node)[-i]) {
      p <- parents[a, ]
      wrong <- sum(p != children[i, ])
      node_choices[[length(node_choices) + 1]] <- cbind(a, a, 11:12, c(wrong, n_obs - wrong), log(penalty) - log(2))
      for (b in setdiff(seq_len(num.node), c(seq_len(a), i))) {
        q <- parents[b, ]
        rules <- rbind(p & q, !(p & q), p | q, !(p | q), !p | q, p | !q, !p & q, p & !q, xor(p, q), !xor(p, q))
        wrong <- rowSums(rules != rep(children[i, ], each = 10))
        node_choices[[length(node_choices) + 1]] <- cbind(a, b, 1:10, wrong, 2 * log(penalty) - log(10))
      }
    }
    choices[[i]] <- do.call(rbind, node_choices)
  }
  trans_func_matrix <- matrix(0, nrow = num.node, ncol = num.node)
  mismatch <- numeric(num.node)
  Trans_Func_Matrix <- list(trans_func_matrix) # Matrix: Transition Function Matrix for the whole chain
  aa <- Error_LLH(GeneData = GeneData, SampleSize = SampleSize, num.node = num.node, prior_para = prior_para, penalty = penalty, TRFUM = trans_func_matrix, timeseries = timeseries)
  all_logpost <- aa[[1]][length(aa[[1]])]
  iter <- 1
  if (verbose) {
    # initialize progress bar
    cat("Running BBNI MCMC Sampling...\n")
    pb <- txtProgressBar(min = 0, max = num_update, style = 3)
  }
  for (ii in 1:num_update) { # run ii full rounds, with each round of num.node times
    update_order <- sample.int(num.node, num.node, replace = FALSE)
    for (p in seq_len(num.node %/% 2)) {
      pair <- update_order[c(2 * p - 1, 2 * p)]
      trans_func_matrix[pair, ] <- 0
      mismatch[pair] <- 0
      picks <- draw_pair(choices[pair], pair, trans_func_matrix, sum(mismatch), n_obs, prior_para[num.node + 1, ])
      for (j in 1:2) {
        trans_func_matrix[pair[j], picks[j, 1:2]] <- picks[j, 3]
        mismatch[pair[j]] <- picks[j, 4]
      }
    }
    for (k in seq_along(update_order)) { #   consider the updating node g_k
      if (verbose) {
        # update progress bar
        setTxtProgressBar(pb, ii)
      }
      node <- update_order[k]
      trans_func_matrix[node, ] <- 0
      mismatch[node] <- 0
      ances_matrix <- update_ancestor_matrix((trans_func_matrix > 0) * 1)
      legal <- c(TRUE, ances_matrix[, node] == 0)
      choice <- choices[[node]]
      choice <- choice[legal[choice[, 1] + 1] & legal[choice[, 2] + 1], , drop = FALSE]
      errors <- sum(mismatch) + choice[, 4]
      total <- (sum(rowSums(trans_func_matrix) > 0) + (choice[, 1] > 0)) * n_obs
      score <- choice[, 5] + lbeta(errors + prior_para[num.node + 1, 1], total - errors + prior_para[num.node + 1, 2])
      pick <- choice[sample.int(nrow(choice), 1, prob = exp(score - max(score))), ]
      trans_func_matrix[node, pick[1:2]] <- pick[3]
      mismatch[node] <- pick[4]
      iter <- iter + 1
      aa <- Error_LLH(GeneData = GeneData, SampleSize = SampleSize, num.node = num.node, prior_para = prior_para, penalty = penalty, TRFUM = trans_func_matrix, timeseries = timeseries)
      all_logpost[iter] <- aa[[1]][length(aa[[1]])]
      Trans_Func_Matrix[[iter]] <- trans_func_matrix
    } # end of updating
  } # end of num_update
  # thin to one sample per completed outer iteration (a full Gibbs sweep)
  keep_iter <- seq(floor(burn_in * num_update) + 1L, num_update)
  post_samples <- Trans_Func_Matrix[num.node * keep_iter + 1L]
  # calculate the posterior probability of each edge
  post_edge_prob <- Reduce(`+`, lapply(post_samples, function(m) (m > 0) * 1)) / length(post_samples)
  rownames(post_edge_prob) <- rownames(GeneData)
  colnames(post_edge_prob) <- rownames(GeneData)
  # return results as a list with attributes
  out <- list(
    networks = Trans_Func_Matrix,
    log_posterior = all_logpost,
    post_edge_prob = post_edge_prob,
    burn_in = burn_in
  )
  attr(out, "num.node") <- num.node
  attr(out, "SampleSize") <- SampleSize
  attr(out, "num_update") <- num_update
  attr(out, "timeseries") <- timeseries
  # set class for the output object
  class(out) <- "bbni"
  if (verbose) {
    print(out)
  }
  return(out)
}
