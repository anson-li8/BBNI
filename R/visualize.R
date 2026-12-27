#' Plot the Inferred Bayesian Boolean Network
#'
#' @description
#' Visualizes the directed network structure inferred by the BBNI MCMC sampler.
#' This function takes the marginal posterior probability of each directed edge
#' and plots the network using the \code{igraph} package. An edge is inferred
#' only if its posterior probability exceeds the specified threshold.
#'
#' @param results The list returned by \code{run_bbni()}, containing \code{networks} and \code{log_posterior}.
#' @param threshold Numeric. The posterior probability cutoff; only edges with probabilities strictly greater than this value are inferred. Defaults to 0.5.
#' @param node_names Character vector. Optional names for the nodes. Defaults to "N1", "N2", etc.
#' @param true_network Optional square matrix representing the true network topology. If provided, edges will be color-coded to indicate true positives (along with displaying wrong function inferences), false positives, and false negatives. Purely for simulation purposes.
#' @param ... Additional graphical parameters passed to \code{igraph::plot.igraph()}.
#'
#' @return An invisible \code{igraph} object.
#'
#' @examples
#' # 1. Generate synthetic network and time-series data
#' set.seed(123)
#' true_network <- GenerateNetwork(num.node = 5)
#' dummy_data <- GenerateSample(true_network, SampleSize = 15)
#'
#' # 2. Run BBNI sampler
#' prior_para <- matrix(3, nrow = 6, ncol = 2)
#' prior_para[6, 1] <- 2
#' prior_para[6, 2] <- 100
#'
#' results <- run_bbni(dummy_data, prior_para = prior_para, num_update = 100)
#'
#' # 3. Plot inferred network
#' plot_bbni(results, true_network = true_network, threshold = 0.5)
#'
#' @importFrom igraph graph_from_adjacency_matrix plot.igraph
#' @export
plot_bbni <- function(results, threshold = 0.5, node_names = NULL, true_network = NULL, ...) {
  # Make sure igraph is available
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("Package \"igraph\" is required for plotting. Please install it.", call. = FALSE)
  }
  # Validate parameters
  if (!is.list(results) || (is.null(results$post_edge_prob) && is.null(results$networks))) {
    stop("'results' must be a 'bbni' object returned by run_bbni().", call. = FALSE)
  }
  if (!is.numeric(threshold) || length(threshold) != 1 || threshold < 0 || threshold > 1) {
    stop("'threshold' must be a single numeric value in [0, 1].", call. = FALSE)
  }
  # Extract list of networks and calculate posterior probabilities
  if (!is.null(results$post_edge_prob)) {
    edge_prob <- results$post_edge_prob
  } else {
    # fallback by manually calculate
    edge_count <- 0
    for (network in results$networks) {
      edge_count <- edge_count + (network > 0)
    }
    edge_prob <- edge_count / length(results$networks)
  }
  # Filter probability matrix based on threshold
  adj_matrix <- ifelse(edge_prob > threshold, 1, 0)
  diag(adj_matrix) <- 0
  num_nodes <- nrow(edge_prob)

  # Validate node_names and true_network BEFORE reaching dimnames
  if (!is.null(node_names) && (!is.character(node_names) || length(node_names) != num_nodes)) {
    stop(sprintf("'node_names' must be a character vector of length %d.", num_nodes), call. = FALSE)
  }
  if (!is.null(true_network) && (!is.matrix(true_network) ||
                                 nrow(true_network) != num_nodes || ncol(true_network) != num_nodes)) {
    stop(sprintf("'true_network' must be a square %d x %d matrix.", num_nodes, num_nodes), call. = FALSE)
  }

  # Assign node names if provided, otherwise default to N1, N2...
  if (is.null(node_names)) {
    node_names <- paste0("N", 1:num_nodes)
    node_size <- 12   # short N-labels: keep current look
    label_size <- 0.7
  } else {
    node_size <- 20   # real gene names (e.g. CDC20), bigger circle + smaller text so labels fit
    label_size <- 0.6
  }
  rownames(adj_matrix) <- node_names
  colnames(adj_matrix) <- node_names
  # get functions for inferred edges
  inferred_rules <- matrix(0, num_nodes, num_nodes)
  # filter out burn-in samples so function inference isn't polluted by early chain states
  total_samples <- length(results$networks)
  burn_in_ratio <- if (!is.null(results$burn_in)) results$burn_in else 0
  burn_in_steps <- floor(burn_in_ratio * (total_samples - 1))
  post_samples <- results$networks[(burn_in_steps + 2):total_samples]
  for (i in 1:num_nodes) {
    for (j in 1:num_nodes) {
      if (adj_matrix[i, j] == 1) {
        sampled_rules <- sapply(post_samples, function(network) network[i, j])
        sampled_rules <- sampled_rules[sampled_rules > 0]
        if (length(sampled_rules) > 0) {
          rule_counts <- table(sampled_rules)
          inferred_rules[i, j] <- as.integer(names(which.max(rule_counts)))
        }
      }
    }
  }
  # if ground truth provided, color-code to show model performance
  if (!is.null(true_network)) {
    true_edges <- (true_network > 0) * 1
    diag(true_edges) <- 0
    all_edges <- (adj_matrix | true_edges) * 1
    graph <- igraph::graph_from_adjacency_matrix(t(all_edges), mode = "directed")
    edge_list <- igraph::as_edgelist(graph, names = FALSE)
    child_parent <- cbind(edge_list[, 2], edge_list[, 1])
    is_true <- true_edges[child_parent] == 1
    is_inferred <- adj_matrix[child_parent] == 1
    is_correct_rule <- true_network[child_parent] == inferred_rules[child_parent]
    edge_colors <- rep("darkgray", igraph::ecount(graph))
    edge_colors[is_true & is_inferred & is_correct_rule] <- "darkgreen"   # True Positive
    edge_colors[is_true & is_inferred & !is_correct_rule] <- "darkorange" # True Positive, but wrong function
    edge_colors[!is_true & is_inferred] <- "firebrick"  # False Positive
    edge_colors[is_true & !is_inferred] <- "gray70"     # False Negative (Missed)
    edge_types <- rep(1, igraph::ecount(graph))
    edge_types[is_true & !is_inferred] <- 2             # Dashed for missed edges
    igraph::E(graph)$color <- edge_colors
    igraph::E(graph)$lty <- edge_types
    main_title <- paste0("Inferred vs True Network (P > ", threshold, ")")
  } else {
    # default plotting w/o ground truth
    graph <- igraph::graph_from_adjacency_matrix(t(adj_matrix), mode = "directed")
    igraph::E(graph)$color <- "darkgray"
    igraph::E(graph)$lty <- 1
    main_title <- paste0("Inferred Network (P > ", threshold, ")")
  }
  # plot graph
  igraph::plot.igraph(graph, vertex.size = node_size, vertex.color = "lightblue",
                      vertex.label.color = "black", vertex.label.cex = label_size,
                      edge.arrow.size = 0.4, edge.curved = 0.1,
                      main = main_title, ...)
  # add legend if ground truth was provided
  if (!is.null(true_network)) {
    legend("bottomleft",
           legend = c("Correct (TP)", "Correct (TP), Wrong Function", "Spurious (FP)", "Missed (FN)"),
           col = c("darkgreen", "darkorange", "firebrick", "gray70"),
           lty = c(1, 1, 1, 2), lwd = 2, bty = "n", cex = 0.8)
  }
  # return graph object invisibly in case user wants to manipulate it further
  invisible(graph)
}

#' Plot a Single Boolean Network
#'
#' Visualizes a single directed network topology. For instance, a synthetic "true" network
#' generated by \code{GenerateNetwork()}.
#'
#' @param trans_matrix A square matrix representing the network topology and Boolean rules (e.g., the output of \code{GenerateNetwork()}). Elements greater than 0 indicate a directed edge.
#' @param node_names Character vector. Optional names for the nodes. Defaults to "N1", "N2", etc.
#' @param ... Additional graphical parameters passed to \code{igraph::plot.igraph()}.
#'
#' @return An invisible \code{igraph} object.
#'
#' @examples
#' # 1. Generate synthetic 5-node network topology
#' set.seed(123)
#' true_network <- GenerateNetwork(num.node = 5)
#'
#' # 2. Plot the generated network
#' plot_network(true_network)
#'
#' @importFrom igraph graph_from_adjacency_matrix plot.igraph
#' @export
plot_network <- function(trans_matrix, node_names = NULL, ...) {
  # Make sure igraph is available
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("Package \"igraph\" is required for plotting. Please install it.", call. = FALSE)
  }
  # Validate parameters
  if (!is.matrix(trans_matrix) || nrow(trans_matrix) != ncol(trans_matrix)) {
    stop("'trans_matrix' must be a square matrix.", call. = FALSE)
  }
  if (!is.null(node_names) && (!is.character(node_names) || length(node_names) != nrow(trans_matrix))) {
    stop(sprintf("'node_names' must be a character vector of length %d.", nrow(trans_matrix)), call. = FALSE)
  }
  adj_matrix <- (trans_matrix > 0) * 1
  num_nodes <- nrow(adj_matrix)
  if (is.null(node_names)) {
    node_names <- paste0("N", 1:num_nodes)
  }
  rownames(adj_matrix) <- node_names
  colnames(adj_matrix) <- node_names
  graph <- igraph::graph_from_adjacency_matrix(t(adj_matrix), mode = "directed")
  igraph::plot.igraph(graph, vertex.size = 20, vertex.color = "lightblue",
                      vertex.label.color = "black", vertex.label.cex = 0.8,
                      edge.arrow.size = 0.5, edge.color = "darkgray",
                      main = "Network Topology", ...)
  invisible(graph)
}

#' Plot MCMC Trace for BBNI
#'
#' @description
#' Generates a trace plot of the log-posterior values over iterations of the MCMC
#' to visually assess convergence and stability of the executed Markov chain.
#' Burn-in line is graphed to show when the data started to be utilized for
#' edge-probability calculations.
#'
#' @param results The list returned by \code{run_bbni()}, containing \code{networks} and \code{log_posterior}.
#' @param every An integer specifying the thinning interval (sampling frequency) for plotting. Default is 1, which plots all log-posterior values. Starting with the initial state, one value is plotted every \code{every} single-node updates.
#'
#' @return Invisibly returns the legend information if a burn-in line is drawn, or \code{NULL} otherwise.
#'
#' @examples
#' # 1. Generate synthetic network and time-series data
#' set.seed(123)
#' true_network <- GenerateNetwork(num.node = 5)
#' dummy_data <- GenerateSample(true_network, SampleSize = 15)
#'
#' # 2. Run BBNI sampler
#' prior_para <- matrix(3, nrow = 6, ncol = 2)
#' prior_para[6, 1] <- 2
#' prior_para[6, 2] <- 100
#'
#' results <- run_bbni(dummy_data, prior_para = prior_para, num_update = 100)
#'
#' # 3. Visualize MCMC results
#' plot_trace(results)
#'
#' @importFrom graphics plot abline legend
#' @export
plot_trace <- function(results, every = 1) {
  # Validate parameters
  if (!is.list(results) || !is.numeric(results$log_posterior)) {
    stop("'results' must be a 'bbni' object returned by run_bbni().", call. = FALSE)
  }
  if (!is.numeric(every) || length(every) != 1 || every < 1 || every != round(every)) {
    stop("'every' must be a single positive integer.", call. = FALSE)
  }
  logpost <- results$log_posterior
  xlab <- "Node-level update"
  if (every > 1) {
    logpost <- logpost[seq(1, length(logpost), by = every)]
    xlab <- if (isTRUE(every == attr(results, "num.node"))) "Outer iteration" else "Thinned sample index"
  }
  plot(logpost, type = "l", col = "darkblue",
       xlab = xlab,
       ylab = "Log-Posterior",
       main = "MCMC Trace Plot",
       lwd = 1.5)
  # add vertical line for burn-in if present
  if (!is.null(results$burn_in)) {
    abline(v = results$burn_in * length(logpost), col = "red", lty = 2)
    legend("bottomright", legend = paste("Burn-in =", results$burn_in), col = "red", lty = 2, bty = "n")
  }
}
