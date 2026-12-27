#' BBNI MCMC Output Class
#'
#' @description
#' `run_bbni()` returns a list of class `bbni` containing the sampled path of
#' the Gibbs chain. Classed objects have `print()`, `summary()`,
#' and `plot()` methods; all list components remain directly accessible via `$`.
#'
#' @details
#' Components:
#' - `networks`: list of MCMC sampled transition-function matrices.
#' - `log_posterior`: numeric vector of collapsed log-posterior values.
#' - `post_edge_prob`: matrix of marginal posterior edge probabilities; entry
#'   `[i, j]` is the probability of the directed edge `j -> i`.
#' - `burn_in`: the burn-in ratio used for posterior summarization.
#'
#' Run metadata (`num.node`, `SampleSize`, `num_update`, `timeseries`) is
#' stored as attributes.
#'
#' @name bbni_class
#' @seealso [run_bbni()], [print.bbni()], [summary.bbni()], [plot.bbni()]
NULL

#' Print a BBNI MCMC Object
#'
#' The default display method for `bbni` objects. It provides
#' a one-line overview instead of a statistical summary; use
#' `summary()` for posterior statistics and `plot()` for trace plots.
#'
#' @param x A `bbni` object returned by `run_bbni()`.
#' @param ... Additional arguments (ignored).
#' @return `x`, invisibly.
#' @method print bbni
#' @export
#' @examples
#' set.seed(123)
#' net <- GenerateNetwork(5)
#' data <- GenerateSample(net, 100)
#' res <- run_bbni(data, num_update = 50)
#' print(res)
print.bbni <- function(x, ...) {
  n <- nrow(x$post_edge_prob)
  n_iter <- attr(x, "num_update")
  if (is.null(n_iter)) {
    n_iter <- (length(x$networks) - 1L) / n
  }
  data_type <- if (isTRUE(attr(x, "timeseries"))) "time-series" else "independent"
  cat("<bbni> Bayesian Boolean Network Inference MCMC output\n")
  cat(sprintf("%d nodes | %d outer iterations | %s data\n", n, n_iter, data_type))
  cat("Use summary() for posterior edge statistics and plot() for the trace plot.\n")
  invisible(x)
}

#' Posterior Summary of a BBNI MCMC Object
#'
#' Prints a statistical summary of the MCMC run and returns a structured list
#' of posterior quantities for further usage in downstream code.
#'
#' @param object A `bbni` object returned by `run_bbni()`.
#' @param threshold Numeric. Only edges with posterior probabilities strictly above this threshold are counted as strong edges.
#' @param n_top Integer. Number of highest-posterior edges to display and
#'   include in `top_edges`.
#' @param ... Additional arguments (ignored).
#' @return A list with components `num_nodes`, `num_update`, `burn_in`,
#'   `final_log_posterior`, `n_strong_edges`, and `top_edges`
#'   (data frame with columns `child`, `parent`, and `posterior`).
#' @method summary bbni
#' @export
#' @examples
#' set.seed(123)
#' net <- GenerateNetwork(5)
#' data <- GenerateSample(net, 100)
#' res <- run_bbni(data, num_update = 50)
#' summary(res, threshold = 0.6, n_top = 3)
summary.bbni <- function(object, threshold = 0.5, n_top = 5, ...) {
  edge_prob <- object$post_edge_prob
  diag(edge_prob) <- NA
  n <- nrow(edge_prob)
  n_iter <- attr(object, "num_update")
  if (is.null(n_iter)) {
    n_iter <- (length(object$networks) - 1L) / n
  }
  node_names <- rownames(edge_prob)
  if (is.null(node_names)) {
    node_names <- paste0("N", seq_len(n))
  }
  final_log_posterior <- object$log_posterior[length(object$log_posterior)]
  n_strong_edges <- sum(edge_prob > threshold, na.rm = TRUE)
  edge_order <- order(as.vector(edge_prob), decreasing = TRUE, na.last = NA)
  top_edges <- edge_order[seq_len(min(n_top, length(edge_order)))]
  child <- node_names[row(edge_prob)[top_edges]]
  parent <- node_names[col(edge_prob)[top_edges]]
  posterior <- edge_prob[top_edges]
  cat("BBNI MCMC summary\n")
  cat(sprintf("  Nodes:                 %d\n", n))
  cat(sprintf("  Outer iterations:      %d\n", n_iter))
  cat(sprintf("  Burn-in ratio:         %.2f\n", object$burn_in))
  cat(sprintf("  Final log-posterior:   %.3f\n", final_log_posterior))
  cat(sprintf("  Edges with P > %.2f:    %d\n", threshold, n_strong_edges))
  if (length(top_edges) > 0L) {
    cat("  Highest-posterior edges (child <- parent):\n")
    for (k in seq_along(top_edges)) {
      cat(sprintf("    %s <- %s (P = %.2f)\n", child[k], parent[k], posterior[k]))
    }
  }
  invisible(list(
    num_nodes = n,
    num_update = n_iter,
    burn_in = object$burn_in,
    final_log_posterior = final_log_posterior,
    n_strong_edges = n_strong_edges,
    top_edges = data.frame(child, parent, posterior, stringsAsFactors = FALSE)
  ))
}

#' Plot a BBNI MCMC Object
#'
#' Produces a trace plot of the log-posterior over MCMC iterations. This method
#' delegates to [plot_trace()]. For network visualization, use [plot_bbni()].
#'
#' @param x A `bbni` object returned by `run_bbni()`.
#' @param ... Extra arguments passed to [plot_trace()].
#' @return The invisible return value of [plot_trace()].
#' @method plot bbni
#' @export
#' @examples
#' set.seed(123)
#' net <- GenerateNetwork(5)
#' data <- GenerateSample(net, 100)
#' res <- run_bbni(data, num_update = 50)
#' plot(res)
plot.bbni <- function(x, ...) {
  plot_trace(x, ...)
}
