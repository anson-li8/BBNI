# From benchmarks/: Rscript --vanilla recovery.R
# Full rerun: Rscript --vanilla recovery.R --rerun (needs BoolNet, bnlearn and BiDAG)
methods <- c("BBNI", "lagBDe", "bestfit", "tabu", "hc")
design <- expand.grid(noise = c(0.05, 0.1, 0.2), samples = c(50, 100, 200), genes = c(10, 20), rep = 1:10)
design$id <- seq_len(nrow(design))

make_data <- function(n, m, noise_rate, seed) {
  set.seed(seed)
  network <- matrix(0, n, n)
  node_order <- sample.int(n)
  for (k in 2:n) {
    node <- node_order[k]
    draw <- runif(1)
    if (draw <= 0.1) {
      n_parents <- 0
    } else if (draw <= 0.4 || k == 2) {
      n_parents <- 1
    } else {
      n_parents <- 2
    }
    if (n_parents == 1) {
      rule <- 10 + sample.int(2, 1)
      parent <- node_order[sample.int(k - 1, 1)]
      network[node, parent] <- rule
    }
    if (n_parents == 2) {
      rule <- sample.int(10, 1)
      parents <- node_order[sample.int(k - 1, 2)]
      network[node, parents] <- rule
    }
  }
  noise <- matrix(rbinom(n * m, 1, noise_rate), n, m)
  gene_data <- BBNI::GenerateSample(network, SampleSize = m, num.node = n, para = rep(0.5, n), error = noise)
  list(gene_data = gene_data, network = network)
}

fit_bbni <- function(gene_data) {
  n <- nrow(gene_data)
  prior <- matrix(3, n + 1, 2)
  prior[n + 1, ] <- c(2, 100)
  fit <- BBNI::run_bbni(gene_data, prior_para = prior, num_update = 2000, penalty = 0.1, burn_in = 0.5)
  fit$post_edge_prob
}

# Exact edge probabilities over all sets of at most two parents
fit_lagged_bde <- function(gene_data) {
  n <- nrow(gene_data)
  m <- ncol(gene_data)
  lagged_data <- cbind(t(gene_data[, -m]), t(gene_data[, -1]))
  score_par <- BiDAG::scoreparameters("bde", data = lagged_data, bdepar = list(chi = 1, edgepf = 1))
  score_node <- getFromNamespace("DAGcorescore", "BiDAG")
  edge_prob <- matrix(0, n, n)
  for (node in 1:n) {
    other_nodes <- setdiff(1:n, node)
    pairs <- combn(other_nodes, 2, simplify = FALSE)
    parent_sets <- c(list(integer()), as.list(other_nodes), pairs)
    log_score <- numeric(length(parent_sets))
    for (i in seq_along(parent_sets)) {
      log_score[i] <- score_node(n + node, parent_sets[[i]], 2 * n, score_par)
    }
    weight <- exp(log_score - max(log_score))
    set_prob <- weight / sum(weight)
    for (i in seq_along(parent_sets)) {
      parents <- parent_sets[[i]]
      edge_prob[node, parents] <- edge_prob[node, parents] + set_prob[i]
    }
  }
  edge_prob
}

fit_bestfit <- function(gene_data) {
  n <- nrow(gene_data)
  rownames(gene_data) <- paste0("g", 1:n)
  fit <- BoolNet::reconstructNetwork(as.data.frame(gene_data), method = "bestfit", maxK = 2, returnPBN = TRUE)
  edge_prob <- matrix(0, n, n)
  for (node in 1:n) {
    rules <- fit$interactions[[node]]
    for (rule in rules) {
      parents <- rule$input[rule$input > 0]
      edge_prob[node, parents] <- edge_prob[node, parents] + 1
    }
    edge_prob[node, ] <- edge_prob[node, ] / length(rules)
  }
  edge_prob
}

fit_bnlearn <- function(gene_data, search) {
  n <- nrow(gene_data)
  m <- ncol(gene_data)
  past <- paste0("past", 1:n)
  present <- paste0("present", 1:n)
  lagged_data <- as.data.frame(cbind(t(gene_data[, -m]), t(gene_data[, -1])))
  names(lagged_data) <- c(past, present)
  lagged_data[] <- lapply(lagged_data, factor, levels = 0:1)
  arcs <- expand.grid(from = c(past, present), to = c(past, present), stringsAsFactors = FALSE)
  arcs <- arcs[arcs$from != arcs$to, ]
  is_lagged <- arcs$from %in% past & arcs$to %in% present
  is_same_gene <- match(arcs$from, past) == match(arcs$to, present)
  banned <- arcs[!is_lagged | is_same_gene, ]
  fit <- search(lagged_data, score = "bic", maxp = 2, blacklist = banned)
  found <- bnlearn::arcs(fit)
  child <- match(found[, "to"], present)
  parent <- match(found[, "from"], past)
  edges <- matrix(0, n, n)
  edges[cbind(child, parent)] <- 1
  edges
}

run_case <- function(id) {
  setting <- design[id, ]
  simulated <- make_data(setting$genes, setting$samples, setting$noise, 472000 + id)
  gene_data <- simulated$gene_data
  set.seed(482000 + id)
  fits <- list(
    BBNI = fit_bbni(gene_data),
    lagBDe = fit_lagged_bde(gene_data),
    bestfit = fit_bestfit(gene_data),
    tabu = fit_bnlearn(gene_data, bnlearn::tabu),
    hc = fit_bnlearn(gene_data, bnlearn::hc)
  )
  true_edges <- simulated$network != 0
  scores <- NULL
  for (method in methods) {
    found_edges <- fits[[method]] > 0.5
    diag(found_edges) <- FALSE
    tp <- sum(found_edges & true_edges)
    fp <- sum(found_edges & !true_edges)
    fn <- sum(!found_edges & true_edges)
    scores <- rbind(scores, data.frame(setting, method, tp, fp, fn))
  }
  scores
}

rerun <- function() {
  file <- format(Sys.time(), "recovery-%Y%m%d-%H%M%S.csv")
  for (id in design$id) {
    cat(file, "dataset", id, "of", nrow(design), "\n")
    write.table(run_case(id), file, sep = ",", row.names = FALSE, col.names = id == 1, append = id > 1)
  }
  file
}

summarize <- function(file) {
  scores <- read.csv(file)
  stopifnot(nrow(scores) == nrow(design) * length(methods), all(table(scores$id, scores$method) == 1),
            setequal(scores$method, methods), all(scores$tp + scores$fn > 0))
  scores$method <- factor(scores$method, methods)
  scores$precision <- scores$tp / (scores$tp + scores$fp)
  scores$recall <- scores$tp / (scores$tp + scores$fn)
  scores$f1 <- 2 * scores$tp / (2 * scores$tp + scores$fp + scores$fn)
  cat("Mean precision, recall and F1\n")
  print(aggregate(cbind(precision, recall, f1) ~ method, scores, mean), digits = 4)
  cat("\nMean F1 by setting\n")
  setting_f1 <- tapply(scores$f1, scores[c("genes", "samples", "noise", "method")], mean)
  print(ftable(setting_f1), digits = 3)

  # Resample whole datasets within each setting
  n_boot <- 10000
  set.seed(492001)
  resampled_ids <- NULL
  for (ids in split(design$id, design[c("genes", "samples", "noise")])) {
    draws <- sample(ids, length(ids) * n_boot, replace = TRUE)
    resampled_ids <- rbind(resampled_ids, matrix(draws, ncol = n_boot))
  }
  f1 <- tapply(scores$f1, list(scores$id, scores$method), mean)
  comparison <- NULL
  for (other in methods[-1]) {
    f1_gain <- f1[, "BBNI"] - f1[, other]
    boot_means <- colMeans(matrix(f1_gain[resampled_ids], ncol = n_boot))
    interval <- quantile(boot_means, c(0.025, 0.975))
    row <- data.frame(other, difference = mean(f1_gain), lower = interval[1], upper = interval[2],
                      wins = sum(f1_gain > 0), ties = sum(f1_gain == 0), losses = sum(f1_gain < 0))
    comparison <- rbind(comparison, row)
  }
  cat("\nBBNI minus other method, F1\n")
  print(comparison, digits = 3, row.names = FALSE)
}

args <- commandArgs(TRUE)
if (!length(args)) {
  summarize("recovery.csv")
} else if (identical(args, "--rerun")) {
  summarize(rerun())
} else {
  stop("Use --rerun or no arguments.")
}
