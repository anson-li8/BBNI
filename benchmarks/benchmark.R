# From benchmarks/: Rscript --vanilla benchmark.R
# Full rerun: Rscript --vanilla benchmark.R <0.1.1-library> <0.3.0-library>
versions <- c("0.1.1", "0.3.0")
sizes <- c(10, 20, 40)
seeds <- 1:5
updates <- 200

summarize <- function(file) {
  timings <- read.csv(file, colClasses = c("character", rep("numeric", 5)))
  stopifnot(identical(names(timings), c("version", "genes", "samples", "iterations", "seed", "ms")),
            setequal(timings$version, versions), setequal(timings$genes, sizes), setequal(timings$seed, seeds),
            nrow(timings) == 30, all(table(timings$version, timings$genes, timings$seed) == 1),
            all(timings$samples == 100), all(timings$iterations == updates),
            all(is.finite(timings$ms)), all(timings$ms > 0))
  medians <- tapply(timings$ms, list(timings$genes, timings$version), median)
  original_ms <- medians[, "0.1.1"]
  current_ms <- medians[, "0.3.0"]
  data.frame(genes = sizes, original_ms, current_ms, speedup = original_ms / current_ms, row.names = NULL)
}

make_data <- function(n, seed) {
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
  noise <- matrix(rbinom(n * 100, 1, 0.1), n, 100)
  BBNI::GenerateSample(network, SampleSize = 100, num.node = n, para = rep(0.5, n), error = noise)
}

worker <- function(lib, version, seed, out_dir, nodes) {
  .libPaths(c(lib, .libPaths()))
  suppressMessages(library(BBNI, lib.loc = lib))
  stopifnot(as.character(packageVersion("BBNI")) == version)
  file <- file.path(out_dir, "timings.csv")
  for (n in nodes) {
    gene_data <- readRDS(file.path(out_dir, paste0(n, ".rds")))
    prior <- matrix(3, n + 1, 2)
    prior[n + 1, ] <- c(2, 100)
    args <- list(GeneData = gene_data, num.node = n, SampleSize = ncol(gene_data), prior_para = prior,
                 num_update = updates, penalty = 0.1)
    if (version == "0.1.1") {
      args$prop.ratio <- 0.1
    }
    set.seed(seed)
    timing <- system.time(suppressWarnings(utils::capture.output(do.call(run_bbni, args))))
    ms <- 1000 * timing[["elapsed"]] / updates
    row <- data.frame(version, genes = n, samples = ncol(gene_data), iterations = updates, seed, ms)
    is_new <- !file.exists(file)
    write.table(row, file, sep = ",", row.names = FALSE, col.names = is_new, append = !is_new)
  }
}

rerun <- function(libs) {
  for (i in 1:2) {
    stopifnot(as.character(packageVersion("BBNI", lib.loc = libs[i])) == versions[i])
  }
  suppressMessages(library(BBNI, lib.loc = libs[2]))
  out_dir <- format(Sys.time(), "run-%Y%m%d-%H%M%S")
  stopifnot(dir.create(out_dir))
  data_seeds <- c(5131, 5140, 5149)
  for (i in seq_along(sizes)) {
    gene_data <- make_data(sizes[i], data_seeds[i])
    saveRDS(gene_data, file.path(out_dir, paste0(sizes[i], ".rds")))
  }
  # 40 was measured separately to match the original benchmark (v0.2.2)
  for (nodes in list(c(10, 20), 40)) {
    for (seed in seeds) {
      version_order <- if (seed %% 2 == 1) c(1, 2) else c(2, 1)
      for (i in version_order) {
        cat(out_dir, versions[i], "seed", seed, "genes", nodes, "\n")
        args <- c("--vanilla", "benchmark.R", "--worker", shQuote(libs[i]), versions[i], seed, out_dir, nodes)
        stopifnot(system2(file.path(R.home("bin"), "Rscript"), args) == 0)
      }
    }
  }
  result <- summarize(file.path(out_dir, "timings.csv"))
  write.csv(result, file.path(out_dir, "summary.csv"), row.names = FALSE)
  print(result)
}

args <- commandArgs(TRUE)
if (!length(args)) {
  print(summarize("timings.csv"))
} else if (args[1] == "--worker") {
  worker(args[2], args[3], as.integer(args[4]), args[5], as.numeric(args[-(1:5)]))
} else if (length(args) == 2) {
  rerun(normalizePath(args, mustWork = TRUE))
} else {
  stop("Supply both BBNI library directories or neither.")
}
