# From benchmarks/: Rscript --vanilla benchmark.R
# Full rerun: Rscript --vanilla benchmark.R <0.1.1-library> <0.3.0-library>
versions <- c("0.1.1", "0.3.0")
sizes <- c(10, 20, 40)
seeds <- 1:5
updates <- 200

summarize <- function(file) {
  x <- read.csv(file, colClasses = c("character", rep("numeric", 5)))
  stopifnot(identical(names(x), c("version", "genes", "samples", "iterations", "seed", "ms")),
            setequal(x$version, versions), setequal(x$genes, sizes), setequal(x$seed, seeds),
            nrow(x) == 30, all(table(x$version, x$genes, x$seed) == 1),
            all(x$samples == 100), all(x$iterations == updates), all(is.finite(x$ms)), all(x$ms > 0))
  m <- with(x, tapply(ms, list(genes, version), median))
  data.frame(genes = sizes, original_ms = m[, "0.1.1"], current_ms = m[, "0.3.0"],
             speedup = m[, "0.1.1"] / m[, "0.3.0"], row.names = NULL)
}

make_data <- function(n, seed) {
  set.seed(seed)
  net <- matrix(0, n, n)
  ord <- sample.int(n)
  for (k in 2:n) {
    i <- ord[k]
    u <- runif(1)
    np <- if (u <= 0.1) 0 else if (u <= 0.4 || k == 2) 1 else 2
    if (np == 1) net[i, ord[sample.int(k - 1, 1)]] <- 10 + sample.int(2, 1)
    if (np == 2) net[i, ord[sample.int(k - 1, 2)]] <- sample.int(10, 1)
  }
  BBNI::GenerateSample(net, SampleSize = 100, num.node = n, para = rep(0.5, n),
                       error = matrix(rbinom(n * 100, 1, 0.1), n, 100))
}

worker <- function(lib, version, seed, out, nodes) {
  .libPaths(c(lib, .libPaths()))
  suppressMessages(library(BBNI, lib.loc = lib))
  stopifnot(as.character(packageVersion("BBNI")) == version)
  file <- file.path(out, "timings.csv")
  for (n in nodes) {
    x <- readRDS(file.path(out, paste0(n, ".rds")))
    prior <- matrix(3, n + 1, 2)
    prior[n + 1, ] <- c(2, 100)
    set.seed(seed)
    args <- list(GeneData = x, num.node = n, SampleSize = ncol(x), prior_para = prior,
                 num_update = updates, penalty = 0.1)
    if (version == "0.1.1") args$prop.ratio <- 0.1
    sec <- system.time(suppressWarnings(utils::capture.output(do.call(run_bbni, args))))[["elapsed"]]
    row <- data.frame(version, genes = n, samples = ncol(x), iterations = updates, seed, ms = 1000 * sec / updates)
    append <- file.exists(file)
    write.table(row, file, sep = ",", row.names = FALSE, col.names = !append, append = append)
  }
}

rerun <- function(libs) {
  for (j in 1:2) stopifnot(as.character(packageVersion("BBNI", lib.loc = libs[j])) == versions[j])
  suppressMessages(library(BBNI, lib.loc = libs[2]))
  out <- format(Sys.time(), "run-%Y%m%d-%H%M%S")
  stopifnot(dir.create(out))
  data_seeds <- c(5131, 5140, 5149)
  for (i in seq_along(sizes)) {
    x <- make_data(sizes[i], data_seeds[i])
    saveRDS(x, file.path(out, paste0(sizes[i], ".rds")))
  }
  # 40 was measured separately to match the original benchmark (v0.2.2)
  for (nodes in list(c(10, 20), 40)) {
    for (seed in seeds) {
      for (j in if (seed %% 2 == 1) 1:2 else 2:1) {
        cat(out, versions[j], "seed", seed, "genes", nodes, "\n")
        args <- c("--vanilla", "benchmark.R", "--worker", shQuote(libs[j]), versions[j], seed, out, nodes)
        stopifnot(system2(file.path(R.home("bin"), "Rscript"), args) == 0)
      }
    }
  }
  result <- summarize(file.path(out, "timings.csv"))
  write.csv(result, file.path(out, "summary.csv"), row.names = FALSE)
  print(result)
}

args <- commandArgs(TRUE)
if (!length(args)) {
  print(summarize("timings.csv"))
} else if (args[1] == "--worker") {
  worker(args[2], args[3], as.integer(args[4]), args[5], as.numeric(args[-(1:5)]))
} else if (length(args) == 2) {
  rerun(normalizePath(args, mustWork = TRUE))
} else stop("Supply both BBNI library directories or neither.")
