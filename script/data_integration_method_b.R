# From the repository root, Rscript script/data_integration_method_b.R runs all GPs.
# Optional zero-based shard index and shard count split independent fits across jobs.
library(Matrix)
library(flashier)

method_b_pool <- "experiments/external_query/compare/pooled_17"
method_b_input <- file.path(method_b_pool, "rank1_ebmf/inputs")
method_b_dir <- "experiments/data_integration/method_b_200/fits"
method_b_cells <- file.path(method_b_input, "cells.csv.gz")

# Read only the selected columns of the pooled, normalized sparse expression matrix.
read_signature <- function(cols, shape, ptr) {
  counts <- diff(ptr)[cols]
  column_data <- function(file, type, bytes) {
    con <- file(file.path(method_b_input, file), "rb")
    on.exit(close(con))
    unlist(lapply(seq_along(cols), function(i) {
      seek(con, as.double(ptr[cols[i]]) * bytes, origin = "start")
      readBin(con, type, counts[i], endian = "little")
    }), use.names = FALSE)
  }
  new("dgCMatrix", Dim = c(shape[1], length(cols)), p = c(0L, cumsum(counts)),
      i = as.integer(column_data("indices.bin", integer(), 4L)),
      x = as.double(column_data("values.bin", double(), 8L)))
}

# --- doc:method-b-fit ---
fit_method_b <- function(y, f, floor_sd) {
  initial <- pmax(as.numeric(y %*% f) / sum(f^2), 0)
  model <- flash_init(y, S = floor_sd, var_type = 2L)
  model <- flash_factors_init(model, list(matrix(initial, ncol = 1), f),
                              ebnm_fn = c(ebnm_point_exponential, ebnm_point_laplace))
  model <- flash_factors_fix(model, 1L, which_dim = "factors")
  elbo_changes <- numeric()
  record_change <- function(current, previous, k) {
    change <- flash_conv_crit_elbo_diff(current, previous, k)
    elbo_changes <<- c(elbo_changes, change)
    change
  }
  model <- flash_set_conv_crit(model, record_change, tol = 1e-6)
  model <- flash_backfit(model, maxiter = 200L, warmstart = TRUE, extrapolate = TRUE, verbose = 0L)
  loading <- as.numeric(model$L_pm)
  stopifnot(length(loading) == nrow(y), all(is.finite(loading)), all(loading >= 0),
            max(abs(model$F_pm - f)) == 0)
  list(loading = loading, elbo_changes = elbo_changes)
}

# --- doc:method-b-scores ---
method_b_scores <- function(gp, cell_hash, n_cells) {
  fit <- readRDS(file.path(method_b_dir, paste0(gp, ".rds")))
  stopifnot(identical(fit$gp, gp), identical(fit$cell_hash, cell_hash),
            fit$maxiter == 200L, length(fit$genes) > 0L, length(fit$loading) == n_cells)
  fit$loading
}

# --- doc:method-b-run ---
run_method_b <- function(shard = 0L, n_shards = 1L) {
  stopifnot(n_shards >= 1L, shard >= 0L, shard < n_shards)
  reference <- readRDS("../immgenT-projection/inputs/projection_input.rds")
  genes <- read.csv(file.path(method_b_pool, "shared_genes.csv"))$gene
  shape <- scan(file.path(method_b_input, "dims.txt"), integer(), quiet = TRUE)
  ptr <- readBin(file.path(method_b_input, "indptr.bin"), integer(), shape[2] + 1L, endian = "little")
  cell_hash <- unname(tools::md5sum(method_b_cells))
  stopifnot(length(genes) == shape[2], length(ptr) == shape[2] + 1L, tail(ptr, 1) == shape[3],
            !anyDuplicated(genes), all(genes %in% rownames(reference$F)))
  dir.create(method_b_dir, recursive = TRUE, showWarnings = FALSE)
  gps <- colnames(reference$F)
  for (gp in gps[(seq_along(gps) - 1L) %% n_shards == shard]) {
    dest <- file.path(method_b_dir, paste0(gp, ".rds"))
    if (file.exists(dest)) {
      saved <- readRDS(dest)
      stopifnot(identical(saved$gp, gp), identical(saved$cell_hash, cell_hash), saved$maxiter == 200L)
      next
    }
    weights <- reference$F[, gp]
    cols <- which(weights[genes] > 0.1 * max(abs(weights)))
    result <- list(gp = gp, genes = genes[cols], cell_hash = cell_hash, maxiter = 200L)
    if (length(cols)) {
      y <- read_signature(cols, shape, ptr)
      f <- matrix(weights[genes[cols]], ncol = 1)
      set.seed(1)
      timing <- system.time(fit <- fit_method_b(y, f, reference$noise_floor_sd))
      result <- c(result, fit, list(fit_seconds = unname(timing["elapsed"])))
    }
    tmp <- tempfile(tmpdir = method_b_dir)
    saveRDS(result, tmp, compress = FALSE)
    stopifnot(file.rename(tmp, dest))
    message(gp, "  genes=", length(cols), "  sweeps=", length(result$elbo_changes))
  }
}

if (sys.nframe() == 0L) {
  args <- as.integer(commandArgs(trailingOnly = TRUE))
  if (length(args) == 0L) run_method_b() else {
    stopifnot(length(args) == 2L)
    run_method_b(args[1], args[2])
  }
}
