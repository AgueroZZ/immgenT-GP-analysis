# Rebuild the four aggregate tables from saved study fits and annotations.
# Run at the repository root. The plotting script uses only the aggregate tables.
root <- "experiments/adaptive_batch_query"
common <- "experiments/data_integration/convergence/fits"
masked <- c(GSE129030 = "experiments/union_projection",
            GSE160055 = "experiments/union_projection",
            GSE239558 = "experiments/integration_union_site")
matched <- "experiments/gsm3691934_mean_loading/convergence"
assets <- "analysis/assets/DataIntegration"
gps <- paste0("GP", seq_len(200))
base <- read.csv(file.path(root, "results_per_batch/fixed_all52_igt_summary.csv"))
stopifnot(nrow(base) == 52L, !anyDuplicated(base$label))
read_cells <- function(folder) read.csv(gzfile(file.path(root, folder, "cells.csv.gz")))
combined <- read_cells("inputs/GSE202543")
held <- combined[combined$cohort == "Held-out", ]
states <- unique(held[c("cluster", "state_group")])
stopifnot(!anyDuplicated(states$cluster))

# --- doc:load-study ---
study_data <- function(study) {
  b <- base[base$study == study, ]
  if (nrow(b) > 1L) {
    folder <- file.path(root, "fits/per_batch_fixed_multi_igt", study)
    cells <- read.csv(gzfile(file.path(folder, "cells_igt.csv.gz")))
    group <- as.character(cells$IGT)
  } else {
    if (study %in% combined$batch) {
      cells <- combined[combined$batch == study, ]
    } else if (study == "GSE141895") {
      cells <- read_cells("inputs/GSE141895")
      cells <- cells[cells$batch == study, ]
    } else {
      cells <- read_cells(file.path("inputs_ext_only", study))
    }
    group <- cells$batch
  }

  # The masked solver groups rows by coverage pattern during backfitting.
  varying <- study %in% names(masked)
  folder <- if (varying) file.path(masked[[study]], "fit", study) else file.path(common, study)
  if (varying) {
    path <- file.path(masked[[study]], "inputs", if (study == "GSE160055") "" else study)
    src <- read.csv(file.path(path, "cells.csv"))
    mask <- read.csv(file.path(path, "coverage.csv"), row.names = 1, check.names = FALSE)
    stopifnot(identical(src$cell, cells$cell), setequal(src$file, names(mask)),
              all(rowSums(mask) > 0), sum(rowSums(mask) == ncol(mask)) == unique(b$n_genes))
    observed <- unname(colSums(mask)[src$file])
    n_genes <- nrow(mask)
  } else {
    n_genes <- unique(b$n_genes)
    observed <- rep(n_genes, nrow(cells))
  }
  sweeps <- integer(2)
  for (stage in c("M1", "M2")) {
    z <- readRDS(file.path(folder, paste0(stage, ".rds")))
    gain <- if (varying) z$trace$gain else z$trace$elbo_diff
    stopifnot(isTRUE(z$converged), length(gain) == nrow(z$trace), length(gain) > 0,
              isTRUE(all.equal(z$tol, as.double(nrow(cells)) * n_genes * sqrt(.Machine$double.eps))),
              tail(gain, 1) >= 0, tail(gain, 1) <= z$tol)
    sweeps[if (stage == "M1") 1L else 2L] <- length(gain)
    if (varying) {
      stopifnot(identical(z$cell_id, cells$cell), identical(z$genes, rownames(mask)),
                identical(sort(z$ord), seq_len(nrow(cells))), z$observed == sum(observed))
    } else {
      stopifnot(identical(rownames(z$L_ref), cells$cell), identical(colnames(z$L_ref), gps),
                z$max_ref_F_err == 0)
    }
  }
  if (varying) {
    inv <- order(z$ord)
    L <- z$state$L[inv, , drop = FALSE]
    colnames(L) <- gps
    u <- matrix(z$state$u[inv], ncol = 1)
    v <- matrix(z$state$v, ncol = 1)
    levels <- study
  } else {
    L <- z$L_ref
    u <- z$L_batch
    v <- z$F_batch
    levels <- z$batch_levels
    stopifnot(identical(colnames(u), paste0("Batch_", levels)), identical(colnames(u), colnames(v)))
  }
  stopifnot(identical(dim(L), c(nrow(cells), length(gps))), !anyDuplicated(cells$cell),
            nrow(v) == n_genes, nrow(u) == nrow(cells), setequal(group, levels),
            setequal(levels, b$igt), !anyNA(observed), all(is.finite(L)), min(L) >= 0)
  list(study = study, cells = cells, group = group, levels = levels, L = L, u = u, v = v,
       file = if (varying) src$file, coverage = if (varying) mask,
       n_genes = n_genes, observed = observed, sweeps = sweeps)
}

# --- doc:batch-summaries ---
summarize_fit <- function(study) {
  b <- base[base$study == study, ]
  fit <- study_data(study)
  cells <- fit$cells
  state <- cells$state_group
  if (all(is.na(state) | state == "")) {
    state <- states$state_group[match(cells$cluster, states$cluster)]
  }
  do.call(rbind, lapply(seq_len(nrow(b)), function(i) {
    k <- match(b$igt[i], fit$levels)
    ix <- which(fit$group == b$igt[i])
    stopifnot(all(fit$u[-ix, k] == 0), length(ix) == b$n_cells[i])
    loading <- fit$u[ix, k] * sqrt(sum(fit$v[, k]^2))
    lineage <- cells$lineage[ix]
    means <- colMeans(fit$L[ix, c("GP26", "GP30", "GP58", "GP68")])
    data.frame(b[i, c("label", "cohort", "study", "igt")],
               n_genes = fit$n_genes, n_cells = length(ix),
               observed_min = min(fit$observed[ix]), observed_max = max(fit$observed[ix]),
               M1_sweeps = fit$sweeps[1], M2_sweeps = fit$sweeps[2],
               batch_mean = mean(loading), batch_active = mean(loading > 0.1 * max(loading)),
               activated = mean(state[ix] %in% "activated"),
               unassigned = mean(is.na(state[ix]) | state[ix] == ""),
               Tz = mean(lineage == "Tz"), CD8 = mean(lineage == "CD8"),
               Treg = mean(lineage == "Treg"), t(means))
  }))
}
batches <- do.call(rbind, lapply(unique(base$study), summarize_fit))
stopifnot(!anyNA(batches), nrow(batches) == 52L, sum(batches$n_cells) == 387389L)
write.csv(batches, file.path(assets, "projection-batches.csv"), row.names = FALSE)

# --- doc:projection-qc ---
# Use the same training population for loading SDs and activity cutoffs.
meta <- readRDS("experiments/external_query/meta/training_cell_meta.rds")
atlas <- readRDS("data/L_pm_filtered.rds")
idx <- match(rownames(atlas), rownames(meta))
stopifnot(identical(colnames(atlas), paste0("K", 1:200)), !anyNA(idx), !anyDuplicated(idx))
train <- which(meta$annotation_level1[idx] != "thymocyte")
stopifnot(length(train) == 634037L)
training_sd <- vapply(seq_along(gps), function(k) sd(atlas[train, k]), numeric(1))
stopifnot(all(is.finite(training_sd) & training_sd > 0))

# The residual sum of squares for each standardized GP after fitting the
# other 199 equals the reciprocal diagonal of the inverse Gram matrix.
model <- readRDS("experiments/projection_diagnosis/inputs/reference.rds")
sd_ref <- model$p$train_sd[rownames(model$F)]
stopifnot(identical(colnames(model$F), gps), nrow(model$F) == 19805L,
          all(is.finite(sd_ref) & sd_ref > 0), !anyDuplicated(rownames(model$F)))
W <- sweep(model$F, 1, sd_ref, "/")
information <- function(w) {
  # For W = QR, invert R'R via the triangular factor.
  decomp <- qr(w)
  stopifnot(decomp$rank == ncol(w), identical(decomp$pivot, seq_len(ncol(w))))
  1 / diag(chol2inv(qr.R(decomp)))
}
full_info <- information(W)
projection_qc <- function(fit, gsm, query) {
  if (!is.null(fit$coverage)) {
    stopifnot(all(fit$file[query] == gsm), gsm %in% names(fit$coverage))
    genes <- rownames(fit$coverage)[fit$coverage[[gsm]] == 1L]
  } else {
    # GSE164978 provides one expression matrix for the entire study.
    stopifnot(fit$study == "GSE164978")
    genes <- readLines(file.path(root, "inputs_ext_only", fit$study, "genes.txt"))
  }
  stopifnot(!anyDuplicated(genes), all(genes %in% rownames(W)),
            all(fit$observed[query] == length(genes)))
  file_info <- information(W[genes, , drop = FALSE])
  score <- file_info / full_info
  stopifnot(all(is.finite(score)), all(score > 0 & score <= 1 + 1e-10))
  # The query SE refers to one cell. Both panels use the same GP subset.
  query_se <- 1 / sqrt(file_info)
  snr <- training_sd / query_se
  data.frame(qc_score = pmin(score, 1), query_se = query_se,
             training_sd = training_sd, snr = snr, passes_snr = snr > 0.05)
}

# --- doc:matching ---
read_gp <- function(file) {
  tab <- read.csv(file.path(matched, file), row.names = "GP")
  stopifnot(setequal(rownames(tab), gps))
  tab[gps, ]
}
overlap <- read_gp("batch_overlap.csv")
props <- read_gp("active_cells.csv")
stopifnot(all(overlap$rank_IGT == rank(-overlap$IGT)), all(props$threshold == 0.1))
spleen <- c("I11H2", "I12H2", "I30H1", "I55H18")
colon <- c("I9H9", "I20H7", "I20H10", "I101H16")
meta <- meta[meta$IGTHT %in% c(spleen, colon[1:3], "I36H2") & rownames(meta) %in% rownames(atlas), ]
atlas <- atlas[rownames(meta), ]
colnames(atlas) <- gps
stopifnot(identical(rownames(atlas), rownames(meta)),
          all(meta$condition_detailed == ifelse(meta$IGTHT == "I36H2", "LCMVarm_D7", "baseline")),
          all(meta$organ_simplified == ifelse(meta$IGTHT %in% colon, "colon LP", "spleen")))
ref <- data.frame(id = as.character(meta$IGTHT), lineage = as.character(meta$annotation_level1))
h <- study_data("IGT101")
ix <- h$cells$sample_id %in% "I101H16"
atlas <- rbind(atlas, h$L[ix, ])
ref <- rbind(ref, data.frame(id = "I101H16", lineage = h$cells$lineage[ix]))
stopifnot(nrow(atlas) == nrow(ref), !anyDuplicated(rownames(atlas)))

summarize_cells <- function(x) {
  stopifnot(nrow(x) > 0L)
  active <- sweep(x, 2, props$cutoff, ">")
  data.frame(active = colMeans(active), mean = colMeans(x),
             n_active = colSums(active), sd_loading = apply(x, 2, sd))
}
compare <- function(fit, gsm, population, gate, mice, sample_id = NULL) {
  cells <- fit$cells
  sample <- if (is.null(sample_id)) startsWith(cells$sample_id, paste0("Batch1_", gsm, "_")) else
    cells$sample_id == sample_id
  query <- sample & cells$lineage %in% gate
  reference <- ref$id %in% mice & ref$lineage %in% gate
  q <- summarize_cells(fit$L[query, ])
  a <- summarize_cells(atlas[reference, ])
  observed <- unique(fit$observed[query])
  stopifnot(length(observed) == 1L)
  tab <- data.frame(GSM = gsm, population = population, n_projected = sum(sample),
                    n_query = sum(query), n_atlas = sum(reference), observed_genes = observed,
                    GP = gps, projection_qc(fit, gsm, query),
                    IGT_eta2 = overlap$IGT, IGT_rank = overlap$rank_IGT,
                    cutoff = props$cutoff, active_query = q$active, active_atlas = a$active,
                    mean_query = q$mean, mean_atlas = a$mean)
  for (mouse in mice) {
    keep <- reference & ref$id == mouse
    m <- summarize_cells(atlas[keep, ])
    tab[[paste0("n_", mouse)]] <- sum(keep)
    tab[[paste0("active_", mouse)]] <- m$active
    tab[[paste0("mean_", mouse)]] <- m$mean
  }
  # Compute pooled sampling errors from counts and sample SDs, including zero loadings.
  tab$n_active_query <- q$n_active
  tab$n_active_atlas <- a$n_active
  tab$sd_loading_query <- q$sd_loading
  tab$sd_loading_atlas <- a$sd_loading
  tab
}
save_profiles <- function(table, study, name) {
  groups <- interaction(table$GSM, table$population, drop = TRUE)
  stopifnot(!anyNA(table), all(table(groups, table$GP) == 1L))
  write.csv(data.frame(study = study, table), file.path(assets, paste0("matched-", name, ".csv")),
            row.names = FALSE)
}

# --- doc:spleen-matches ---
s <- study_data("GSE129030")
ab <- c("CD4", "CD8", "CD8aa", "DN", "DP", "Treg", "Tz")
save_profiles(rbind(
  compare(s, "GSM3691934", "TCRαβ+ T cells", ab, spleen),
  compare(s, "GSM3691937", "CD4 + Treg", c("CD4", "Treg"), spleen),
  compare(s, "GSM3691937", "Treg only", "Treg", spleen),
  compare(s, "GSM3691937", "CD4 only", "CD4", spleen),
  compare(s, "GSM3691938", "CD8 T cells", "CD8", spleen),
  compare(s, "GSM3691935", "DN 1", "DN", spleen),
  compare(s, "GSM4849476", "DN 2", "DN", spleen)
), "GSE129030", "spleen")

# --- doc:colon-matches ---
g <- study_data("GSE160055")
save_profiles(rbind(
  compare(g, "GSM4859308", "CD4 + Treg", c("CD4", "Treg"), colon, "batch1_Cd4ColonSpf"),
  compare(g, "GSM4859313", "CD4 + Treg", c("CD4", "Treg"), colon, "batch1_GSM4859313_SPF")
), "GSE160055", "colon")

# --- doc:armstrong-match ---
v <- study_data("GSE164978")
save_profiles(compare(v, "GSM5024050", "CD8", "CD8", "I36H2", "batch1_acute_d07"),
              "GSE164978", "armstrong")
