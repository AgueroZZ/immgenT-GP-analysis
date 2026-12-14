# Optional rebuild from local M2 fits and matched-spleen summaries. No model fitting.
# Run from the repository root. Only aggregate data are used by the plotting script.
root <- "experiments/adaptive_batch_query"
matched <- "experiments/gsm3691934_mean_loading/convergence"
assets <- "analysis/assets/DataIntegration"
base <- read.csv(file.path(root, "results_per_batch/fixed_all52_igt_summary.csv"))
stopifnot(nrow(base) == 52L, !anyDuplicated(base$label))
read_cells <- function(folder) read.csv(gzfile(file.path(root, folder, "cells.csv.gz")))
combined <- read_cells("inputs/GSE202543")
held <- combined[combined$cohort == "Held-out", ]
states <- unique(held[c("cluster", "state_group")])
stopifnot(!anyDuplicated(states$cluster))

# --- doc:batch-summaries ---
summarize_fit <- function(study) {
  b <- base[base$study == study, ]
  multi <- nrow(b) > 1
  if (multi) {
    folder <- file.path(root, "fits/per_batch_fixed_multi_igt", study)
    cells <- read.csv(gzfile(file.path(folder, "cells_igt.csv.gz")))
    fit <- readRDS(file.path(folder, "m2_withinL_multi_igt_fixed_nowarm_max100.rds"))
    group <- cells$IGT
  } else {
    if (study %in% combined$batch) {
      cells <- combined[combined$batch == study, ]
    } else if (study == "GSE141895") {
      cells <- read_cells("inputs/GSE141895")
      cells <- cells[cells$batch == study, ]
    } else {
      cells <- read_cells(file.path("inputs_ext_only", study))
    }
    fit <- readRDS(file.path(root, "fits/per_batch_fixed", study,
                             "m2_freeL_fixed_nowarm_max100.rds"))
    group <- cells$batch
  }
  # These archived matrices normally have no row names. Use the original input
  # order and verify the resulting summaries against the archived per-batch table.
  expected_mode <- if (multi) "m2_withinL" else "m2_freeL"
  stopifnot(identical(fit$mode, expected_mode),
            is.null(rownames(fit$L_ref)) || identical(rownames(fit$L_ref), cells$cell),
            nrow(fit$F_batch) == b$n_genes,
            identical(colnames(fit$L_batch), paste0("Batch_", fit$batch_levels)),
            identical(colnames(fit$L_batch), colnames(fit$F_batch)),
            nrow(fit$L_ref) == nrow(cells), !anyDuplicated(cells$cell),
            setequal(group, b$igt), setequal(fit$batch_levels, b$igt),
            fit$max_ref_F_err == 0, fit$maxiter == 100)
  state <- cells$state_group
  if (all(is.na(state) | state == "")) {
    state <- states$state_group[match(cells$cluster, states$cluster)]
  }
  do.call(rbind, lapply(seq_len(nrow(b)), function(i) {
    k <- match(b$igt[i], fit$batch_levels)
    ix <- which(group == b$igt[i])
    stopifnot(all(fit$L_batch[-ix, k] == 0))
    # Unit-length gene vector, with the reciprocal rescaling of cell loadings.
    loading <- fit$L_batch[ix, k] * sqrt(sum(fit$F_batch[, k]^2))
    lineage <- cells$lineage[ix]
    means <- colMeans(fit$L_ref[ix, c("GP26", "GP30", "GP58", "GP68")])
    data.frame(b[i, c("label", "cohort", "study", "igt", "n_genes")],
               n_cells = length(ix), sweeps = nrow(fit$trace), converged = fit$converged,
               batch_mean = mean(loading), batch_active = mean(loading > 0.1 * max(loading)),
               activated = mean(state[ix] %in% "activated"),
               unassigned = mean(is.na(state[ix]) | state[ix] == ""),
               Tz = mean(lineage == "Tz"), CD8 = mean(lineage == "CD8"),
               Treg = mean(lineage == "Treg"), t(means))
  }))
}

# --- doc:verify-batches ---
batches <- do.call(rbind, lapply(unique(base$study), summarize_fit))
base <- base[match(batches$label, base$label), ]
keys <- c(n_cells="n_cells", batch_mean="mean_L_unitF",
          GP26="gp26_m2", GP58="gp58_m2", GP68="gp68_m2")
pct <- c(batch_active="emp_gt01_pct", activated="pct_act", unassigned="pct_unm_sg",
         CD8="pct_cd8", Treg="pct_treg")
for (key in names(keys)) stopifnot(max(abs(batches[[key]] - base[[keys[key]]])) < 1e-7)
for (key in names(pct)) stopifnot(max(abs(100 * batches[[key]] - base[[pct[key]]])) < 1e-7)
stopifnot(!anyNA(batches), sum(batches$cohort == "Held-out") == 8L)

write.csv(batches, file.path(assets, "projection-batches.csv"), row.names=FALSE)

# --- doc:matched-input ---
# The matched analysis uses the converged study-wide fit and fixed training cutoffs.
read_gp <- function(file) {
  tab <- read.csv(file.path(matched, file), row.names = "GP")
  stopifnot(setequal(rownames(tab), paste0("GP", 1:200)))
  tab[paste0("GP", 1:200), ]
}
overlap <- read_gp("batch_overlap.csv")
props <- read_gp("active_cells.csv")
check <- read.csv(file.path(matched, "verified.csv"), row.names = "model")
cells <- read_cells("inputs_ext_only/GSE129030")
fit <- readRDS(file.path(matched, "M2.rds"))
stopifnot(all(check[c("M1","M2"), "converged"]), all(props$threshold == 0.1),
          all(check[c("M1","M2"), "sweeps"] == c(1351, 115)),
          all(overlap$rank_IGT == rank(-overlap$IGT)),
          fit$converged, fit$max_ref_F_err == 0, nrow(fit$trace) == 115L,
          nrow(cells) == 26402L, identical(cells$cell, rownames(fit$L_ref)),
          identical(colnames(fit$L_ref), rownames(props)))

mice <- c("I11H2", "I12H2", "I30H1", "I55H18")
meta <- readRDS("experiments/external_query/meta/training_cell_meta.rds")
atlas <- readRDS("data/L_pm_filtered.rds")
meta <- meta[meta$IGTHT %in% mice & rownames(meta) %in% rownames(atlas), ]
atlas <- atlas[rownames(meta), ]
stopifnot(identical(colnames(atlas), paste0("K", 1:200)),
          identical(rownames(atlas), rownames(meta)),
          all(meta$organ == "spleen"), all(meta$condition_detailed == "baseline"))

# Keep the same annotated lineages in each query and in the four pooled references.
gates <- list("TCRαβ+ T cells" = c("CD4", "CD8", "CD8aa", "DN", "DP", "Treg", "Tz"),
              "CD4 + Treg" = c("CD4", "Treg"), "CD8 T cells" = "CD8",
              "DN 1" = "DN", "DN 2" = "DN")
samples <- c("GSM3691934", "GSM3691937", "GSM3691938", "GSM3691935", "GSM4849476")
summarize_cells <- function(x) {
  stopifnot(nrow(x) > 0L)
  data.frame(active = colMeans(sweep(x, 2, props$cutoff, ">")), mean = colMeans(x))
}
pairs <- do.call(rbind, lapply(seq_along(samples), function(i) {
  sample <- startsWith(cells$sample_id, paste0("Batch1_", samples[i], "_"))
  query <- sample & cells$lineage %in% gates[[i]]
  ref <- meta$annotation_level1 %in% gates[[i]]
  q <- summarize_cells(fit$L_ref[query, ])
  a <- summarize_cells(atlas[ref, ])
  tab <- data.frame(GSM = samples[i], population = names(gates)[i], n_projected = sum(sample),
                    n_query = sum(query), n_atlas = sum(ref), GP = rownames(overlap),
                    IGT_eta2 = overlap$IGT, IGT_rank = overlap$rank_IGT, cutoff = props$cutoff,
                    active_query = q$active, active_atlas = a$active,
                    mean_query = q$mean, mean_atlas = a$mean)
  for (mouse in mice) {
    within_mouse <- ref & meta$IGTHT == mouse
    m <- summarize_cells(atlas[within_mouse, ])
    tab[[paste0("n_", mouse)]] <- sum(within_mouse)
    tab[[paste0("active_", mouse)]] <- m$active
    tab[[paste0("mean_", mouse)]] <- m$mean
  }
  tab
}))
stopifnot(nrow(pairs) == 1000L, !anyNA(pairs),
          max(abs(pairs$active_query[pairs$GSM == "GSM3691934"] - props$M2)) < 1e-12)
write.csv(pairs, file.path(assets, "matched-spleen.csv"), row.names=FALSE)
