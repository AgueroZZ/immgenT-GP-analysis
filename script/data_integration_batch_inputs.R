# Rebuild the eight aggregate tables and ordered cell loadings from saved fits.
# Run at the repository root with the GEO supplements listed in script/README.md.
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
    # All files in these studies share a common reference gene set within study.
    stopifnot(fit$study %in% c("GSE164978", "GSE186164", "GSE189485", "GSE196338", "GSE202543"))
    input <- if (fit$study == "GSE202543") "inputs" else "inputs_ext_only"
    genes <- readLines(file.path(root, input, fit$study, "genes.txt"))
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

# --- doc:structure ---
# Keep individual-cell plot inputs with the external analysis data.
structure_dir <- "experiments/data_integration/structure"
dir.create(structure_dir, recursive = TRUE, showWarnings = FALSE)
save_structure <- function(gsm, population, a, q, passes_snr) {
  # One pooled mean per GP, with equal weight for each cell.
  pool <- rbind(a, q)
  stopifnot(identical(colnames(pool), gps), length(passes_snr) == ncol(pool),
            !anyNA(passes_snr), sum(passes_snr) >= 10L)
  eligible <- pool[, passes_snr, drop = FALSE]
  top <- order(colMeans(eligible), decreasing = TRUE)[1:10]
  L <- eligible[, top, drop = FALSE]
  stopifnot(min(L) >= 0, all(is.finite(L)), all(rowSums(L) > 0))
  # Ask fastTopics for the default 1D t-SNE order of the full cell pool.
  # Carry the original row indices through the ordering before splitting rows.
  coord <- NULL
  embed <- function(fit, ...) {
    stopifnot(identical(fit$L, L))
    value <- fastTopics:::structure_plot_default_embed_method(fit, ...)
    coord <<- unname(value)
    value
  }
  set.seed(1234)
  bars <- fastTopics::structure_plot(
    L, n = nrow(L), topics = rev(colnames(L)), embed_method = embed,
    ggplot_call = function(dat, colors) dat, verbose = FALSE
  )
  idx <- order(coord)
  stopifnot(length(coord) == nrow(L), all(is.finite(coord)),
            nrow(bars) == length(L), all(bars$prop == c(L[idx, rev(colnames(L))])))
  source <- ifelse(idx <= nrow(a), "atlas", "query")
  key <- switch(population, "CD4 only" = paste0(gsm, "-cd4"),
                "Treg only" = paste0(gsm, "-treg"), gsm)
  if (gsm == "GSM5872770") key <- paste0(gsm, "-", gsub("[^0-9]", "", population))
  write.csv(data.frame(source, L[idx, , drop = FALSE]),
            file.path(structure_dir, paste0(key, ".csv")), row.names = FALSE)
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
iel <- c("I26H6", "I20H5", "I20H4", "I30H6")
mait <- list(liver = c("I88H9", "I88H8", "I56H9", "I3H10", "I8H5"),
             lung = c("I88H11", "I3H6", "I88H10", "I101H12", "I23H2", "I3H5", "I8H4"),
             spleen = c("I88H3", "I88H2", "I19H1", "I19H9", "I11H2", "I40H1",
                        "I75H11", "I7H2", "I85H16", "I85H19", "I90H11"))
tumor <- c("I35H2", "I35H4")
ids <- unique(c(spleen, colon, "I36H2", iel, unlist(mait), tumor))
meta <- meta[meta$IGTHT %in% ids & rownames(meta) %in% rownames(atlas), ]
atlas <- atlas[rownames(meta), ]
colnames(atlas) <- gps
stopifnot(identical(rownames(atlas), rownames(meta)),
          all(meta$condition_detailed[!meta$IGTHT %in% c("I36H2", tumor)] == "baseline"),
          all(meta$condition_detailed[meta$IGTHT == "I36H2"] == "LCMVarm_D7"),
          all(meta$condition_detailed[meta$IGTHT == "I35H2"] == "B16_ACT"),
          all(meta$condition_detailed[meta$IGTHT == "I35H4"] == "B16_ACTaPD1a41BB"),
          all(meta$organ_simplified[meta$IGTHT %in% colon] == "colon LP"),
          all(meta$organ_simplified[meta$IGTHT %in% c(spleen, "I36H2")] == "spleen"))
ref <- data.frame(id = as.character(meta$IGTHT), lineage = as.character(meta$annotation_level1))
h <- study_data("IGT101")
ix <- h$cells$sample_id %in% ids
atlas <- rbind(atlas, h$L[ix, ])
ref <- rbind(ref, data.frame(id = h$cells$sample_id[ix], lineage = h$cells$lineage[ix]))
stopifnot(nrow(atlas) == nrow(ref), !anyDuplicated(rownames(atlas)), setequal(ref$id, ids))

summarize_cells <- function(x) {
  stopifnot(nrow(x) > 0L)
  active <- sweep(x, 2, props$cutoff, ">")
  data.frame(active = colMeans(active), mean = colMeans(x),
             n_active = colSums(active), sd_loading = apply(x, 2, sd))
}
compare <- function(fit, gsm, population, gate, sample_ids, sample_id = NULL, mait_cells = NULL,
                    query_gate = gate, reference_cells = NULL) {
  cells <- fit$cells
  sample <- if (is.null(sample_id)) startsWith(cells$sample_id, paste0("Batch1_", gsm, "_")) else
    cells$sample_id == sample_id
  if (is.null(mait_cells)) {
    query <- if (is.null(query_gate)) sample else sample & cells$lineage %in% query_gate
    reference <- ref$id %in% sample_ids & ref$lineage %in% gate
    if (!is.null(reference_cells)) {
      reference <- reference & rownames(atlas) %in% reference_cells
      stopifnot(setequal(rownames(atlas)[reference], reference_cells))
    }
  } else {
    # External MAIT cells were sorted by MR1 tetramer. Use the atlas TCR call
    # independently of the transcriptomic lineage assigned to each cell.
    stopifnot(is.null(gate), !anyDuplicated(mait_cells))
    query <- sample
    reference <- ref$id %in% sample_ids & rownames(atlas) %in% mait_cells
    stopifnot(sum(reference) == length(mait_cells), setequal(sample_ids, ref$id[reference]))
  }
  qc <- projection_qc(fit, gsm, query)
  save_structure(gsm, population, atlas[reference, , drop = FALSE],
                 fit$L[query, , drop = FALSE], qc$passes_snr)
  q <- summarize_cells(fit$L[query, ])
  a <- summarize_cells(atlas[reference, ])
  observed <- unique(fit$observed[query])
  stopifnot(length(observed) == 1L)
  tab <- data.frame(GSM = gsm, population = population, n_projected = sum(sample),
                    n_query = sum(query), n_atlas = sum(reference), observed_genes = observed,
                    GP = gps, qc,
                    IGT_eta2 = overlap$IGT, IGT_rank = overlap$rank_IGT,
                    cutoff = props$cutoff, active_query = q$active, active_atlas = a$active,
                    mean_query = q$mean, mean_atlas = a$mean)
  # Some MAIT samples contribute a single cell. Report their pooled estimates.
  if (is.null(mait_cells)) {
    for (id in sample_ids) {
      keep <- reference & ref$id == id
      m <- summarize_cells(atlas[keep, ])
      tab[[paste0("n_", id)]] <- sum(keep)
      tab[[paste0("active_", id)]] <- m$active
      tab[[paste0("mean_", id)]] <- m$mean
    }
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
colon_profiles <- function(gsm, sample_id) {
  rbind(
    compare(g, gsm, "CD4 + Treg", c("CD4", "Treg"), colon, sample_id),
    compare(g, gsm, "Treg only", "Treg", colon, sample_id),
    compare(g, gsm, "CD4 only", "CD4", colon, sample_id)
  )
}
save_profiles(rbind(
  colon_profiles("GSM4859308", "batch1_Cd4ColonSpf"),
  colon_profiles("GSM4859313", "batch1_GSM4859313_SPF")
), "GSE160055", "colon")

# --- doc:armstrong-match ---
v <- study_data("GSE164978")
save_profiles(compare(v, "GSM5024050", "CD8", "CD8", "I36H2", "batch1_acute_d07"),
              "GSE164978", "armstrong")

# --- doc:iel-matches ---
gut <- study_data("GSE186164")
iel_gate <- c("CD8aa", "gdT")
stopifnot(sum(ref$id %in% iel & ref$lineage == "CD8aa") == 2760L,
          sum(ref$id %in% iel & ref$lineage == "gdT") == 7116L)
save_profiles(rbind(
  compare(gut, "GSM5639645", "Control IEL 1", iel_gate, iel, "batch1_GSM5639645_Ctrl_IEL_1"),
  compare(gut, "GSM5639648", "Control IEL 2", iel_gate, iel, "batch1_GSM5639648_Ctrl_IEL_2")
), "GSE186164", "iel")

# --- doc:mait-matches ---
geo <- Sys.getenv("IMMGEN_GEO_DIR", "data")
# Read only the IDs and the required annotation fields from the GEO tables.
geo_table <- function(file, fields) {
  path <- file.path(geo, file)
  header <- names(read.csv(path, nrows = 0))
  stopifnot(all(fields %in% header))
  read.csv(path, colClasses = ifelse(header %in% fields, "character", "NULL"))
}
keys <- c("IGTHT", "IGT.cellID")
ann <- geo_table("GSE297097_annotation_table_20260206_IGT1_104_cleaned.csv.gz", keys)
tcr <- geo_table("GSE297097_All.IGTs.Enhanced.Summary.Table.2026-02-12.csv.gz", c(keys, "isMAIT"))
calls <- merge(ann, unique(tcr[tcr$isMAIT %in% "TRUE", keys]), by = keys)
calls <- calls[calls$IGTHT %in% unlist(mait), ]
j <- match(calls$IGT.cellID, rownames(atlas))
stopifnot(!anyNA(j), !anyDuplicated(j), all(ref$id[j] == calls$IGTHT))

m <- study_data("GSE189485")
original <- read.csv(file.path(geo, "GSE189484_mouse.metadata.csv.gz"), row.names = 1)
barcode <- chartr(".", "-", sub("^.*_", "", m$cells$cell))
stopifnot(!anyDuplicated(barcode), all(barcode %in% rownames(original)),
          all(m$cells$sample_id == paste0("shCh01x6_", original[barcode, "orig.tissue"])))
mait_profile <- function(gsm, organ, expected) {
  samples <- mait[[organ]]
  cells <- calls$IGT.cellID[calls$IGTHT %in% samples]
  stopifnot(length(cells) == expected)
  compare(m, gsm, paste(tools::toTitleCase(organ), "MAIT cells"), NULL, samples,
          paste0("shCh01x6_", organ), mait_cells = cells)
}
save_profiles(rbind(
  mait_profile("GSM5702452", "liver", 28L),
  mait_profile("GSM5702451", "lung", 25L),
  mait_profile("GSM5702450", "spleen", 22L)
), "GSE189485", "mait")

# --- doc:injury-matches ---
injury <- study_data("GSE196338")
ids_injury <- which(injury$group == "muscle_colon_Treg")
# Demultiplex the single GEO accession using the original tissue and mouse labels.
file <- "GSM5872770_muscle_colon_Treg_metadata.csv.gz"
original <- read.csv(file.path(Sys.getenv("IMMGEN_GEO_DIR", "data"), file), row.names = 1)
prefix <- "GSE196338_NA.GSM5872770_muscle_colon_Treg_"
barcodes <- substring(injury$cells$cell[ids_injury], nchar(prefix) + 1L)
i <- match(barcodes, chartr("-", ".", rownames(original)))
stopifnot(all(startsWith(injury$cells$cell[ids_injury], prefix)),
          !anyNA(i), !anyDuplicated(i), !anyDuplicated(chartr("-", ".", rownames(original))),
          all(injury$cells$organ[ids_injury] == original$tissue[i]),
          all(injury$cells$sample_id[ids_injury] == paste0("muscle_colon_Treg_", original$sample_ID[i])))
colon_ids <- original$tissue == "Colon_Treg"
mice <- unique(original[colon_ids, c("Batch", "mouse_ID", "sample_ID")])
mice <- mice[order(mice$Batch, mice$mouse_ID), ]
stopifnot(nrow(mice) == 6L, !anyDuplicated(mice$mouse_ID), !anyDuplicated(mice$sample_ID),
          all(table(mice$Batch) == 3L))
colon_mouse <- function(j) {
  id <- mice$sample_ID[j]
  batch <- as.integer(sub("batch", "", mice$Batch[j]))
  mouse <- as.integer(sub(".*_mouse_", "", mice$mouse_ID[j]))
  label <- sprintf("Batch %d · Mouse %d", batch, mouse)
  sample_id <- paste0("muscle_colon_Treg_", id)
  # Use the original Foxp3-GFP sort on the query side and the atlas Treg annotation.
  z <- compare(injury, "GSM5872770", label, "Treg", colon, sample_id, query_gate = NULL)
  stopifnot(all(z$n_query == sum(original$sample_ID[i] == id)), all(z$n_atlas == 1036L))
  data.frame(z, sample_id, mouse_ID = mice$mouse_ID[j], batch = mice$Batch[j],
             n_original = sum(original$sample_ID == id))
}
profiles <- do.call(rbind, lapply(seq_len(nrow(mice)), colon_mouse))
save_profiles(profiles, "GSE196338", "injury")

# --- doc:b16-matches ---
b16 <- study_data("GSE202543")
# Match the Ag_spe annotation by cell ID among CD8 cells with fitted loadings.
annotations <- readRDS("data/igt1_96_withtotalvi20260206_clean_ADTonly.Rds")@meta.data
cd8 <- which(ref$id %in% tumor & ref$lineage == "CD8")
index <- match(rownames(atlas)[cd8], annotations$cellID)
stopifnot(!anyNA(index), !anyDuplicated(index),
          all(annotations$IGTHT[index] == ref$id[cd8]))
pmel <- rownames(atlas)[cd8[annotations$Ag_spe[index] %in% "pmel"]]
stopifnot(!anyDuplicated(pmel), length(pmel) == 667L,
          all(table(ref$id[rownames(atlas) %in% pmel]) == c(610L, 57L)))
b16_profile <- function(gsm, day) {
  sample <- sprintf("scRNAseq_%s_B16_CAR_T_D%d_Tumor", gsm, day)
  compare(b16, gsm, paste("Day", day), "CD8", tumor, sample,
          reference_cells = pmel)
}
save_profiles(rbind(b16_profile("GSM6124210", 7L), b16_profile("GSM6124212", 21L)),
              "GSE202543", "b16")
