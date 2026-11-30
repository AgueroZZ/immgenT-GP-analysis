# Draw the held-out validation and external integration figures from the fitted projection results.
# Prepare the inputs from the repository root with:
#   python3 script/data_integration.py --refresh-data
library(ggplot2)
library(ggrepel)

inputs <- "experiments/data_integration/site_inputs"
assets <- "analysis/assets/DataIntegration"
ink <- "#243844"
teal <- "#17756F"
cohort_colors <- c(Training = "#8C9CA8", `Held-out` = teal, External = "#B36F36")
figure_theme <- theme_classic(base_size = 12) +
  theme(axis.title = element_text(colour = ink),
        axis.text = element_text(colour = ink),
        axis.line = element_line(colour = "#87969B", linewidth = 0.35),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", colour = ink),
        plot.margin = margin(8, 12, 8, 8))

# --- doc:residual-ratio ---
# centred_resid_var is the sample variance across cells of Y[, j] - (L %*% t(F))[, j].
moments <- read.csv(file.path(inputs, "reconstruction.csv.gz"))
heldout <- subset(moments, dataset == "Held-out IGT97-104")
training <- subset(moments, dataset == "Training (IGT1-96)")
heldout$heldout_ratio <- with(heldout, ifelse(data_var > 0, centred_resid_var / data_var, NA_real_))
training$training_ratio <- with(training, ifelse(data_var > 0, centred_resid_var / data_var, NA_real_))
stopifnot(!anyDuplicated(training$gene), !anyDuplicated(heldout$gene))
heldout$training_ratio <- training$training_ratio[match(heldout$gene, training$gene)]
detected <- subset(heldout, detect >= 0.01)
top <- head(heldout[order(-heldout$data_var, heldout$gene), ], 1000)
gene_sets <- rbind(transform(detected, set = "Detected in ≥1% of held-out cells"),
                   transform(top, set = "Highest held-out expression variance"))
stopifnot(all(is.finite(gene_sets$training_ratio)), all(is.finite(gene_sets$heldout_ratio)))
ratios <- rbind(transform(gene_sets, fit = "Training", ratio = training_ratio),
                transform(gene_sets, fit = "Held-out", ratio = heldout_ratio))
ratios$fit <- factor(ratios$fit, levels = c("Training", "Held-out"))
medians <- aggregate(ratio ~ set + fit, ratios, median)

p <- ggplot(ratios, aes(fit, ratio)) +
  geom_hline(yintercept = 1, colour = "#77868B", linetype = 2, linewidth = 0.45) +
  geom_boxplot(aes(fill = fit), width = 0.38, colour = ink, alpha = 0.55,
               outlier.size = 0.6, outlier.alpha = 0.4) +
  geom_text(data = medians, aes(label = sprintf("%.3f", ratio)), nudge_x = 0.23,
            hjust = 0, size = 3.5, colour = ink) +
  facet_wrap(~set) + scale_fill_manual(values = cohort_colors) +
  scale_x_discrete(expand = expansion(add = c(0.45, 0.7))) +
  scale_y_continuous(breaks = seq(0, 1.2, 0.2)) +
  labs(x = NULL, y = expression(Var(Y - hat(Y)) / Var(Y))) +
  figure_theme + theme(legend.position = "none")
ggsave(file.path(assets, "residual-ratio.pdf"), p, width = 8.1, height = 4.1, device = cairo_pdf)

# --- doc:marker-variance ---
markers <- c("Cd3e", "Cd3d", "Cd3g", "Cd2", "Cd5", "Cd28", "Thy1", "Cd4", "Cd8a", "Cd8b1",
             "Il2ra", "Ctla4", "Izumo1r", "Sell", "Ccr7", "Il7r", "Cd44", "Cd69", "Klrg1",
             "Pdcd1", "Icos", "Cxcr5", "Klrb1c", "Gzma", "Gzmb", "Gzmk", "Ifng", "Il17a", "Il4", "Nkg7")
tfs <- c("Tcf7", "Lef1", "Bcl11b", "Gata3", "Tbx21", "Eomes", "Rorc", "Foxp3", "Bcl6", "Zbtb16",
         "Zbtb7b", "Runx3", "Id2", "Id3", "Prdm1", "Tox", "Ikzf2", "Batf", "Irf4", "Maf",
         "Sox13", "Klf2", "Satb1", "Ets1")
selected <- subset(detected, gene %in% c(markers, tfs))
selected$group <- ifelse(selected$gene %in% markers, "T-cell markers", "Transcription factors")
paired <- rbind(transform(selected, fit = "Training", ratio = training_ratio),
                transform(selected, fit = "Held-out", ratio = heldout_ratio))
paired$fit <- factor(paired$fit, levels = c("Training", "Held-out"))
p <- ggplot(paired, aes(fit, ratio)) +
  geom_hline(yintercept = 1, colour = "#77868B", linetype = 2, linewidth = 0.45) +
  geom_boxplot(aes(fill = fit), width = 0.32, alpha = 0.4, outlier.shape = NA) +
  geom_line(aes(group = gene), colour = "#929EA3", linewidth = 0.32) +
  geom_point(aes(colour = fit), size = 1.5) +
  geom_text_repel(data = subset(paired, fit == "Held-out"), aes(label = gene),
                  direction = "y", nudge_x = 0.30, hjust = 0, min.segment.length = 0,
                  max.overlaps = Inf, max.time = Inf, seed = 1, size = 2.7,
                  box.padding = 0.09, segment.size = 0.2, colour = ink) +
  facet_wrap(~group) + scale_x_discrete(expand = expansion(add = c(0.4, 0.9))) +
  scale_fill_manual(values = cohort_colors) + scale_colour_manual(values = cohort_colors) +
  labs(x = NULL, y = expression(Var(Y - hat(Y)) / Var(Y))) +
  figure_theme + theme(legend.position = "none")
ggsave(file.path(assets, "marker-variance.pdf"), p, width = 8.4, height = 6.0, device = cairo_pdf)

# --- doc:lineage-loadings ---
programs <- read.csv(file.path(inputs, "lineage_gp_selection.csv"))
train <- readRDS("data/L_pm_filtered.rds")
colnames(train) <- sub("^K", "GP", colnames(train))
train <- train[, programs$gp, drop = FALSE]
meta <- readRDS("experiments/external_query/meta/training_cell_meta.rds")
lineage <- meta[rownames(train), "annotation_level1"]
stopifnot(!anyNA(lineage), is.factor(lineage))
# Repeat the sampling from manuscript Figure 3B.
set.seed(1234)
common <- which(lineage %in% c("CD4", "CD8"))
pool <- sort(c(sample(common, 100000), which(!lineage %in% c("CD4", "CD8", "thymocyte", "DP"))))
sampled <- pool[sample.int(length(pool), 10000)]
topics <- colnames(train)[order(colMeans(train[pool, , drop = FALSE]))]
colors <- setNames(programs$color, programs$gp)[topics]
lineages <- c("CD8", "CD4", "Treg", "gdT", "CD8aa", "Tz", "DN")

# Recover the fixed training display order from the manuscript PDF. A new t-SNE
# run can reorder cells even with the same seed on a different software build.
sample_file <- tempfile(fileext = ".csv")
write.csv(data.frame(lineage = lineage[sampled], train[sampled, , drop = FALSE]),
          sample_file, row.names = FALSE)
order_output <- system2("python3", c("script/figure3b_bar_order.py", shQuote(sample_file)), stdout = TRUE)
unlink(sample_file)
stopifnot(is.null(attr(order_output, "status")))
bar_order <- as.integer(order_output)
stopifnot(identical(sort(bar_order), seq_along(sampled)))
ref_values <- train[sampled[bar_order], topics, drop = FALSE]
ref_lineage <- factor(lineage[sampled[bar_order]], levels = lineages)
ref_x <- seq_along(ref_lineage) + 40 * (as.integer(ref_lineage) - 1)
ticks <- as.numeric(tapply(ref_x, ref_lineage, mean))

held <- read.csv("experiments/data_integration/data/lineage_gp_loadings.csv")
held <- subset(held, level1 %in% lineages)
# Sort each held-out lineage by its closest training profile on the six raw loadings.
# Give its bars the same total width as the corresponding training block.
held_blocks <- lapply(lineages, function(group) {
  ix <- which(ref_lineage == group)
  values <- as.matrix(held[held$level1 == group, topics, drop = FALSE])
  nearest <- RANN::nn2(ref_values[ix, , drop = FALSE], values, k = 1)
  values <- values[order(nearest$nn.idx[, 1], nearest$nn.dists[, 1]), , drop = FALSE]
  width <- length(ix) / nrow(values)
  x <- min(ref_x[ix]) - 0.5 + (seq_len(nrow(values)) - 0.5) * width
  list(values = values, x = x, width = width)
})

# Stack the six raw loadings in the manuscript legend order, on one common y-axis.
rectangles <- function(values, x, width, cohort) {
  bottom <- numeric(nrow(values))
  layers <- vector("list", length(topics))
  for (i in rev(seq_along(topics))) {
    top <- bottom + values[, topics[i]]
    layers[[i]] <- data.frame(xmin = x - width / 2, xmax = x + width / 2,
                              ymin = bottom, ymax = top, topic = topics[i], cohort = cohort)
    bottom <- top
  }
  do.call(rbind, layers)
}
panels <- rbind(rectangles(ref_values, ref_x, 1, "Training"),
                do.call(rbind, lapply(held_blocks, function(b)
                  rectangles(b$values, b$x, b$width, "Held-out"))))
panels$cohort <- factor(panels$cohort, levels = c("Training", "Held-out"))
# Use the training detail range in both rows and flag bars that extend beyond it.
display_max <- 1.5
overflow <- subset(panels, topic == topics[1] & ymax > display_max)
p <- ggplot(panels, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = topic)) +
  ggrastr::rasterise(geom_rect(colour = NA), dpi = 320) +
  geom_point(data = overflow, aes(x = (xmin + xmax) / 2, y = display_max),
             inherit.aes = FALSE, shape = 17, size = 1.4, colour = ink) +
  coord_cartesian(ylim = c(0, display_max + 0.035)) +
  facet_grid(cohort ~ ., switch = "y") +
  scale_fill_manual(values = colors, breaks = topics) +
  scale_x_continuous(breaks = ticks, labels = lineages, expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(0, display_max, 0.5), expand = c(0, 0)) +
  labs(x = NULL, y = "GP loading", fill = NULL) + figure_theme +
  theme(legend.position = "bottom", strip.placement = "outside",
        panel.spacing.y = grid::unit(0.35, "cm")) +
  guides(fill = guide_legend(nrow = 1))
ggsave(file.path(assets, "lineage-loadings.pdf"), p, width = 9, height = 6, device = cairo_pdf)

# --- doc:cluster-auc ---
aucs <- read.csv(file.path(inputs, "heldout-auc.csv"))
clusters <- subset(aucs, dimension == "cluster" & training_max_auc >= 0.8)
clusters$zero <- clusters$test_nonzero_fraction == 0
p <- ggplot(clusters, aes(training_max_auc, test_auc_same_category)) +
  geom_abline(slope = 1, intercept = 0, colour = "#77868B", linetype = 2) +
  geom_hline(yintercept = 0.8, colour = "#A7B1B5", linetype = 3) +
  geom_point(data = subset(clusters, !zero), colour = teal, size = 2) +
  geom_point(data = subset(clusters, zero), colour = ink, shape = 4, size = 2.4) +
  geom_text_repel(aes(label = paste(gp, training_category)), size = 2.65, colour = ink,
                  seed = 1, max.overlaps = Inf, max.time = Inf, max.iter = 30000,
                  min.segment.length = 0, segment.size = 0.2, segment.colour = "#99A7A9",
                  box.padding = 0.24, point.padding = 0.12) +
  scale_x_continuous(breaks = seq(0.8, 1, 0.05), limits = c(0.79, 1.01)) +
  scale_y_continuous(breaks = seq(0.5, 1, 0.1), limits = c(0.47, 1.035)) +
  labs(x = "Training AUC", y = "Held-out AUC for the same cluster") + figure_theme
ggsave(file.path(assets, "cluster-auc.pdf"), p, width = 8.5, height = 6.8, device = cairo_pdf)

# --- doc:explained-variance ---
library(Matrix)
library(ggplot2)
root <- "experiments/external_query/compare/pooled_17"
inp <- file.path(root, "rank1_ebmf/inputs")
genes <- read.csv(file.path(root, "shared_genes.csv"))$gene
cells <- read.csv(file.path(inp, "cells.csv.gz"))
dims <- scan(file.path(inp, "dims.txt"), quiet=TRUE)
Y <- new("dgCMatrix", Dim=as.integer(dims[1:2]),
         p=readBin(file.path(inp, "indptr.bin"), integer(), dims[2]+1, endian="little"),
         i=readBin(file.path(inp, "indices.bin"), integer(), dims[3], endian="little"),
         x=readBin(file.path(inp, "values.bin"), double(), dims[3], endian="little"))
fit <- readRDS(file.path(root, "joint_ebmf_from_single_nnls/joint_all.rds"))
L <- fit$L
F <- readRDS("../immgenT-projection/inputs/projection_input.rds")$F[genes,,drop=FALSE]
stopifnot(nrow(Y)==nrow(cells), nrow(L)==nrow(Y), identical(colnames(L),colnames(F)), ncol(Y)==length(genes), nrow(fit$trace)==3)
groups <- split(seq_len(nrow(L)),cells$dataset)
coverage <- read.csv(file.path(root, "study_coverage.csv"))
stopifnot(length(groups)==17,all(lengths(groups)[coverage$study]==coverage$evaluated_cells))
gene_blocks <- split(seq_along(genes), ceiling(seq_along(genes) / 96))
study_moments <- lapply(names(groups), function(study) {
  study_rows <- groups[[study]]
  expression <- Y[study_rows, , drop = FALSE]
  loadings <- L[study_rows, , drop = FALSE]
  blocks <- lapply(gene_blocks, function(j) {
    observed <- as.matrix(expression[, j, drop = FALSE])
    residual <- observed - tcrossprod(loadings, F[j, , drop = FALSE])
    data.frame(dataset = study, gene = genes[j], detect = colMeans(observed > 0),
               data_var = matrixStats::colVars(observed),
               centred_resid_var = matrixStats::colVars(residual))
  })
  message(study, " ", length(study_rows))
  do.call(rbind, blocks)
})

ref <- read.csv("experiments/data_integration/site_inputs/reconstruction.csv.gz")
ref <- subset(ref,gene %in% genes & dataset %in% c("Training (IGT1-96)","Held-out IGT97-104"))
ref$dataset <- sub("Training \\(IGT1-96\\)","Training",ref$dataset)
ref$dataset <- sub("Held-out IGT97-104","Held-out",ref$dataset)
cohorts <- rbind(ref,do.call(rbind,study_moments)[names(ref)])
cohorts$explained <- with(cohorts,ifelse(data_var>0,1-centred_resid_var/data_var,NA_real_))
train <- subset(cohorts,dataset=="Training")
top <- head(train$gene[order(-train$data_var,train$gene)],1000)
tests <- subset(cohorts,dataset!="Training" & detect>=0.01)
common <- Reduce(intersect,split(tests$gene,tests$dataset))
z <- rbind(transform(subset(cohorts,gene %in% top),set="Top 1,000 by training variance"),
           transform(subset(cohorts,gene %in% common),set=sprintf("Detected in every test cohort (%s genes)",format(length(common),big.mark=","))))
z$set <- factor(z$set,levels=unique(z$set))
z$dataset <- factor(z$dataset,levels=rev(c("Training","Held-out",names(groups))))
z$type <- ifelse(z$dataset %in% c("Training","Held-out"),as.character(z$dataset),"External")
p <- ggplot(z,aes(pmax(0.001,explained),dataset,fill=type))+
     geom_boxplot(width=.58,linewidth=.28,outlier.size=.35,outlier.alpha=.3,na.rm=TRUE)+
     scale_x_log10(breaks=c(.001,.01,.1,1),labels=c("≤0.1%","1%","10%","100%"))+
     scale_fill_manual(values=c(Training="#8C9CA8","Held-out"="#17756F",External="#C1DAD7"))+
     facet_wrap(~set,nrow=1)+labs(x="Gene expression variance explained (within each cohort)",y=NULL,
       title="Reconstruction across 17 external T-cell studies",
       subtitle="External cells share a 200-GP fit on 8,737 genes (3 EBMF sweeps). Each row is evaluated separately.")+
     theme_minimal(base_size=11)+theme(legend.position="none",panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),strip.text=element_text(face="bold"))
ggsave(file.path(assets, "explained-variance.pdf"), p, width = 10, height = 7.3, bg = "white", device = cairo_pdf)

# --- doc:external-joint-scores ---
# Use the external fit and cell order from Figure 6.
meta_file <- "experiments/external_query/meta/trbi_17studies_metadata.csv.gz"
labels <- data.table::fread(cmd = paste("gzip -dc", meta_file),
                           select = c("cell", "dataset", "level1_final"))
ix <- match(cells$cell, labels$cell)
stopifnot(!anyDuplicated(labels$cell), !anyDuplicated(cells$cell), !anyNA(ix),
          identical(cells$dataset, labels$dataset[ix]), nrow(fit$trace) == 3L,
          nrow(fit$L) == nrow(cells), nrow(cells) == 317809L)
cells$lineage <- labels$level1_final[ix]
cells$lineage[cells$lineage == "nonconv"] <- "Tz"
stopifnot(!anyNA(cells$lineage), !anyNA(cells$cluster))
training_dir <- "experiments/auc_transfer/data"
counts <- read.csv(file.path(training_dir, "training_category_counts.csv"))

joint_auc <- function(dimension, min_training) {
  training <- read.csv(file.path(training_dir, paste0("training_auc_", dimension, "_up.csv")),
                       row.names = 1)
  query_label <- cells[[dimension]]
  query_counts <- table(query_label)
  eligible <- intersect(counts$category[counts$dimension == dimension & counts$Freq >= min_training],
                        names(query_counts)[query_counts >= 20])
  training <- as.matrix(training[rownames(training) %in% eligible, , drop = FALSE])
  best <- apply(training, 2, which.max)
  pairs <- data.frame(gp = colnames(training), target = rownames(training)[best],
                      training_auc = training[cbind(best, seq_along(best))])
  pairs <- subset(pairs, training_auc >= 0.8)
  pairs$external_auc <- NA_real_
  pairs$all_zero <- FALSE
  for (j in seq_len(nrow(pairs))) {
    x <- fit$L[, pairs$gp[j]]
    target <- query_label == pairs$target[j]
    n <- as.double(sum(target))
    pairs$external_auc[j] <- (sum(rank(x)[target]) - n * (n + 1) / 2) / (n * (length(x) - n))
    pairs$all_zero[j] <- all(x == 0)
  }
  pairs
}

# --- doc:external-auc-panel ---
external_auc_plot <- function(data, metric, x_label, y_label) {
  ggplot(data, aes(training_auc, .data[[metric]])) +
    geom_abline(slope = 1, intercept = 0, colour = "#77868B", linetype = 2) +
    geom_hline(yintercept = 0.5, colour = "#A7B1B5", linetype = 3) +
    geom_point(data = subset(data, !all_zero), colour = teal, size = 2) +
    geom_point(data = subset(data, all_zero), colour = ink, shape = 4, size = 2.4) +
    geom_text_repel(aes(label = label), colour = ink, size = 3.3, seed = 1,
                    max.overlaps = Inf, max.time = Inf, max.iter = 30000,
                    box.padding = 0.3, point.padding = 0.22, min.segment.length = 0,
                    segment.size = 0.25, segment.colour = "#889A9F") +
    scale_x_continuous(breaks = seq(0.8, 1, 0.05), limits = c(0.79, 1.01)) +
    scale_y_continuous(breaks = seq(0.3, 1, 0.1), limits = c(0.29, 1.025)) +
    labs(x = x_label, y = y_label) + figure_theme
}

# --- doc:external-joint-lineage ---
lineages <- joint_auc("lineage", 1000)
lineages$label <- paste(lineages$gp, lineages$target)
p <- external_auc_plot(lineages, "external_auc", "Training lineage AUC", "Pooled external lineage AUC")
ggsave(file.path(assets, "external-joint-lineage.pdf"), p, width = 7, height = 4.8, device = cairo_pdf)

# --- doc:external-joint-cluster ---
clusters <- joint_auc("cluster", 100)
clusters$label <- paste(clusters$gp, clusters$target)
p <- external_auc_plot(clusters, "external_auc", "Training cluster AUC", "Pooled external cluster AUC")
ggsave(file.path(assets, "external-joint-cluster.pdf"), p, width = 10, height = 8, device = cairo_pdf)

# --- doc:external-single-data ---
external <- read.csv(file.path(inputs, "external-auc.csv"))
matched <- match(clusters$gp, external$gp)
stopifnot(nrow(external) == 65L, !anyDuplicated(external$gp), setequal(clusters$gp, external$gp),
          all(clusters$target == external$cluster[matched]),
          max(abs(clusters$training_auc - external$training_auc[matched])) < 1e-10)
external$all_zero <- as.logical(external$all_zero)
external$label <- paste(external$gp, external$cluster)

# --- doc:external-single-lineage ---
library(flashier)
reference <- readRDS("../immgenT-projection/inputs/projection_input.rds")
single_lineages <- lineages
for (j in seq_len(nrow(single_lineages))) {
  gp <- single_lineages$gp[j]
  weights <- reference$F[, gp]
  shared <- weights[genes]
  keep <- shared > 0.1 * max(abs(weights))
  f <- matrix(shared[keep], ncol = 1)
  y <- Y[, keep, drop = FALSE]
  initial <- pmax(as.numeric(y %*% f) / sum(f^2), 0)
  model <- flash_init(y, S = reference$noise_floor_sd, var_type = 2L)
  model <- flash_factors_init(model, list(matrix(initial, ncol = 1), f),
                              ebnm_fn = c(ebnm_point_exponential, ebnm_point_laplace))
  model <- flash_factors_fix(model, 1L, which_dim = "factors")
  model <- flash_set_conv_crit(model, flash_conv_crit_elbo_diff, tol = 1e-6)
  model <- flash_backfit(model, maxiter = 3L, warmstart = TRUE, extrapolate = TRUE, verbose = 0L)
  scores <- as.numeric(model$L_pm)
  ranks <- rank(scores, ties.method = "average")
  target_auc <- function(member) {
    n <- as.double(sum(member))
    (sum(ranks[member]) - n * (n + 1) / 2) / (n * (length(member) - n))
  }
  # Check the refit against the saved Method B cluster AUC on these same cells.
  check <- external[external$gp == gp, ]
  stopifnot(nrow(check) == 1L, length(scores) == nrow(cells), all(is.finite(scores)),
            max(abs(model$F_pm - f)) == 0,
            abs(target_auc(cells$cluster == check$cluster) - check$external_auc) < 1e-7)
  single_lineages$all_zero[j] <- all(scores == 0)
  single_lineages$external_auc[j] <- target_auc(cells$lineage == single_lineages$target[j])
}
p <- external_auc_plot(single_lineages, "external_auc", "Training lineage AUC", "Pooled external lineage AUC")
ggsave(file.path(assets, "external-single-lineage.pdf"), p, width = 7, height = 4.8, device = cairo_pdf)

# --- doc:external-pooled ---
pooled <- external_auc_plot(external, "external_auc", "Training cluster AUC", "Pooled external cluster AUC")
ggsave(file.path(assets, "external-auc.pdf"), pooled, width = 10, height = 8, device = cairo_pdf)
