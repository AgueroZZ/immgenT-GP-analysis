# Draw the five held-out validation figures from the fitted projection results.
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
moments <- read.csv(file.path(inputs, "reconstruction.csv.gz"))
by_dataset <- split(moments, moments$dataset)
common_genes <- Reduce(intersect, lapply(by_dataset, function(d) d$gene))
training <- subset(moments, dataset == "Training (IGT1-96)" & gene %in% common_genes)
top_genes <- head(training$gene[order(-training$data_var)], 1000)
test_sets <- by_dataset[c("Held-out IGT97-104", "External GSE234317")]
detected_genes <- Reduce(intersect, lapply(test_sets, function(d) d$gene[d$detect >= 0.01]))
sets <- c("Top 1,000 by training variance", "Detected in both test cohorts")
plot_data <- rbind(transform(subset(moments, gene %in% top_genes), set = sets[1]),
                   transform(subset(moments, gene %in% intersect(detected_genes, common_genes)), set = sets[2]))
plot_data$set <- factor(plot_data$set, levels = sets)
plot_data$cohort <- factor(plot_data$dataset,
                           levels = c("Training (IGT1-96)", "Held-out IGT97-104", "External GSE234317"),
                           labels = c("Training", "Held-out", "External"))
plot_data$explained <- with(plot_data, 1 - centred_resid_var / data_var)
medians <- aggregate(explained ~ cohort + set, plot_data, median)
p <- ggplot(plot_data, aes(cohort, pmax(explained, 0.001))) +
  geom_boxplot(aes(fill = cohort), alpha = 0.55, width = 0.38,
               outlier.size = 0.55, outlier.alpha = 0.4) +
  geom_text(data = medians, aes(y = explained, label = sprintf("%.1f%%", 100 * explained)),
            nudge_x = 0.23, hjust = 0, size = 3.0, colour = ink) +
  facet_wrap(~set) + scale_fill_manual(values = cohort_colors) +
  scale_x_discrete(expand = expansion(add = c(0.45, 0.74))) +
  scale_y_log10(breaks = c(0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1),
                labels = c("≤0.1%", "0.3%", "1%", "3%", "10%", "30%", "100%")) +
  labs(x = NULL, y = "Expression variance explained per gene") +
  figure_theme + theme(legend.position = "none")
ggsave(file.path(assets, "explained-variance.pdf"), p, width = 8.5, height = 4.1, device = cairo_pdf)
