# Regulatory analysis. Run from the repository root with the internal SRX and
# TRRUST enrichment tables under experiments/R4_tf_enrichment/results/.
# Rscript script/regulatory_analysis.R
# --- doc:setup ---
library(data.table)
library(ggplot2)
library(patchwork)

results <- "experiments/R4_tf_enrichment/results"
assets <- Sys.getenv("REGULATORY_ASSET_DIR", "analysis/assets")
for (folder in c("ChipSeq", "TRRUST")) {
  dir.create(file.path(assets, folder), recursive = TRUE, showWarnings = FALSE)
}

CLAMP <- 4
HIGHLIGHT_GPS <- c(56, 36, 13, 35, 171, 68)
HIGHLIGHT_TFS <- c("Foxp3", "Gata3", "Stat3", "Stat5a", "Stat5b")
HIGHLIGHT_COLOUR <- "#2a78d6"
TF_OUTLINE <- "#00766c"
EDGE_GREY <- "#8d8c88"

# --- doc:chip-data ---
# Each row is one ChIP experiment tested against one GP signature.
# q_strat is the BH-adjusted p-value within the signature direction.
srx <- fread(file.path(results, "all_F_chip_per_srx_by_direction", "enrichment_all.tsv"),
             select = c("set", "sequence_specific", "antigen", "signature", "q_strat",
                        "p_strat", "overlap", "fold_enrichment_strat"))
srx <- srx[set == "gp" & sequence_specific == TRUE]
srx[, tf := sub("\\|.*$", "", antigen)]
srx[, pass := q_strat < 0.05 & overlap >= 5]
setorder(srx, tf, signature, -pass, q_strat, p_strat, -fold_enrichment_strat)
cells <- srx[, .(n_srx = .N, n_pass = sum(pass), pass = any(pass),
                 fold_adj = first(fold_enrichment_strat)), by = .(tf, signature)]
cells[, log2_fold := ifelse(pass, pmin(log2(fold_adj), CLAMP), NA_real_)]
cells[, gp := as.integer(sub("GP(\\d+)_.*", "\\1", signature))]
cells[, direction := sub(".*_", "", signature)]
cells[, pass_bin := cut(n_pass, c(0, 1, 3, 9, Inf), labels = c("1", "2-3", "4-9", "≥10"))]

# --- doc:chip-layout ---
make_layout <- function(dir_name) {
  d <- cells[direction == dir_name]
  d <- d[tf %in% d[pass == TRUE, tf] & gp %in% d[pass == TRUE, gp]]
  # Rows: TFs by number of passing GPs, most first; columns: GPs by number of
  # passing TFs, most first. Ties: larger summed log2 fold of passing cells.
  tf_rank <- d[, .(n = sum(pass), s = sum(log2_fold, na.rm = TRUE)), by = tf][order(-n, -s)]
  gp_rank <- d[, .(n = sum(pass), s = sum(log2_fold, na.rm = TRUE)), by = gp][order(-n, -s)]
  row_order <- tf_rank$tf
  col_order <- as.character(gp_rank$gp)
  row_labels <- sprintf("%s (%d)", row_order, d$n_srx[match(row_order, d$tf)])
  list(d = d, dir_name = dir_name, row_order = row_order, col_order = col_order,
       row_labels = row_labels, is_hl = col_order %in% as.character(HIGHLIGHT_GPS))
}

position <- function(x, L) {
  x[, tf_label := factor(L$row_labels[match(tf, L$row_order)], levels = rev(L$row_labels))]
  x[, gp := factor(gp, levels = L$col_order)]
  x
}

# --- doc:heatmap-style ---
common_layers <- function(L) {
  marked_rows <- which(rev(L$row_order) %in% HIGHLIGHT_TFS)
  list(
    geom_rect(data = data.table(x = which(L$is_hl)),
              aes(xmin = x - 0.5, xmax = x + 0.5, ymin = 0.5,
                  ymax = length(L$row_order) + 0.5),
              inherit.aes = FALSE, fill = NA, colour = HIGHLIGHT_COLOUR, linewidth = 0.7),
    geom_rect(data = data.table(y = marked_rows),
              aes(ymin = y - 0.5, ymax = y + 0.5),
              xmin = 0.5, xmax = length(L$col_order) + 0.5,
              inherit.aes = FALSE, fill = NA, colour = TF_OUTLINE, linewidth = 0.75),
    scale_x_discrete(labels = function(x) ifelse(x %in% as.character(HIGHLIGHT_GPS),
                                                 paste0("GP", x), x), drop = FALSE),
    scale_y_discrete(drop = FALSE, labels = function(labels) {
      as.expression(lapply(labels, function(label) {
        if (sub(" .*", "", label) %in% HIGHLIGHT_TFS) bquote(bold(.(label))) else label
      }))
    }),
    theme_minimal(base_size = 8),
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                 size = ifelse(L$is_hl, 6.5, 4.5),
                                 colour = ifelse(L$is_hl, HIGHLIGHT_COLOUR, "#5f5e5a"),
                                 face = ifelse(L$is_hl, "bold", "plain")),
      axis.text.y = element_text(size = 6),
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", size = 9),
      plot.tag = element_text(face = "bold", size = 12),
      plot.background = element_rect(fill = "#fcfcfb", colour = NA)
    )
  )
}

# --- doc:chip-plot ---
chip_panel <- function(L, tag) {
  d <- position(copy(L$d), L)
  ggplot(d, aes(gp, tf_label, fill = log2_fold)) +
    geom_tile(colour = "#e4e2dd", linewidth = 0.15) +
    geom_point(data = d[pass == TRUE], aes(size = pass_bin), colour = "#1a1a19") +
    scale_fill_gradient(
      low = "#f6d3cf", high = "#a4262c", limits = c(0, CLAMP), breaks = 0:4,
      labels = function(b) 2^b, na.value = "#fcfcfb",
      name = "ChIP: adjusted fold,\nbest experiment\n(passing cells)"
    ) +
    scale_size_manual(values = c("1" = 0.5, "2-3" = 0.9, "4-9" = 1.4, "≥10" = 2),
                      drop = FALSE, name = "Passing ChIP\nexperiments") +
    guides(size = guide_legend(order = 1), fill = guide_colourbar(order = 2)) +
    labs(tag = tag, x = sprintf("GP (%s signature), by number of enriched TFs", L$dir_name),
         y = "TF (T-cell ChIP-seq samples), by number of enriched GPs",
         title = sprintf("ChIP-seq binding, %s signatures: %d TFs x %d GPs with a significant pair",
                         L$dir_name, length(L$row_order), length(L$col_order))) +
    common_layers(L)
}

# --- doc:heatmap-export ---
chip_annotation <- plot_annotation(
  title = "TF-binding enrichment in GP signatures (best ChIP-seq experiment per TF x GP)",
  subtitle = paste0(
    "Universe: all 19,805 genes in F; each T-cell ChIP-seq sample (SRX) tested separately ",
    "by ORA stratified on mean expression (20 bins); BH within each signature direction.\n",
    "Coloured cells (with dots): best experiment q < 0.05 and overlap ≥ 5; blank: no passing ",
    "experiment. Expression-matched random signatures gave no passing cell.\n",
    "Teal boxes mark ", paste(HIGHLIGHT_TFS, collapse = ", "), ". Blue boxes mark selected GPs."
  ),
  theme = theme(plot.title = element_text(face = "bold", size = 11),
                plot.subtitle = element_text(colour = "#5f5e5a", size = 8),
                plot.background = element_rect(fill = "#fcfcfb", colour = NA))
)

save_heatmap <- function(layout, tag, filename) {
  p <- chip_panel(layout, tag) + chip_annotation
  height <- 2.5 + 0.13 * length(layout$row_order)
  base <- file.path(assets, "ChipSeq", filename)
  ggsave(paste0(base, ".pdf"), p, width = 26, height = height, device = cairo_pdf)
  ggsave(paste0(base, ".png"), p, width = 26, height = height, dpi = 150)
}

# --- doc:positive ---
positive <- make_layout("up")
save_heatmap(positive, "A", "positive")

# --- doc:negative ---
negative <- make_layout("down")
save_heatmap(negative, "B", "negative")

# --- doc:network-data ---
# Each candidate is a passing cell in panel A with a tested TRRUST activation set.
activation <- fread(file.path(results, "all_F_trrust_signed", "enrichment_all.tsv"),
                    select = c("set", "signature", "antigen", "p_strat"))
activation <- activation[set == "gp" & endsWith(antigen, "|act") & endsWith(signature, "_up")]
activation[, tf := sub("\\|act$", "", antigen)]
pairs <- merge(cells[pass == TRUE & direction == "up", .(tf, signature, chip_fold = fold_adj, n_srx)],
               activation[, .(tf, signature, p_strat)], by = c("tf", "signature"))
edges <- pairs[p_strat < 0.05]
edges[, gp := sub("_up$", "", signature)]

# --- doc:network-layout ---
# Group GPs by number of links. Within the one-TF group, put TFs linked
# to at most two GPs first, then group the remaining GPs by their sole TF.
tf_degree <- edges[, .(N = .N), by = tf]
gp_degree <- edges[, .(N = .N, tfs = paste(sort(tf), collapse = "+")), by = gp]
gp_degree[, sole_tf_degree := tf_degree$N[match(tfs, tf_degree$tf)]]
gp_degree[, hub := N == 1 & sole_tf_degree > 2]
gp_degree[, hub_rank := fifelse(hub, -sole_tf_degree, 0L)]
gp_degree[, gp_number := as.integer(sub("GP", "", gp))]
setorder(gp_degree, N, hub, hub_rank, tfs, gp_number)
gp_degree[, pos := .I]
span <- max(nrow(tf_degree), nrow(gp_degree)) - 1
gp_degree[, y := rev(seq(0, span, length.out = .N))]
tf_nodes <- edges[gp_degree, on = "gp"][, .(bary = mean(pos), N = .N, n_srx = first(n_srx)), by = tf]
setorder(tf_nodes, bary, -N, tf)
tf_nodes[, y := rev(seq(0, span, length.out = .N))]
tf_nodes[, label := sprintf("%s (%d)", tf, n_srx)]
gp_nodes <- copy(gp_degree)
setorder(gp_nodes, gp)
setorder(tf_nodes, tf)
ann <- fread("curation/GP_manual_annotations.csv")
short_note <- function(x) {
  x <- trimws(sub("[;,(].*$", "", x))
  x <- sub(" program$", "", x)
  ifelse(nchar(x) > 34, paste0(substr(x, 1, 33), "..."), x)
}
note <- short_note(ann$Comments[match(gp_nodes$gp, ann$GP)])
gp_nodes[, label := ifelse(nzchar(note) & !is.na(note), paste0(gp, "  ", note), gp)]
gp_nodes[, highlight := gp_number %in% HIGHLIGHT_GPS]
edges[, y0 := tf_nodes$y[match(tf, tf_nodes$tf)]]
edges[, y1 := gp_nodes$y[match(gp, gp_nodes$gp)]]
edges[, highlight := gp_nodes$highlight[match(gp, gp_nodes$gp)]]
setorder(edges, highlight)
groups <- gp_degree[N > 1, .(y_top = max(y), y_bottom = min(y), label = sprintf("%d TFs", N[1])), by = N]
groups[, y_mid := (y_top + y_bottom) / 2]
dividers <- groups[-1, .(y = y_top + 0.5)]
blocks <- gp_degree[, .(top = max(y) + .32, bottom = min(y) - .32, count = .N), by = .(single = N == 1L)]
setorder(blocks, single)
blocks[, label := sprintf("%s\n%d GPs", fifelse(single, "One supported TF", "Multiple supported TFs"), count)]
boundary <- gp_degree[N == 1L, min(y)] - .5

# --- doc:network-plot ---
network <- ggplot() +
  labs(tag = "C") +
  geom_curve(data = edges, aes(x = 0, y = y0, xend = 1, yend = y1,
                           linewidth = log2(chip_fold), colour = highlight),
             curvature = 0.08, alpha = 0.6, lineend = "round") +
  geom_point(data = tf_nodes, aes(x = 0, y = y, size = N), colour = "#1a1a19") +
  geom_point(data = gp_nodes, aes(x = 1, y = y, size = N),
             colour = ifelse(gp_nodes$highlight, HIGHLIGHT_COLOUR, "#5f5e5a")) +
  geom_text(data = tf_nodes, aes(x = -0.03, y = y, label = label), hjust = 1, size = 3) +
  geom_text(data = gp_nodes, aes(x = 1.03, y = y, label = label), hjust = 0, size = 2.7,
            colour = ifelse(gp_nodes$highlight, HIGHLIGHT_COLOUR, "#1a1a19"),
            fontface = ifelse(gp_nodes$highlight, "bold", "plain")) +
  scale_colour_manual(values = c(`FALSE` = EDGE_GREY, `TRUE` = HIGHLIGHT_COLOUR),
                      labels = c(`FALSE` = "other GPs", `TRUE` = "manuscript TF-related GPs"),
                      name = "Edge into") +
  scale_linewidth(range = c(0.3, 2), name = "ChIP best\nadjusted fold",
                  breaks = log2(c(1.5, 2, 4, 8, 16)), labels = c(1.5, 2, 4, 8, 16)) +
  scale_size(range = c(1.5, 5), name = "Edges per node") +
  guides(size = guide_legend(order = 1), colour = guide_legend(order = 2),
         linewidth = guide_legend(order = 3)) +
  geom_segment(data = dividers, aes(x = 0.97, xend = 1.95, y = y, yend = y),
               colour = "#c9c8c3", linewidth = 0.4, linetype = "dashed") +
  geom_segment(data = groups, aes(x = 1.80, xend = 1.80, y = y_top + 0.3, yend = y_bottom - 0.3),
               colour = "#5f5e5a", linewidth = 0.6) +
  geom_text(data = groups, aes(x = 1.83, y = y_mid, label = label), hjust = 0, size = 3,
            fontface = "bold", colour = "#5f5e5a") +
  geom_segment(aes(x = .97, xend = 2.06, y = boundary, yend = boundary),
               colour = "#737a7d", linewidth = .6, linetype = "dashed") +
  geom_segment(data = blocks, aes(x = 2.02, xend = 2.02, y = top, yend = bottom),
               linewidth = .8, colour = "#37434a") +
  geom_text(data = blocks, aes(x = 2.06, y = (top + bottom)/2, label = label),
            hjust = 0, fontface = "bold", colour = "#27343c", size = 3.35, lineheight = 1.12) +
  scale_x_continuous(limits = c(-.28, 2.54)) +
  labs(title = "TF–GP pairs supported by ChIP-seq binding and TRRUST activation targets",
       subtitle = sprintf(paste0("Expression-stratified TRRUST enrichment, unadjusted p < 0.05.   ",
                                 "%d edges   ·   %d TFs   ·   %d positive GP signatures.\n",
                                 "TF labels give the number of T-cell ChIP experiments in parentheses. ",
                                 "GPs are grouped by the number of supported TFs."),
                          nrow(edges), nrow(tf_nodes), nrow(gp_nodes))) +
  theme_void(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 13),
        plot.tag = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(colour = "#5f5e5a", size = 9, lineheight = 1.1),
        legend.position = "right",
        plot.background = element_rect(fill = "#fcfcfb", colour = NA),
        plot.margin = margin(10, 10, 10, 10))

base <- file.path(assets, "TRRUST", "activation-network")
ggsave(paste0(base, ".pdf"), network, width = 12.6, height = 11.5, device = cairo_pdf)
ggsave(paste0(base, ".png"), network, width = 12.6, height = 11.5, dpi = 180)
