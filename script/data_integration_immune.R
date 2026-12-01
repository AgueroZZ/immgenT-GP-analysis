# Run from the repository root. The default redraws Figures 8–13 from the
# distributed boxplot statistics. --prepare rebuilds those statistics from
# original ImmGenT loadings and the internal per-cell Method B fits.
library(data.table)
library(ggplot2)
library(patchwork)
assets <- "analysis/assets/DataIntegration"
table_path <- file.path(assets, "immune-loading-summary.csv")

# --- doc:immune-summary ---
summarize_groups <- function(gp, cohort, study, population, loading, target, labels) {
  stopifnot(is.logical(target), length(loading) == length(target), !anyNA(target),
            all(is.finite(loading)), any(target), any(!target))
  auc <- as.numeric(pROC::auc(target, loading, levels = c(FALSE, TRUE),
                              direction = "<", quiet = TRUE))
  d <- data.table(target, loading)
  boxes <- d[, {
    q <- quantile(loading, c(.05, .25, .5, .75, .95), names = FALSE)
    list(n = .N, low = min(loading[loading >= q[1]]), lower = q[2],
         middle = q[3], upper = q[4], high = max(loading[loading <= q[5]]))
  }, by = target][order(target)]
  boxes[, `:=`(gp = gp, cohort = cohort, study = study, population = population,
               label = labels, auc = auc)]
  boxes
}

# --- doc:immune-gp181 ---
gp181_groups <- function(train, query) {
  t <- train[IGT == "IGT36" & organ_simplified == "spleen" & annotation_level1 == "CD8" &
             ((condition_detailed == "baseline" & annotation_level2_group == "resting") |
              (condition_detailed == "LCMVarm_D7" & Ag_spe %in% "P14"))]
  q <- query[gp == "GP181" & dataset == "GSE164978" &
             IGTHT %in% c("batch1_acute_d00", "batch1_acute_d07")]
  rbind(summarize_groups("GP181", "Training", "IGT36", "Splenic CD8",
                         t$GP181, t$condition_detailed == "LCMVarm_D7", c("Baseline · resting", "Day 7 · P14")),
        summarize_groups("GP181", "External", "GSE164978", "Splenic CD8",
                         q$loading, q$IGTHT == "batch1_acute_d07", c("Day 0 · naïve", "Day 7 · NP396⁺")))
}

# --- doc:immune-gp16 ---
gp16_groups <- function(train, query) {
  t <- train[annotation_level1 == "CD4"]
  q <- query[gp == "GP16"]
  meninges <- q[dataset == "GSE234317" & paper_annotation %in% c("Th1", "IFN responsive Th1")]
  muscle <- q[dataset == "GSE196338" & !is.na(CellType) & startsWith(CellType, "mTreg_")]
  liver <- q[dataset == "GSE244487" & !is.na(FinalAnnotation) & nzchar(FinalAnnotation)]
  rbind(summarize_groups("GP16", "Training", "IGT1–96", "CD4 T cells",
                         t$GP16, t$annotation_level2 == "CD4.D", c("Other CD4", "CD4.D")),
        summarize_groups("GP16", "External", "GSE234317", "Meningeal Th1",
                         meninges$loading, meninges$paper_annotation == "IFN responsive Th1",
                         c("Th1", "IFN-responsive Th1")),
        summarize_groups("GP16", "External", "GSE196338", "Muscle Treg",
                         muscle$loading, muscle$CellType == "mTreg_ISG",
                         c("Other muscle Treg", "ISG-high Treg")),
        summarize_groups("GP16", "External", "GSE244487", "Liver T cells",
                         liver$loading, liver$FinalAnnotation == "CD3+IFN+",
                         c("Other liver T cells", "CD3⁺ IFN⁺")))
}

# --- doc:immune-gp27 ---
gp27_groups <- function(train, query) {
  gate <- fread("data/Thresholds_Selected_Proteins.csv")[Protein == "KLRG1", Threshold_manual]
  stopifnot(length(gate) == 1L, is.finite(gate))
  t <- train[cite_seq == TRUE & annotation_level1 == "Treg"]
  q <- query[gp == "GP27" & dataset == "GSE196338" &
             !is.na(CellType) & startsWith(CellType, "mTreg_")]
  rbind(summarize_groups("GP27", "Training", "IGT1–96", "CITE-seq Treg",
                         t$GP27, t$KLRG1 >= gate, c("KLRG1⁻ Treg", "KLRG1⁺ Treg")),
        summarize_groups("GP27", "External", "GSE196338", "Muscle Treg",
                         q$loading, q$CellType == "mTreg_reparative",
                         c("Other muscle Treg", "Reparative Treg")))
}

# --- doc:immune-infection ---
infection_groups <- function(g, train, query) {
  t <- train[IGT == "IGT28" & organ_simplified == "colon LP" & annotation_level1 == "CD4" &
               condition_detailed %in% c("baseline", "Crodentium")]
  q <- query[gp == g & dataset == "GSE160055" & level1_final == "CD4" &
               IGTHT %in% c("batch1_GSM4859313_SPF", "batch1_GSM4859314_Citrobacter")]
  rbind(summarize_groups(g, "Training", "IGT28", "Colon CD4",
                         t[[g]], t$condition_detailed == "Crodentium", c("Baseline", "Infected")),
        summarize_groups(g, "External", "GSE160055", "Colon CD4",
                         q$loading, q$IGTHT == "batch1_GSM4859314_Citrobacter", c("SPF control", "Infected")))
}

# --- doc:immune-gp3 ---
gp3_groups <- function(train, query) {
  rbindlist(lapply(c("gdT", "CD8aa"), function(lin) {
    t <- train[condition_detailed == "baseline" & annotation_level1 == lin &
                 organ_simplified %in% c("small intestine epi", "spleen")]
    q <- query[gp == "GP3" & dataset == "GSE186164" & level1_final == lin]
    in_gut <- grepl("_Ctrl_IEL_", q$IGTHT)
    stopifnot(all(xor(in_gut, grepl("_KO_splenocytes_", q$IGTHT))))
    pop <- if (lin == "gdT") "γδ T cells" else "CD8αα T cells"
    rbind(summarize_groups("GP3", "Training", "IGT1–96", pop, t$GP3,
                           t$organ_simplified == "small intestine epi", c("Spleen", "Small intestine IEL")),
          summarize_groups("GP3", "External", "GSE186164", pop, q$loading, in_gut,
                           c("LRF-KO spleen", "Control gut IEL")))
  }))
}

# --- doc:immune-inputs ---
if ("--prepare" %in% commandArgs(trailingOnly = TRUE)) {
  setDTthreads(2L)
  fits <- "experiments/data_integration/immune_response"
  train <- readRDS(file.path(fits, "training_cells.rds"))
  L <- readRDS("data/L_pm_filtered.rds")
  stopifnot(identical(rownames(L), as.character(train$cellID)))
  for (k in c(3L, 36L, 162L)) train[, (paste0("GP", k)) := L[, k]]
  rm(L)
  source("script/data_integration_method_b.R")
  cells <- fread(method_b_cells, select = c("cell", "dataset"))
  cell_hash <- unname(tools::md5sum(method_b_cells))
  studies <- c("GSE164978", "GSE234317", "GSE196338", "GSE244487", "GSE160055", "GSE186164")
  scores <- rbindlist(lapply(c("GP181", "GP16", "GP27", "GP36", "GP162", "GP3"), function(g) {
    loading <- method_b_scores(g, cell_hash, nrow(cells))
    take <- cells$dataset %in% studies
    data.table(cells[take], gp = g, loading = loading[take])
  }))
  meta <- fread("experiments/external_query/meta/trbi_17studies_metadata.csv.gz",
                select = c("dataset", "cell", "IGTHT", "paper_annotation", "CellType", "FinalAnnotation", "level1_final"))
  stopifnot(!anyDuplicated(train$cellID), !anyDuplicated(meta[, .(dataset, cell)]),
            !anyDuplicated(scores[, .(dataset, cell, gp)]))
  query <- meta[scores, on = .(dataset, cell)]
  stopifnot(!anyNA(query$IGTHT))
  stats <- rbind(gp181_groups(train, query), gp16_groups(train, query), gp27_groups(train, query),
                 infection_groups("GP36", train, query), infection_groups("GP162", train, query),
                 gp3_groups(train, query))
  setcolorder(stats, c("gp", "cohort", "study", "population", "target", "label", "n", "auc"))
  fwrite(stats, table_path)
}

# --- doc:immune-boxplot ---
draw_gp <- function(stats, program, title, file) {
  d <- stats[gp == program]
  # File order puts the training panel first, then the external cohorts.
  d[, panel := paste(study, population)]
  d[, panel := factor(panel, levels = unique(panel))]
  panels <- lapply(split(d, d$panel), function(s) {
    s <- s[order(target)]
    stopifnot(identical(s$target, c(FALSE, TRUE)), uniqueN(s$auc) == 1L)
    ticks <- vapply(s$label, function(x) paste(strwrap(x, width = 17), collapse = "\n"), character(1))
    ticks <- paste0(ticks, "\n", format(s$n, big.mark = ",", trim = TRUE))
    ggplot(s, aes(factor(target), group = target)) +
      geom_errorbar(aes(ymin = low, ymax = high), width = .18, colour = "#455D69") +
      geom_boxplot(aes(ymin = low, lower = lower, middle = middle, upper = upper,
                       ymax = high, fill = target), stat = "identity", width = .48,
                   colour = "#304B56", linewidth = .45) +
      scale_fill_manual(values = c("FALSE" = "#ADBDC5", "TRUE" = "#198478"), guide = "none") +
      scale_x_discrete(labels = unname(ticks)) +
      scale_y_continuous(expand = expansion(mult = c(.05, .12))) +
      labs(x = NULL, y = if (s$cohort[1] == "Training") "Original training loading" else "Method B loading",
           title = paste(s$cohort[1], s$study[1], sep = " · "),
           subtitle = sprintf("%s  |  AUC %.3f", s$population[1], s$auc[1])) +
      theme_minimal(base_size = 11) +
      theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
            plot.title = element_text(size = 12, face = "bold"), plot.subtitle = element_text(size = 10),
            axis.text.x = element_text(colour = "#334D57"), plot.margin = margin(8, 10, 6, 6))
  })
  fig <- wrap_plots(panels, nrow = 1) +
    plot_annotation(title = paste(program, title, sep = " · "),
                    caption = "Boxes show quartiles and medians. Whiskers span 5–95%. Counts are cells.",
                    theme = theme(plot.title = element_text(face = "bold", size = 15),
                                  plot.caption = element_text(hjust = 0, size = 9),
                                  plot.margin = margin(10, 12, 7, 9)))
  ggsave(file.path(assets, file), fig, width = 3.45 * length(panels), height = 4.05,
         device = cairo_pdf, bg = "white")
}

stats <- fread(table_path)

# --- doc:plot-gp181 ---
draw_gp(stats, "GP181", "Acute CD8 response to LCMV", "gp181-acute-lcmv.pdf")

# --- doc:plot-gp16 ---
draw_gp(stats, "GP16", "Interferon response", "gp16-interferon.pdf")

# --- doc:plot-gp27 ---
draw_gp(stats, "GP27", "Effector and reparative Treg", "gp27-treg.pdf")

# --- doc:plot-gp36 ---
draw_gp(stats, "GP36", "Citrobacter infection in colon CD4 T cells", "gp36-citrobacter.pdf")

# --- doc:plot-gp162 ---
draw_gp(stats, "GP162", "Citrobacter infection in colon CD4 T cells", "gp162-citrobacter.pdf")

# --- doc:plot-gp3 ---
draw_gp(stats, "GP3", "Intestinal and splenic T cells", "gp3-intestine.pdf")
