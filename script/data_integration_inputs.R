# Refresh the integration plotting tables from completed internal experiments.
library(data.table)
root <- "experiments/data_integration"
ext <- "experiments/external_query/compare"
out <- file.path(root, "site_inputs")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
gene_cols <- c("gene", "training_fit_variance", "projection_variance",
               "test_variance", "training_data_variance", "detection_fraction")
genes <- fread(file.path(root, "tables/R2A_gene_values.csv"), colClasses = "character")
fwrite(genes[, ..gene_cols], file.path(out, "variance.csv.gz"))
for (name in c("projection_run.csv", "lineage_gp_selection.csv")) {
  stopifnot(file.copy(file.path(root, "data", name), file.path(out, name), overwrite = TRUE))
}
moment_cols <- c("dataset", "gene", "data_var", "detect", "centred_resid_var")
moments <- fread(file.path(ext, "residual_sd/residual_decomposition.csv"), colClasses = "character")
fwrite(moments[, ..moment_cols], file.path(out, "reconstruction.csv.gz"))
hold <- fread("experiments/auc_transfer/tables/max_auc_comparison.csv")
hold <- hold[set == "matched" & dimension %in% c("lineage", "cluster") & training_max_auc >= 0.8]
fwrite(hold[, .(dimension, gp, training_category, training_max_auc, test_auc_same_category,
                test_nonzero_fraction, n_shared_categories)], file.path(out, "heldout-auc.csv"))
external <- fread(file.path(ext, "pooled_17/rank1_ebmf/nnls_plus_ebmf_auc.csv"))
external <- external[min_external_cells == 20 & gene_set == "up"]
fwrite(external[, .(gp, cluster, training_auc, external_auc, within_study_auc, all_zero)],
       file.path(out, "external-auc.csv"))
