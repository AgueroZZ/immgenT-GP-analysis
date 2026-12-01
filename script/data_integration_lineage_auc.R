# --- doc:heldout-lineage ---
library(ggplot2)
library(ggrepel)
auc_table <- read.csv("experiments/data_integration/site_inputs/heldout-auc.csv")
d <- subset(auc_table, dimension == "lineage" & training_max_auc >= 0.8)
d$zero <- d$test_nonzero_fraction == 0
stopifnot(nrow(d) == 7L, !anyDuplicated(d$gp), all(is.finite(d$test_auc_same_category)),
          all(d$test_auc_same_category[d$zero] == 0.5))
p <- ggplot(d, aes(training_max_auc, test_auc_same_category)) +
  geom_abline(slope = 1, intercept = 0, colour = "#77868B", linetype = 2) +
  geom_hline(yintercept = 0.5, colour = "#A7B1B5", linetype = 3) +
  geom_point(data = subset(d, !zero), colour = "#17756F", size = 2.5) +
  geom_point(data = subset(d, zero), colour = "#243844", shape = 4, size = 2.5) +
  geom_text_repel(aes(label = paste(gp, training_category, sep = " · ")), seed = 1,
                  max.overlaps = Inf, max.time = Inf, max.iter = 30000, size = 3.2,
                  min.segment.length = 0, segment.size = 0.25, box.padding = 0.35,
                  segment.colour = "#889A9F", colour = "#243844") +
  scale_x_continuous(breaks = seq(0.8, 1, 0.05), limits = c(0.79, 1.008)) +
  scale_y_continuous(breaks = seq(0.4, 1, 0.1), limits = c(0.35, 1.025)) +
  labs(title = "Lineage", x = "Training AUC", y = "Held-out AUC",
       subtitle = sprintf("%d GPs  ·  Median %.3f", nrow(d), median(d$test_auc_same_category))) +
  theme_classic(base_size = 12)
ggsave("analysis/assets/DataIntegration/heldout-auc.pdf", p, width = 5.8, height = 4.1, device = cairo_pdf)
