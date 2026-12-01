# --- doc:heldout-lineage ---
library(ggplot2)
library(ggrepel)
ink <- "#243844"
teal <- "#17756F"
auc_table <- read.csv("experiments/data_integration/site_inputs/heldout-auc.csv")
d <- subset(auc_table, dimension == "lineage" & training_max_auc >= 0.8)
d$zero <- d$test_nonzero_fraction == 0
stopifnot(nrow(d) == 7L, !anyDuplicated(d$gp), all(is.finite(d$test_auc_same_category)),
          all(d$test_auc_same_category[d$zero] == 0.5))
p <- ggplot(d, aes(training_max_auc, test_auc_same_category)) +
  geom_abline(slope = 1, intercept = 0, colour = "#77868B", linetype = 2) +
  geom_hline(yintercept = 0.5, colour = "#A7B1B5", linetype = 3) +
  geom_point(data = subset(d, !zero), colour = teal, size = 2.4) +
  geom_point(data = subset(d, zero), colour = ink, shape = 4, size = 2.4) +
  geom_text_repel(aes(label = paste(gp, training_category)), seed = 1,
                  max.overlaps = Inf, max.time = Inf, max.iter = 30000, size = 3.3,
                  min.segment.length = 0, segment.size = 0.25, box.padding = 0.35,
                  point.padding = 0.22, segment.colour = "#889A9F", colour = ink) +
  scale_x_continuous(breaks = seq(0.8, 1, 0.05), limits = c(0.79, 1.01)) +
  scale_y_continuous(breaks = seq(0.5, 1, 0.1), limits = c(0.47, 1.035)) +
  labs(x = "Training lineage AUC", y = "Held-out lineage AUC") +
  theme_classic(base_size = 12) +
  theme(axis.title = element_text(colour = ink),
        axis.text = element_text(colour = ink),
        axis.line = element_line(colour = "#87969B", linewidth = 0.35),
        plot.margin = margin(8, 12, 8, 8))
ggsave("analysis/assets/DataIntegration/heldout-auc.pdf", p, width = 7, height = 4.8, device = cairo_pdf)
