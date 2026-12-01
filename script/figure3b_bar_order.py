"""Compatibility entry point for the R helper that recovers manuscript Figure 3B bar order."""
import subprocess
import sys

subprocess.run([
    "Rscript", "--vanilla", "-e",
    'source("code/R/figure3b_bar_order.R"); '
    'cells <- read.csv(commandArgs(TRUE)[1]); '
    'writeLines(as.character(figure3b_bar_order(cells, c("CD8","CD4","Treg","gdT","CD8aa","Tz","DN"))))',
    sys.argv[1],
], check=True)
