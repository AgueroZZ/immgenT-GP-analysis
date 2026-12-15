# Project progress

## 2026-12-15 · Data integration

- The unlisted Data integration page uses converged M2 fits across 52 batches. GSE129030, GSE160055 and GSE239558 use the union of reference genes observed in each study with file-specific coverage masks. Earlier checks covered the first sweep of both stages in each masked study and the final GSE239558 batch update.
- Figures 3–5 compare eight external samples with pooled ImmGenT cells. Each panel reports Pearson correlations across all 200 GPs and those with training loading SD divided by query SE above 0.05. The exploratory cutoff retains 168–193 GPs per sample. The two colon mean-loading correlations are 0.117 and 0.911 across all GPs and 0.758 and 0.915 above the cutoff.
- Rebuilt the summaries from saved fits and verified all 1,600 sample–GP records, 32 correlations, 3,200 plotted points, 180 labels and 14 linked assets. The pooled summaries, activity cutoffs and Figures 1–2 were unchanged by the SNR update. See `script/README.md` for reproduction.
