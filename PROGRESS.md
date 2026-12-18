# Project progress

## 2026-12-18 · Data integration through Figure 9

- The local workflowr build includes 27 comparisons from seven studies. Figures 3–9 show pooled active fractions and mean loadings with cell-level sampling errors. Each structure plot uses the ten GPs with the highest pooled means among those with external SNR above 5%. All cells retain their shared one-dimensional t-SNE ranks.
- Figure 4 adds CD4 and Treg subsets for both colon samples. Figures 6–7 cover control IELs and organ-specific MAIT sorts. Figure 8 compares six colon Treg samples after muscle injury with the baseline Treg pool from Figure 4. Figure 9 compares day 7 and day 21 tumor CAR T cells annotated as CD8 with the same 667 ImmGenT CD8 pmel cells.
- Regenerated the plots from existing fits and cached cell orders. Verified 5,400 GP rows, 46 linked assets and all PDF page links. Desktop and mobile checks covered tabs, keyboard navigation and direct sample links. See `script/README.md` for reproduction.

## 2026-12-16 · Matched comparisons

- Figures 3–5 show ten matched populations across eight external samples. Figure 3 adds Treg-only and CD4-only comparisons for GSM3691937 using the same fitted loadings as the combined row. The matched table key is now `GSM`, `population`, `GP`.
- Bars show ±3 cell-level sampling SE. Labels require an active-cell fraction above 0.25 or a mean loading above 0.1 on either axis in the corresponding panel.
- Verified all 2,000 records, 40 correlations, 330 labels and 14 local page assets. The 1,600 original records retained their estimates and SNRs. Figures 1–2 and the batch table were unchanged. See `script/README.md` for reproduction.

## 2026-12-15 · Data integration

- The unlisted Data integration page uses converged M2 fits across 52 batches. GSE129030, GSE160055 and GSE239558 use the union of reference genes observed in each study with file-specific coverage masks. Earlier checks covered the first sweep of both stages in each masked study and the final GSE239558 batch update.
- Figures 3–5 compare eight external samples with pooled ImmGenT cells. Each panel reports Pearson correlations across all 200 GPs and those with training loading SD divided by query SE above 0.05. The exploratory cutoff retains 168–193 GPs per sample. The two colon mean-loading correlations are 0.117 and 0.911 across all GPs and 0.758 and 0.915 above the cutoff.
- Rebuilt the summaries from saved fits and verified all 1,600 sample–GP records, 32 correlations, 3,200 plotted points, 180 labels and 14 linked assets. The pooled summaries, activity cutoffs and Figures 1–2 were unchanged by the SNR update. See `script/README.md` for reproduction.
