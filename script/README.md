# script/

One R script per published figure, plus one per Extended Data table. Each script:

- reads only from `data/` (never writes there),
- writes its panels into `figures/final-selected/Figure N/` (or `Figure SN/`)
  under the *current* figure numbering, which from Figure 2 on is NOT the
  numbering `figures/Previous/bits/` still uses -- see "Which published panel
  is the ground truth" below before diffing anything (the
  `ExtendedDataTable*.R` scripts instead each write a single .xlsx workbook
  into `figures/final-selected/`, via `code/R/table_xlsx.R`),
- sources shared plotting/data-loading helpers from `code/R/`
  rather than redefining them.

Run any script from the repo root, e.g. `Rscript script/Figure5.R`.

## Data integration companion page

The unlisted `analysis/data_integration.Rmd` page reports batch-aware M2
projections. Figures 1–2 use `projection-batches.csv`. Figures 3–9 use
the matched summaries in `analysis/assets/DataIntegration/` and ordered
cell loadings in `experiments/data_integration/structure/`. The latter are
generated locally from the saved fits using the input script below.
With these inputs in place, redraw the figures from the repository root
using NumPy, pandas, Matplotlib, ImageMagick, Ghostscript, rsync and workflowr.

```sh
python3 script/data_integration_batch.py
bash script/render_site_assets.sh data-integration
Rscript -e 'workflowr::wflow_build(files = "analysis/data_integration.Rmd", view = FALSE)'
```

- `projection-batches.csv` contains one row per batch. The eight held-out
  ImmGenT batches have separate fits. Each of the 17 external studies has one
  fit shared across its batches. The table reports the union size, the range of
  observed gene counts and both sweep counts. Each stage met the ELBO criterion.
  Figure 1 uses unit-length correction gene vectors and a within-batch activity
  threshold of 10% of the maximum. Figure 2 gives each batch equal weight in
  the linear fits and Pearson correlations.
- `matched-spleen.csv`, `matched-colon.csv`, `matched-armstrong.csv`,
  `matched-iel.csv`, `matched-mait.csv`, `matched-injury.csv` and
  `matched-b16.csv` contain one row per `GSM`,
  `population` and reference `GP` for Figures 3–9.
  GSM3691937, GSM4859308 and GSM4859313 each contribute combined CD4 + Treg,
  Treg-only and CD4-only estimates. The same lineage filter applies to both
  pools. All three comparisons reuse the sample's fitted loadings and SNRs.
  Each pooled cell receives equal weight.
  Both IEL controls pool the CD8aa and gdT annotations on each side.
  The MAIT rows pair all projected cells from each MR1 tetramer sort with
  same-organ ImmGenT cells carrying an `isMAIT` TCR call. This table reports
  pooled reference estimates because several samples contribute only one cell.
  Figure 8 includes all projected colon cells from the Foxp3-GFP sort
  in GSM5872770. Original sample IDs separate the six mice. Each comparison
  uses the same ImmGenT Tregs as in Figure 4. Figure 9 compares T-RBI CD8
  cells from each tumor CAR T sample with pooled CD8 pmel cells from I35H2
  and I35H4. The two time points share the same reference and M2 fit.
  The activity cutoff is 10% of each GP's maximum loading across the 634,037
  non-thymocyte training cells.
  `training_sd` is the sample SD of that GP's loadings across the same cells,
  including zeros.
- Bars show ±3 sampling SE for each pool, treating cells as independent and
  fitted loadings as fixed. The suffixes `_query` and `_atlas` identify the two
  pools. Compute mean-loading SE as `sd_loading / sqrt(n)` using the sample SD
  across all retained cells. For the active fraction, use `p = n_active / n`
  and `sqrt(p * (1 - p) / n)`. Clip the displayed endpoints at zero and, for
  fractions, at one before transforming the axes.
- To calculate `query_se`, restrict the reference weights to each file's
  observed genes. Divide each gene's weights by its residual SD, regress
  each GP on the other 199 without an intercept and take the reciprocal
  square root of the residual sum of squares. This is the theoretical SE
  of a single cell's loading under unconstrained weighted least squares.
  The tables also report the fraction of full-reference information
  retained (`qc_score`) and the IGT association and rank from S1C.
- For both metrics, report Pearson correlations across all 200 GPs and
  across those with `snr = training_sd / query_se` strictly above 0.05
  (`passes_snr`, blue). The orange points have SNR at or below 0.05.
  Both correlations use raw values with equal weight per GP. Labels require
  a point estimate above 0.25 on either axis for the active-cell fraction
  or above 0.1 on either axis for mean loading. The Figure 4 and Figure 7
  mean-loading panels use asinh(x / 0.065) on both axes.
- Within each study, tabs follow the order of comparisons in the PDF.
  Each comparison has its own page. The structure panel stacks
  the ten GPs with the largest pooled mean among those with SNR > 5%
  in the external sample. Each cell contributes equally to the pooled mean.
  The scatterplots retain all 200 GPs.
  For each population, `fastTopics` 0.7.38 orders the ten loadings with
  one 1D t-SNE, seed 1234 and `n = nrow(L)`. Each pooled rank belongs to
  exactly one of the two rows. Empty space belongs to the other group.
  Shading marks a second linear scale above 3. Both rows share the same
  scale. The image renderer supersamples thin bars for the page preview.
- To regenerate the eight tables and ordered loadings from saved fits, run
  `Rscript --vanilla script/data_integration_batch_inputs.R`. This step needs
  fastTopics, annotated query cells, converged M1 and M2 fits, reference metadata,
  filtered loadings, cutoffs, ranks, reference weights, gene-specific SDs and
  file-level feature lists. The script checks cell order, restores
  masked loadings to input order and verifies both stopping criteria.
  For Figures 7 and 8 set `IMMGEN_GEO_DIR` (default `data/`) to a directory with
  the following compressed GEO supplements, keeping their original names.
  - [GSE297097](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297097)
    supplies `GSE297097_annotation_table_20260206_IGT1_104_cleaned.csv.gz`
    and `GSE297097_All.IGTs.Enhanced.Summary.Table.2026-02-12.csv.gz`.
    The cell and sample IDs must match in both tables and in the fitted data.
  - [GSE189484](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189484)
    supplies `GSE189484_mouse.metadata.csv.gz` for checking the original
    tissue of each projected mouse cell by barcode.
  - [GSE196338](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196338)
    supplies `GSM5872770_muscle_colon_Treg_metadata.csv.gz` for the mouse,
    batch and tissue assignments in Figure 8.

  Figure 9 uses `Ag_spe` from
  `data/igt1_96_withtotalvi20260206_clean_ADTonly.Rds` to identify pmel
  cells by matching cell IDs to fitted ImmGenT CD8 cells.

### Fitting studies with different gene lists

The long-running fits use local inputs supplied separately from the site.
`code/pipeline/masked_projection.R` and `masked_projection.cpp` implement the
single-batch case used for GSE129030, GSE160055 and GSE239558. Source the R file
from the repository root with Matrix, flashier 1.0.60, ebnm and GNU C++ with
OpenMP. The compiled library is temporary. Set `UNION_THREADS` to control the
number of threads. Call `project_files(study, inputs, reference, dest)` with
a fresh output directory. The example on the page uses GSE160055.

- The reference list contains the signed gene-by-GP matrix `F`, gene-specific
  residual standard deviations `p$train_sd` and loading priors `p$g_L_rescaled`.
- `cells.csv` identifies each cell and its source in columns `cell` and `file`.
  For each file, intersect its RNA feature names with the reference. Retain
  their union in reference order. In `coverage.csv`, the first column gives
  the gene and each remaining column gives its 0/1 membership in one file's
  feature list. A listed gene with all zero counts has membership one.
- The sparse matrix has rows in cell order and columns in union order. Sum
  counts for duplicate symbols and apply log1p(3021 × count / total RNA UMIs),
  using totals before gene selection. Save the dimensions and nonzero count
  as three integers in `dims.txt`. The zero-based CSC arrays `indptr.bin` and
  `indices.bin` contain little-endian 32-bit integers. `values.bin` contains
  little-endian doubles. Always use this matrix together with the coverage mask.
- Each stage saves its fit and convergence trace in an RDS file. Read
  `fit$state$L[order(fit$ord), , drop = FALSE]` to recover the order in
  `fit$cell_id`. The function returns the M2 loadings in this order.

## Figure -> script map

| Figure | Script | Primary original source(s) |
|---|---|---|
| 1 | `Figure1.R` | `Figure_Overview.R` (+ panel 1A from `Figure_Lineage.R`) |
| 2 | `Figure2.R` | `Figure_Overview.R` |
| 3 | `Figure3.R` | `Figure_Lineage.R` |
| 4 | `Figure4.R` | new (no published counterpart; inserted 2026-09-10) |
| 5 | `Figure5.R` | `Figure_Activation.R` |
| 6 | `Figure6.R` | `Figure_Organ.R` (6c-6e; 6a/6b are new) |
| 7 | `Figure7.R` | `Figure_CITEseq.R` + `gated_protein_loading_plot.R` |
| 8, panel b only | `Figure8b.R` + `Figure8b_rematch.py` + `Figure8b_plot.py` | new (was Extended Data Figure 5 until 2026-07-28) |
| S1 | `FigureS1.R` | `Figure_Saturation.R` + `Figure_batch.R` |
| S2, panels a-c | `FigureS2.R` | `Figure_Lineage.R` |
| S2, panel d | `FigureS2d.R` | new (no published counterpart) |
| S3 | `FigureS3.R` | `Figure_Activation.R` |
| S4 | `FigureS4.R` | `Figure_CITEseq.R` (its panel a) |
| S5 | `FigureS5.R` | `Figure_CITEseq.R` + `gated_protein_loading_plot.R` |

The rest of Figure 8, and all of the **published** Figure S7 -- the RQVI figure,
published as Extended Data Figure 7, renumbered to 8 here on 2026-08-27 and back
to **7** on 2026-09-10 -- are **out of scope** (see below). Extended Data is
currently **1-7**: 1-6 are documented here, 7 in the companion RQVI repository.

## The 2026-07-28 / 07-29 re-lettering

Four figures were reordered at once. Each script's header carries its own
old-to-new table; in brief:

- **The CITE-seq figure** (then Figure 6, now **Figure 7**) was reordered to
  a-j: the KLRG1 pair and the CD69 gene heatmap
  moved to the front (published g, h, i -> b, c, d), the four gating panels moved
  back (published c-f -> e-h), and two gating panels were added, (i) GP77 and
  (j) GP8. The published 6b, 6j and 6k moved out to the CITE-seq Extended Data
  figure (then S6; now split across S5 and S6).
- **The CITE-seq Extended Data figure** stopped being a two-page gallery of 23
  GPs. It became seven panels: a-c were the published 6b/6j/6k, and d-g four of
  the gallery's GPs (GP29, GP58, GP22, GP68) as standalone panels. Two more
  gallery GPs were promoted into that figure; the remaining 17 are no longer
  published. Its first panel then became a figure of its own on 2026-07-30, and
  both were renumbered twice since (below): the heatmap is now **S5/s5** and
  the six remaining panels **S6/s6a-s6f**.
- **Figure S3**'s s3a and s3b were merged into one s3a (they were always one
  panel), so every panel after them dropped a letter: published s3c-s3g are now
  s3b-s3f. Its bipartite TF-GP network (published s3h) was dropped as well, so
  the figure is a-f.
- **The activation figure** (then Figure 4, now **Figure 5**; 2026-07-29)
  dropped its bipartite TF-GP network, the published 3e, so the two heatmaps
  after it moved up a letter: published 3f, 3g are now its c, d and the figure
  is a-d. That panel was the only caller anywhere of
  `code/R/tf_network.R`, which is therefore now unused. Figure S3 drew its own
  TF-GP network inline until that panel was dropped too. The helper is kept for
  provenance, and `FigureS3.R`'s `source()` of it (which never called into it)
  was removed.
- **Extended Data Figure 5** became main **Figure 8b** (then 7b), assembled from its two
  half-panels into one PDF, replacing a different collaborator panel.

## The 2026-07-30 CITE-seq split

The CD69/gating figure's first panel -- the protein-program heatmap, published as
Figure 6b -- became a standalone figure, taking the Extended Data Figure 5 slot
that main Figure 8b (then 7b) had vacated. The remaining panels each dropped one letter (the two
CD69 mean-activity heatmaps became a, b; the four gating panels c-f). Only letters
and file paths moved; no panel was re-rendered, so every PDF and site PNG is the
same file under a new name.

## The 2026-08-27 Extended Data renumbering

The per-lineage cluster structure plots were added as **Extended Data Figure 5**,
and the figures at 5-7 each moved back one:

| after this pass | before it | what |
|---|---|---|
| **S5** `FigureS5.R` -> `Figure S5/s5.pdf` | *(new)* | seven per-lineage structure plots, stacked into one figure |
| **S6** `FigureS6.R` -> `Figure S6/s6.pdf` | S5 `FigureS5.R`, `s5.pdf` | protein-program heatmap |
| **S7** `FigureS7.R` -> `Figure S7/s7a-s7f.pdf` | S6 `FigureS6.R`, `s6a-s6f.pdf` | CD69 mean activity (a, b) + gating (c-f) |
| **8** *(companion RQVI repository)* | 7 | RQVI scalability and representative matches |

Every one of those four moved again on 2026-09-10; see below for where they are
now.

The two CITE-seq figures were renamed, not re-rendered: every PDF and site PNG is
the same file under a new name (verified pixel-identical). Their scripts' internal
panel letters, the pages' chunk labels and anchors, the three CITE-seq
verification scripts and `verify_panels.sh`'s map all moved with them. Extended
Data Figure 8 keeps its number only in the companion repository's own
documentation -- see the caution in "Which published panel is the ground truth"
below.

## The 2026-09-09 Extended Data reorganisation

The two-panel "GP activity across tissues and T cell clusters" figure (then S4)
was retired. Its **cluster** heatmap survives as a figure of its own at
**Extended Data 3**, pushing the activation figure from 3 to **4**; its
all-200-GP **tissue** heatmap is gone from Extended Data altogether -- a 32-GP
version of it is now an internal draft in `experiments/fig_n5/`, a candidate
replacement for what is now main Figure 6. Extended Data 5-8 were unaffected and
kept the numbers they had before this pass.

| after this pass | before it | what |
|---|---|---|
| **S3** `FigureS3.R` -> `Figure S3/s3.pdf` | S4's panel `s4b` | all 200 GPs across the 107 level-2 clusters |
| **S4** `FigureS4.R` -> `Figure S4/s4b-s4f.pdf` | S3 `FigureS3.R`, `s3b-s3f.pdf` | activation-associated GPs |
| -- | S4's panel `s4a` | retired from Extended Data; see `experiments/fig_n5/` |

Nothing was re-rendered. The five activation panels and the cluster heatmap are
byte-identical under their new names, and the new `FigureS3.R` -- the retired
`FigureS4.R` with its tissue half removed -- reproduces `s4b` at RMSE 0. The
heatmap machinery that script defined inline (group means, centering,
dominant-group ordering, the ComplexHeatmap call) moved to
`code/R/centered_mean_heatmap.R`, which `experiments/fig_n5/` uses too.

## The 2026-09-10 Extended Data reorganisation

The cluster heatmap that had been Extended Data Figure 3 for one day became
**panel d of Extended Data Figure 2**, and everything after it moved up one, so
Extended Data is **1-7** again.

| now | was | what |
|---|---|---|
| **S2/S2D** `FigureS2d.R` -> `Figure S2/S2D.pdf` | S3 `FigureS3.R`, `s3.pdf` | all 200 GPs across the level-2 clusters |
| **S3** `FigureS3.R` -> `Figure S3/s3b-s3f.pdf` | S4 `FigureS4.R`, `s4b-s4f.pdf` | activation-associated GPs |
| **S4** `FigureS4.R` -> `Figure S4/s4.pdf` | S5 `FigureS5.R`, `s5.pdf` | seven per-lineage structure plots |
| **S5** `FigureS5.R` -> `Figure S5/s5.pdf` | S6 `FigureS6.R`, `s6.pdf` | protein-program heatmap |
| **S6** `FigureS6.R` -> `Figure S6/s6a-s6f.pdf` | S7 `FigureS7.R`, `s7a-s7f.pdf` | CD69 mean activity (a, b) + gating (c-f) |
| **7** *(companion RQVI repository)* | 8 | RQVI scalability and representative matches |

## The 2026-09-10 removal of the structure-plot figure

Ziang removed the seven per-lineage structure plots from Extended Data the same
day, and the two figures after it moved up one, so Extended Data is **1-6**:

| now | was | what |
|---|---|---|
| -- | S4, the seven per-lineage structure plots | **removed**; only its record survives |
| **S4** `FigureS4.R` -> `Figure S4/s4.pdf` | S5 `FigureS5.R`, `s5.pdf` | protein-program heatmap |
| **S5** `FigureS5.R` -> `Figure S5/s5a-s5f.pdf` | S6 `FigureS6.R`, `s6a-s6f.pdf` | CD69 mean activity (a, b) + gating (c-f) |
| **6** *(companion RQVI repository)* | 7 | RQVI scalability and representative matches |

The figure's script could not simply go: **Figure 4's panels b, c and d are its
GPs and its cells in another form, and `Figure4.R` stops if they disagree with
what it recorded.** So `script/FigureS4.R` became
**`script/structure_plot_record.R`**, which still builds the seven rows and
still writes the record -- now to `output/structure_plot_record/` as
`panel_gps.csv` and `panel_clusters.csv` -- but no longer assembles or saves a
PDF. The record it writes is byte-identical to the one the figure wrote.
`verify_structure_plot_gps.R` follows it, minus the two checks that died with
the figure (the assembled PDF on disk, and the caption's numbers).

The renamed figures were renamed, not re-rendered: their PDFs and site PNGs are
the same files under new names, and their scripts' panel letters, the pages'
chunk labels and anchors, the verification scripts and `verify_panels.sh`'s map
all moved with them.

The cluster heatmap is the one exception -- it is the only panel in this pass
that changed. On the same call it was rebuilt to drop the miniverse (`.wM`)
clusters, taking it from 107 level-2 clusters to 99, and to
follow Figure 1d's columns: a level1 bar and an `annotation_level2_group` bar,
each with a legend, in place of the per-cluster colour bar (the column labels
already name every cluster), and Figure 1d's column *order* -- lineage, then
`annotation_level2_group` as a contiguous block, then cluster alphabetically
within the block. That last key is what keeps each lineage's `.P` cluster at
the end of its lineage; ordering columns lineage-then-alphabetically, as
`level2_column_order()` does, drops `.P` mid-alphabet and splits the
activated/other run in CD8, CD4 and gdT.

Later the same day it was rebuilt once more, to drop the **DP** lineage as
well: DP is drawn in Figure 1a, 6b-6e, 8b and Extended Data 5b, but Figure 1d
-- the panel whose columns this one follows -- had never shown it, and no
other cluster-level panel does. DP contributes 12 of the 107 level-2 clusters
(one of them its own `.wM`), so the panel now spans **88**.

The `annotation_level2_group` order and palette moved out of `Figure1.R` into
`code/R/level2_group_palette.R`, which both scripts now source, so the two
panels cannot drift apart on what "activated" is coloured; that module also
holds `level2_group_block_order()`, the column rule above.
`render_centered_heatmap()` grew a `group_annotation` argument for the new
column annotation, leaving its other two callers unchanged -- `Figure4.R`'s 4b
still uses `level2_column_order()` and the two-track annotation.

## The 2026-09-10 removal of the panel titles

`render_centered_heatmap()` used to draw a two-line `column_title` on every
panel it made, built from its `group_label` and `order_description` arguments
-- e.g. "Row-centered GP mean loading: tissue (organ_simplified)" over "32
tissue-associated GPs; organ_simplified order". That is build provenance, not
figure content, and Ziang called it out as unprofessional on a manuscript
figure. On the widest panel (S2D) the description line also ran off both page
edges and was clipped in the shipped PDF: at 16pt it is ~8.3pt per character,
and the page is only as wide as the heatmap.

The title is gone from all four panels the helper makes -- **4b, 6a, 6b and
S2D**. The arguments stay: they are still required, and the helper now
`message()`s them, so a run records what it drew and the call sites keep
documenting the ordering rule next to the code that implements it. The prose
lives in the figure legends and the `analysis/*.Rmd` pages, which already
carried all of it.

The same pass dropped the bare word **`group`** that the unnamed column colour
bar printed beside **6a** and **6b** (`show_annotation_name = FALSE`). 4b and
S2D keep their `Cell Type` / `Level2 Group` names -- those label two distinct
bars and are worth reading.

Re-running `Figure4.R` and `Figure6.R` for this also re-rendered their other
panels. **4a, 4c, 4d, 6c, 6d and 6e came back pixel-identical (RMSE 0)** at
110 dpi, ggrepel labels included.

## Which published panel is the ground truth

**The published panel set was deleted on 2026-09-10** (Ziang's call: outdated).
`figures/Previous/bits/` is gone, so `verify_panels.sh` has nothing to compare
against and now stops with exit 2 instead of reporting "0 panels compared" --
a check that cannot fail is worse than no check. It is recoverable from git
history (`git checkout -- figures/Previous`) if a comparison is ever needed
again.

The mapping below is kept because it explains why our panel letters differ from
the published figure, which the captions and the scripts' headers still refer
to. Read it as history, not as something you can now diff against.


`figures/Previous/bits/` is the published panel set and still uses the OLD
numbering. Figure 1 was split into Figures 1+2, everything from the old Figure 2
onward shifted up by one, and a new cluster-level Figure 4 was inserted on
2026-09-10, shifting the three after it again: the published 2, 3, 4 and 6 are
our **3, 5, 6 and 7**. The CITE-seq figure, Figure S3 and the CD69/gating figure
(now S6) were re-lettered on 2026-07-28, the activation figure on 2026-07-29,
and the Extended Data figures renumbered on 2026-08-27, 2026-09-09 and
2026-09-10. A same-letter filename comparison is therefore wrong almost
everywhere -- and for S4/S5/S6 a same-*number* comparison is wrong too:

| ours | published (`figures/Previous/bits/`) |
|---|---|
| 1A, 1B | 1A, 1B |
| 1C | *(new panel -- the GP network, no published counterpart)* |
| 1D | **1C** (the giant loading heatmap; ours adds the highlight bar/boxes) |
| 2A-2F | **1D-1I** |
| 3A-3M | **2A-2M** (letter for letter) |
| 4a-4d | *(new figure, inserted 2026-09-10 -- GPs across level-2 clusters; no published counterpart)* |
| 5a, 5b | Figure 3/**3c, 3d** (the old 3a/3b moved to Figure S3's a/b slot) |
| 5c, 5d | Figure 3/**3f, 3g** (the published 3e, a TF-GP network, was dropped from the figure on 2026-07-29 and has no counterpart here) |
| 6a, 6b | *(new panels -- the tissue and lineage mean-loading heatmaps, added 2026-09-10)* |
| 6c, 6d, 6e | Figure 4/**4b, 4d, 4e** (the published 4a, an organ-vs-lineage AUC scatter, and 4c, an organ marker-gene heatmap, were dropped from the figure on 2026-09-10) |
| 7a | Figure 6/**6a** |
| 7b, 7c | Figure 6/**6g, 6h** (KLRG1) |
| 7d | Figure 6/**6i** (CD69 gene heatmap) |
| 7e-7h | Figure 6/**6c-6f** (gating: GP171, GP12, GP80, GP23) |
| 7i, 7j | *(new panels -- gating for GP77 and GP8)* |
| S4/s4 | Figure 6/**6b** (protein-program heatmap; renumbered several times, S4 since 2026-09-10) |
| S5/s5a, s5b | Figure 6/**6j, 6k** (CD69 GPs by tissue / lineage; renumbered several times, S5 since 2026-09-10) |
| S5/s5c-s5f | *(new standalone panels; their GPs were only ever drawn inside the retired two-page gallery, `Previous/bits/Figure S6/s6-1` and `s6-2`)* |
| S3/s3b-s3f | Figure S3/**s3c-s3g** (published s3h, the TF-GP network, was dropped; the letters are off by one even though the number matches) |
| 8A, 8C-8G | Figure 7/**7A, 7C-7G** (straight copies, out of scope) |
| 8B | *(ours since 2026-07-28 -- the Extended Data Figure 5 of the time, assembled; it replaced a different published 7B, which is therefore NOT its counterpart)* |
| S1A-S1D, S2A-S2C | same letters |
| S1E, S2/S2D | *(new panels)* |

**Figure 6 was rebuilt on 2026-09-10** from the `experiments/fig_n5/` draft: the two
mean-loading heatmaps became 6a and 6b, the surviving published panels moved to
6c-6e, and 4a/4c were dropped. 6c, 6d and 6e are pixel-identical (RMSE 0) to the
panels they were relettered from, and 6a/6b are pixel-identical to the draft's
n5a/n5b. The 32 GPs they show are the union of the two tissue-associated
criteria; `Figure6.R` asserts the counts (31, 7, 32), the exact GP set, and that
the AUC-derived seven equal the `gps_of_interest` the figure highlights in 6d/6e.

Two published directories have no counterpart here despite matching one of our
names: `Previous/bits/Figure S6/` is the retired two-page gallery (`s6-1`,
`s6-2`), not our S5/s5a-s5f gating figure, and `Previous/bits/Figure S7/` is the
RQVI figure, which is our Extended Data Figure **6** and is out of scope.

`Previous/bits/Figure S3/` is the published activation figure and pairs with our
**S3** -- same number, but its letters are off by one (above). Our S2/S2D, the
cluster heatmap, has no published counterpart.

There is no `Previous/bits/Figure 5/` at all, and no published S3 s3a/s3b (that
panel is not produced in this repository).

## Extended Data table -> script map

Each table is written as one .xlsx workbook into `figures/final-selected/` by its
script -- through `write_table_xlsx()` in `code/R/table_xlsx.R`, so all six share
one header/width format -- and previewed on a matching
`analysis/ExtendedDataTable*.Rmd` page, which reads that same workbook back with
`read_table_xlsx()`. A workbook rather than a .csv because Table 1's `Comments`
carry Greek characters that Excel garbles when it opens a BOM-less UTF-8 .csv.
Together these replace the retired Table S1/S2/S3, all now regenerated from code.

| Extended Data table | Script | Primary original source(s) |
|---|---|---|
| 1 Summary of GP characteristics and comments | `ExtendedDataTable1_GP_summary.R` | `Supplement_Table1.R` (reworked: top-15 gene signatures, active-cell/active-gene counts from Figure 2b/2c) + the manual `Comments` column from `curation/GP_manual_annotations.csv` |
| 2 Gene signature per GP | `ExtendedDataTable2_gene_signature_matrix.R` | new (full list behind Table 1's Top Genes +/-, capped at 100 per direction) |
| 3 GP AUC by lineage | `ExtendedDataTable3_GP_AUC_lineage.R` | `runAUC.R` (healthy AUC, via `02_compute_auc.R`) |
| 4 GP activity during activation | `ExtendedDataTable4_GP_during_activation.R` | `Figure_Activation.R` (`GP_activation_summary`) |
| 5 GP AUC by tissue | `ExtendedDataTable5_GP_AUC_tissue.R` | `runAUC.R` (healthy AUC, via `02_compute_auc.R`) |
| 6 GP AUC by cluster | `ExtendedDataTable6_GP_AUC_cluster.R` | `runAUC.R` (healthy AUC, via `02_compute_auc.R`) |

Retired on 2026-08-05, with the tables above renumbered into the gap: the
protein factor matrix (was Table 6), the manual protein positivity thresholds
(was Table 7), the per-GP-column wide layout of the gene signature matrix (was
Table 8 wide), and Table 1's top-5-per-direction variant -- the surviving Table 1
is the longer top-15 one, which also lost its Annotation / Lineage / Cluster /
Tissue / protein-signature columns and gained `Comments`, `Prop. active cells`
and `N active genes`.

## Verification status

**How to verify.** Comparing PDF *file sizes* is not a verification -- it once
passed a panel that plotted the wrong variable (now 6d, 0.96% off in size) and a
gallery whose panels were permuted (now 7e-7g). Nor is md5: every regenerated PDF
embeds a fresh `/CreationDate`, so only the unmodified copies (1B, 7a, all of
Figure 8) ever match byte-for-byte. Compare **pixels**, against the panel the
mapping above says is the counterpart:

```
magick -density 110 "figures/final-selected/Figure 6/6d.pdf[0]" \
  -background white -alpha remove -colorspace Gray a.png
magick -density 110 "figures/Previous/bits/Figure 4/4d.pdf[0]" \
  -background white -alpha remove -colorspace Gray b.png
magick compare -metric RMSE a.png b.png null:
```

Note if you script this in zsh: the page selector must be written
`"${pdf}[0]"`, since `"$pdf[0]"` is parsed as an array subscript and fails with
a confusing "no decode delegate" error.

**A re-run can silently not write.** The CD69/gating script (now `FigureS5.R`)
was seen to exit 0, with a
complete log, having regenerated nothing: `unlink()` removed the old
`s6-1.pdf`/`s6-2.pdf` (confirmed gone by an external `stat`), the cairo device
opened and closed without error, and the previous files then reappeared
*byte-identical with their original mtime*. Narrowed to the combination of a
memory-heavy session, `cairo_pdf()`, and a multi-megabyte write to the published
path -- the same script rendering to a scratch directory overwrites happily,
`ggsave()` over a tracked panel PDF is unaffected, and a small `cairo_pdf()`
write to the same directory in the same session is unaffected. Cause is outside
R; treat it as an environment hazard, not a script bug.

The two gallery pages that triggered it were retired on 2026-07-28, so no script
here writes multi-megabyte `cairo_pdf()` output any more. `FigureS5.R` keeps a
cheaper form of the mitigation instead: it stamps `run_started_at` at the top and
`stop()`s at the end if any of its six panels is missing, empty, or older than
that stamp (`FigureS4.R`, split out of it, and `structure_plot_record.R` carry the same guard
for their single output). If a panel script ever appears to run cleanly without updating its
output, check the output's **mtime** before trusting the run, and reach for
either pattern (the stronger one -- render to `tempfile()`, `file.copy()` into
place, compare sizes -- is in this file's git history at commit `5248bd6`).

**Verifying published *numbers*, not just panels.** Where a table publishes a
value that a figure also computes with, the two have to be checked against each
other -- nothing in the build enforces it. `verify_thresholds.R` does this for
the protein positivity thresholds: it sources the real
`code/R/citeseq_shared_setup.R` (not a copy of its logic), takes the
`threshold_df` that `Figure7.R:216` and `FigureS5.R:123` actually gate on, and
diffs it against the curated `data/Thresholds_Selected_Proteins.csv` read
straight off disk -- protein set, every value, and whether each curated
threshold is even reachable through
`select_proteins` and the ADT matrix. It also reports the reverse gap: markers
that are gated on but have no threshold and so are silently skipped. Exits
non-zero on any mismatch; both the pass and fail paths are tested.

```
Rscript script/verify_thresholds.R
```

`verify_cd69_gp_ranking.R` does the same for a *claim* rather than a value: the
CD69 GP subset (`cd69_top_gps_subset`, in `code/R/citeseq_shared_setup.R`) is
hand-picked, so the two captions describing it (Fig. 7d and Fig. S7a, b) and the
correlation ranks quoted beside it are all unenforced. The script sources the real
setup, recomputes the CD69 Spearman correlation over all 200 GPs on the figures'
own cells, and checks that the curated 10 really are among the most strongly
correlated (all within the top 20 by |rho|), that they are *not* a true top-10
under either ranking, that both signs are still represented, that the shared
setup's comment quotes the current ranks, that neither figure script keeps its own
copy of the list, and that neither caption has dropped its hedge or drifted back
to the old "the ten GPs most associated with CD69" wording.

```
Rscript script/verify_cd69_gp_ranking.R
```

`verify_gating_gps.R` covers the ten protein-gating panels, which are split
across two figures (7e-7j and s6c-s6f) and so across two scripts. It reads each
script's GP-to-letter map rather than retyping it, and checks that every gated GP
comes from the curated `well_aligned_gps` pool, that the two figures show disjoint
GPs, that every declared letter has a PDF on disk with no orphans left from an
earlier lettering, and -- reproducing the gate's own logic -- that no marker in
those ten signatures is silently skipped for want of an ADT column or a manual
threshold. That last check is what lets Fig. S6c-f's caption and Extended Data
Table 7's caption both state that no panel subtitle omits a marker.

```
Rscript script/verify_gating_gps.R
```

`verify_structure_plot_gps.R` covers the per-lineage structure-plot record,
whose *content* is a selection: each of its seven rows holds the GPs that reach
AUC > 0.9 for at least one cluster of its lineage, and those same AUCs are
published as Extended Data Table 6. Figure 4's b, c and d are built from that
record, so a drift here is a drift in a published figure. It reads the row map,
threshold and display filters from `code/R/structure_plot_panels.R` (the file
the rows themselves use), re-derives every row's GP set from the published
workbook, and diffs it against what `structure_plot_record.R` writes into
`output/structure_plot_record/` -- GP sets, each GP's maximum AUC in its
lineage, each row's palette (against the real `structure_plot_row_colors()`, not
a copy of its rule), and the clusters drawn and those omitted for being under
100 cells. Both inputs can be redirected (`--record-dir=`, `--table=`), which is
how the failing path is exercised. Its two other checks -- the assembled figure
on disk and the caption's per-row GP counts -- went with the figure on
2026-09-10.

```
Rscript script/verify_structure_plot_gps.R
```

**Current state.** Every script was re-run and every panel pixel-compared
against its published counterpart. All panels reproduce the published figure
except where listed below. Nothing is left unexplained. `verify_thresholds.R`
passes: all 42 published thresholds are identical to the gated ones.
`verify_cd69_gp_ranking.R`, `verify_gating_gps.R` and
`verify_structure_plot_gps.R` pass.

**The per-lineage structure plots** were never published, so `verify_panels.sh`
never had a pair for them; `verify_structure_plot_gps.R` (above) stands in, and
still does now that only the record survives. While the figure existed, its
assembled PDF was pixel-compared against
`experiments/structure_plot_recolor/s5_per_lineage_glasbey.pdf`, the recolouring
trial the 2026-09-02 palette change adopted: **identical (RMSE 0)**. That trial
in turn rendered its control variant identical to the pre-change figure, so the
chain back to the exploratory `experiments/giant_structure_plot_by_lineage/`
rows was accounted for: cells, clusters, GP sets and row geometry never
changed, only colour.

When comparing two renderings that differ in palette *on purpose*, do not reach
for an ink/no-ink mask as the hue-independent substitute: bar tops are
antialiased against white, so a lighter fill drops edge pixels from the mask and
reads as bars moving by tens of pixels that did not move. Re-render one side with
the other's palette instead, and diff that.

After the 2026-07-28 re-lettering, every panel that only changed letter was
additionally pixel-compared against its own pre-move file and came out
**identical** (Figure 6's b-h, the CD69 figure's a-c as they were then, the activation figure's
b-g, and Figure 7b
against the previously assembled Extended Data Figure 5), so the re-lettering
moved letters and nothing else. The one panel whose content changed on purpose is
6i (GP77) -- see the gating-helper note under "Deliberate deviations".

### Deliberate deviations from the published panels

- **Figure 1, panel 1C** is a new panel (the GP-gene network); the published
  1C is our 1D, which additionally carries the top color bar, colored column
  labels and boxes marking the GPs highlighted in 1C.
- **Figure 2, panels 2B/2C**: the "active cell / active gene" definitions were
  replaced with hard thresholds (normalized loading > 0.1; |normalized score| >
  0.25), so the bar heights differ from the published 1E/1F base-R histograms;
  the x axes are linear as they are there (they were log-scaled here until
  2026-07-29, when the collaborators asked for ordinary axes back -- which moved
  both panels *closer* to the published pair, RMSE 0.239 -> 0.154 for 2B and
  0.209 -> 0.160 for 2C). Both use 60 bins, raised from 40 in the same round:
  worth it for 2C (~7 genes wide over a 1..421 range; much past 60 and single
  GPs out of 200 start showing as their own bar), near-invisible for 2B, which
  is dominated by its first bar at any binning because 152 of the 200 GPs are
  active in under 2.5% of cells. The captions state the current definitions.
  `FigureS1.R`'s S1E uses the same definitions -- only the definitions: it keeps
  its log-log axes, which its caption states, since it spans several orders of
  magnitude on both axes.
- **Figure 3, panel 3M** is a genuine "top 30 up-regulated genes" panel: it
  ranks candidates by max(score) across GP3/GP29/GP22 (`rank_by = "pos"`),
  where the published 2M ranked by max|score| and so admitted 9 genes on a
  large *negative* score, each let past the "positive somewhere" gate by a
  token +0.01..+0.12 elsewhere (CT010467.1, Cmss1, Tmsb4x, Ms4a4b, Cd52,
  Mir6236, Ppia, Malat1, Ly6e -- the blue block at the bottom of 2M). Their
  replacements are the next 9 genuinely up-regulated genes: Anxa2, Prkch,
  Itm2b, Klra1, Cd3e, Nr4a2, Klre1, Chn2, Klrk1, which brings GP22's
  NK-receptor set (Klra1/Klre1/Klrk1, next to the Klra7/Klrd1 already there)
  into the figure. 21 of the 30 are unchanged. Rows are additionally pinned
  (Fcer1g/Ccl5/Cd7/Ctsw on top) and the columns ordered GP3/GP29/GP22.
- **Figure 5, panel 5c** drops the across-organ expression dotplot that formed
  the left half of the published 4c and ships the gene-score heatmap alone, at
  half the width. The caption describes the heatmap only.
- **Figure S4** (the published Figure 6b; renumbered repeatedly, S4 since 2026-09-10)
  was reworked into the triangular-first protein-row ordering described in its
  caption; the published panel is a plain clustered heatmap with a different
  aspect ratio.
- **Figure 6, panel 6d** (the published 6i, the CD69 up/down gene heatmap) plots
  the same genes, GPs and values as the published panel; only the two legends'
  vertical sizing differs, from ggplot2 version drift. ~0.047 RMSE, no data
  difference.
- **Figure 6, panel 6i** (GP77) is new, and it is also the panel that exposed a
  bug in `plot_gated_gp_vs_protein()`. The loading-matched set used to be taken as
  `quantile(loadings, 1 - n_prot/N)` with the quantile clamped to 0.9999, so any
  gate below 0.01% of the eligible cells got the top ~0.01% instead of `n_prot`:
  GP77's 18-cell gate was matched against 47 loading-gated cells while the panel
  title said "Matched n=18". The helper now takes exactly the `n_prot`
  highest-loading cells. This is pixel-neutral for the other nine gating panels
  (verified), because their quantile was already exact.
- **Figure S3, panel s3b** (the published s3c) now reports activated CD4/CD8
  cells at threshold 0.1, not all cells at 0.2 as the published panel did. The
  caption states it.
- **Figure S1, panel S1C** uses all 47,253 standard-spleen cells in 35 IGTs,
  as do S1D and S1E. The IGT ranking uses the cell-level one-way ANOVA
  variance fraction. The 12 highest-ranked GPs on the IGT axis are the same
  12 highlighted in Figure 3 of the data integration companion page.
- **Figures 3C/3E/3G** and **s3b** had no exact source in the original scripts
  and were reconstructed (3C/3E/3G with `plot_loadings_on_mde()`, the styling
  used for 3J/3K/3L). Content matches; canvas size and the UMAP->MDE / K->GP
  relabeling differ.
- **Figure 3, panels 3J/3K/3L** are lettered GP3 = J, GP29 = K, GP22 = L, so
  the figure keeps one GP order throughout (it matches 3M's GP3/GP29/GP22
  columns). The published 2J/2K/2L were GP22/GP29/GP3, so **J and L are
  swapped**: our 3J is the published 2L and our 3L is the published 2J. The
  panel *contents* are unchanged apart from the UMAP->MDE relabeling below, and
  `verify_panels.sh` pairs them by content (3J<->2L, 3L<->2J) so the swap does
  not read as a regression.
- **Figure 3, panel 3I** and the J-L panels are otherwise identical to 2I-2L
  apart from the UMAP->MDE axis/legend relabeling, and **4d**'s title was
  renumbered.

### Panels not code-generated here

- **1B** and **6a** are hand-finished schematics (confirmed via PDF `/Creator`
  metadata: the only two non-R-generated panels among the 9 figures). They are
  copied through untouched -- no script writes them.

### Panels from the `immgen-signature` Shiny app, not the analysis scripts

**Figure 2, panel 2A** and **Figure 3, panels 3D/3F/3H** (GP1/GP68/GP30/GP58
signature volcanoes) and **Figure 3, panel 3M** come from a sibling project,
`.../Immgen/webapps/immgen-signature/`, not from the pre-refactor analysis
code. The plotting functions were ported into `code/R/volcano_helpers.R`
(`plot_gp_signature_volcano()`, matching `mod_signature.R::.make_static_plot()`)
and `code/R/cross_gp_helpers.R` (`plot_cross_gp_heatmap()`, matching
`mod_cross_gp.R`'s `.build_heatmap()`).

Both are driven by sidebar inputs whose exported values are not recorded in any
file, so they had to be recovered by matching the published panels:

- the volcanoes' `n_label` (number of labeled genes) was bisected per panel;
  GP68 and GP58 match exactly, GP1 and GP30 are within ~30 bytes.
- 3M's `direction` is **"pos"** ("Positive only"), not the app's `"both"`
  default. This is what the published 2M was exported with: under `"both"` the
  top-30-by-max|score| pulls in 11 all-negative housekeeping genes
  (Tpt1/Actb/Eef1a1/Tmsb10/...) and pushes out
  Ikzf2/Klrd1/Il2rb/Itgae/Dapk2/Junb/Cd3g/Ly6e/Ppia/Malat1/Mir6236. With
  `direction = "pos"` and the app's ranking, our port reproduced the published
  30-gene set exactly -- that is how the setting was recovered.

  3M then deliberately moves off it via `rank_by = "pos"` (our own extension to
  `plot_cross_gp_heatmap()`, see the deviations list above). The app has no such
  control: it always ranks on max|score|, so "Positive only" gates which genes
  are eligible without affecting the order they are ranked in, and a strongly
  down-regulated gene can be selected as long as it is positive somewhere.
  `experiments/fig3m_updown_ranking/` has the three-way comparison
  (max|score| gated / max(score) / max|score| ungated) that settled it.

### Reproducibility

Every RNG consumer is seeded, so re-running a script reproduces its panels
bit-for-bit (modulo the PDF creation date):

- cell subsampling / MDE sampling: `set.seed()` at the top of each panel's
  section, carried over from the original scripts;
- swarm jitter: `position_jitter(seed = )` via `plot_gp_swarm(seed = 42)`;
- graph layouts: `set.seed()` before each `ggraph()` call (the barycenter
  TF-GP layout in `code/R/tf_network.R` was deterministic and RNG-free anyway,
  and is unused since Figure 4's TF-GP panel was dropped);
- **label repulsion: every `geom_text_repel()` call passes `seed = 42`.**
  Without it `ggrepel` picks a different layout on every run, which is what
  made panels drift between the PDFs and the site PNGs.

`figures/Previous/bits/` was produced before the repel seeds existed, so label
*placement* (never label content or data) still differs slightly from the
published panels in the label-heavy scatterplots (3A, 3D, 3F, 3H, 4a, 5a, 5d,
6b, 6c, S1C). `4b`'s node placement likewise differs from the published layout
because of `graphlayouts`/`igraph` version drift, not RNG.

### Site PNGs

`analysis/assets/**.png` are **converted from the panel PDFs** by
`script/render_site_assets.sh`, not re-plotted. Re-plotting was how the site
and the published panels silently diverged. Run it after any script re-run and
before `workflowr::wflow_build()`.

The single exception is **Figure 8/8B**: `Figure8b_plot.py` writes the published
PDF and `analysis/assets/Figure8/8B.png` from the same matplotlib figure in one
call, so there is no second plotting path that could drift, and re-deriving the
PNG from the PDF at 72 dpi would only make the preview coarser.
`render_site_assets.sh` therefore skips all of `Figure 8/`.

### Panels rasterized by `scattermore`

The ten protein-gate vs. GP-loading panels (**7e-7j** and **s6c-s6f**) draw a
rasterized density layer, so their PDFs differ from the published ones by 0.5-5%
in size and ~0.04 RMSE with no visible difference. Their GP-to-letter assignment
lives in one named vector per script (`fig6_gating` in `Figure6.R`,
`figs5_gating` in `FigureS5.R`) and the loops iterate over its *names*, so a GP
cannot be drawn under another GP's letter. Earlier versions kept the GP list and
the letters in two separate vectors and assigned the letters positionally, which
silently permuted three published panels -- do not reintroduce that shape.

## Note on re-running FigureS5.R (and FigureS4.R)

`cairo_pdf()` was found during verification to not reliably truncate an
existing output file of a different size in place (a stale/partial file
from an earlier interrupted run could persist and get silently reused). That
applied to the two gallery pages, which were retired on 2026-07-28; the current
six panels are written by `ggsave()`, and the script's closing
mtime/size assertion (see "A re-run can silently not write" above) turns any
non-write into a hard error. `FigureS4.R`, split out of it on 2026-07-30, writes
its one panel with `pdf()` and carries the same assertion. If you ever see a script's output that doesn't match
expectations, deleting its output files before re-running is good practice in
general.

## Why most of Figure 7, and all of the published Figure S7, are excluded

The figure discussed here is the **published** S7 -- the RQVI figure, which in
the current numbering is Extended Data Figure **6**, not our Figure S5
(CD69-associated GPs and gating, which *is* produced here by `FigureS5.R`).

Confirmed via PDF `/Creator` metadata during this refactor:

- Figure 7, panel A is a **Figma** schematic (not code-generated).
- Figure 7, panels C/D/F and **all 11** published Figure S7 panels are **Matplotlib**
  (Python) output — but no `.py` file exists anywhere in this repository.
- Figure 7's R-generated panels 7E and 7G trace to `replicate_RQVI_cells.R` and
  related RQVI validation code, but that entire validation track was scoped out
  of this refactor (see `code/README.md`).

These are not reproducible from this repository as it stands. If the
missing Python source turns up, it can be added as a `code/python/`
sibling; until then, those panels have no script here.

**Panel 7B is the exception, and is ours as of 2026-07-28.** The published 7B (a
cell-level EBMF-vs-RQVI correlation heatmap from the collaborator's pipeline) was
dropped and replaced with what had been Extended Data Figure 5, assembled from its
two half-panels into a single PDF. It is built by `Figure8b.R` ->
`Figure8b_rematch.py` -> `Figure8b_plot.py`, documented on
`analysis/Figure7.Rmd`, and has no published counterpart to diff against.
