# Rebuild the five held-out validation panels from the internal projection results.
# First prepare the internal plot inputs with python3 script/data_integration.py --refresh-data.
# Then run from the repository root with Rscript script/data_integration.R.
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(fastTopics)
})
source("code/R/structure_plot_panels.R")
assets <- "analysis/assets/DataIntegration"
inputs <- "experiments/data_integration/site_inputs"
run <- read.csv(file.path(inputs, "projection_run.csv"))
status <- sprintf("%d backfitting iterations (iteration limit; ELBO tolerance %.1f not reached)",
                  run$iterations, run$elbo_tolerance)
g <- read.csv(file.path(inputs, "variance.csv.gz"))
g$ratio <- ifelse(g$test_variance > 0, g$projection_variance / g$test_variance, NA_real_)
g$training_ratio <- g$training_fit_variance / g$training_data_variance
g$detected <- g$detection_fraction >= 0.01

# --- doc:r2a ---
nz <- g[!is.na(g$ratio),]
top <- nz[order(-nz$test_variance,nz$gene),][seq_len(1000),]
b <- rbind(data.frame(set='detected',ratio=nz$ratio[nz$detected]),data.frame(set='top',ratio=top$ratio))
b$set <- factor(b$set,levels=c('detected','top'),labels=c(sprintf('Detected in >=1%%\nof test cells\n(n = %s)',
 format(sum(nz$detected),big.mark=',')),'Top 1,000 genes\nby test variance'))
# Linear axis: both sets lie in (0, 1.2]; a log axis is dominated by a few near-zero genes.
stopifnot(max(b$ratio)<=1.2)
caption <- paste0('Test-data variance: centered sample variance across the ',format(run$n_cells,big.mark=','),
 ' IGT97-104 cells of the projection input\n(log1p of counts scaled to ',format(run$normalization_scale,big.mark=','),
 ' per cell), n-1 denominator; ',format(sum(is.na(g$ratio)),big.mark=','),' genes with no counts in these cells excluded.\n',
 'Projection: all ',run$n_factors,' gene loadings (F) fixed; cell loadings, priors and gene-specific residual variances\n',
 '(fitted residuals_sd^2) re-estimated on these cells; ',status,'.\n',
 sprintf('Residual variance includes posterior uncertainty and the noise floor (%.2g), so it can slightly exceed the sample variance.\n',run$noise_floor_variance),
 'Ratios are descriptive, not an exact EBMF PVE decomposition. Boxes: median/IQR; whiskers: 1.5 x IQR; outliers shown.')
p <- ggplot(b,aes(set,ratio,fill=set))+geom_hline(yintercept=1,linetype=2,color='#555555')+
 geom_boxplot(width=.5,outlier.size=.8,outlier.alpha=.65)+
 scale_fill_manual(values=c('#286DA8','#C08B30'))+
 scale_y_continuous(breaks=seq(0,1.2,.2),limits=c(0,1.2),expand=expansion(mult=c(.01,.02)))+
 labs(title='Fraction of test-data gene variance remaining after projection',
  subtitle=sprintf('IGT97-104 (not used for training), %s cells; all %d reference GPs fixed\nMedian %.3f (detected); %.3f (top 1,000)',
   format(run$n_cells,big.mark=','),run$n_factors,median(nz$ratio[nz$detected]),median(top$ratio)),
  x=NULL,y='Projection residual variance / test-data variance',caption=caption)+
 theme_bw(base_size=12)+theme(legend.position='none',panel.grid.minor=element_blank(),
 plot.title=element_text(face='bold'),plot.caption=element_text(hjust=0,size=9))
ggsave(file.path(assets, "r2a.pdf"),p,width=9.5,height=7)

# --- doc:r2b ---
markers <- c('Cd3e','Cd3d','Cd3g','Cd2','Cd5','Cd28','Thy1','Cd4','Cd8a','Cd8b1','Il2ra','Ctla4','Izumo1r',
 'Sell','Ccr7','Il7r','Cd44','Cd69','Klrg1','Pdcd1','Icos','Cxcr5','Klrb1c','Gzma','Gzmb','Gzmk','Ifng','Il17a','Il4','Nkg7')
tfs <- c('Tcf7','Lef1','Bcl11b','Gata3','Tbx21','Eomes','Rorc','Foxp3','Bcl6','Zbtb16','Zbtb7b','Runx3',
 'Id2','Id3','Prdm1','Tox','Ikzf2','Batf','Irf4','Maf','Sox13','Klf2','Satb1','Ets1')
stopifnot(!anyDuplicated(c(markers,tfs)),all(c(markers,tfs) %in% g$gene))
groups <- c('Marker genes','Transcription factors')
m <- g[match(c(markers,tfs),g$gene),]
m$group <- rep(groups,c(length(markers),length(tfs)))
m$label <- ifelse(m$gene=='Izumo1r','FR4 (Izumo1r)',m$gene)
m$included <- m$detected
excluded <- m$gene[!m$included]
m <- m[m$included,]
fits <- c('Training fit\n(training data)','Projection\n(IGT97-104)')
long <- rbind(data.frame(gene=m$gene,label=m$label,group=m$group,fit=fits[1],ratio=m$training_ratio),
 data.frame(gene=m$gene,label=m$label,group=m$group,fit=fits[2],ratio=m$ratio))
long$fit <- factor(long$fit,levels=fits)
long$panel <- factor(long$group,levels=groups,
 labels=sprintf('%s (n = %d)',groups,as.vector(table(factor(m$group,levels=groups)))))
stopifnot(all(is.finite(long$ratio)),max(long$ratio)<=1.2)
caption <- paste0('Training fit: published fit on ',format(run$training_n,big.mark=','),
 ' cells (80 batches); fitted residuals_sd^2 / centered sample variance of its input (Figure R1, K=0).\n',
 'Projection: the same ',run$n_factors,' gene loadings fixed, refit on the ',format(run$n_cells,big.mark=','),
 ' IGT97-104 cells; residual / test-data variance as in panel A.\n',
 'Genes detected in <1% of test cells excluded (',paste(excluded,collapse=', '),
 '). TCR constant-region genes are not among the ',format(run$n_genes,big.mark=','),' model genes.\n',
 'Boxes: median/IQR (whiskers 1.5 x IQR); points: genes. Ratios are descriptive, not an exact EBMF PVE decomposition.')
p <- ggplot(long,aes(fit,ratio))+geom_hline(yintercept=1,linetype=2,color='#555555')+
 geom_boxplot(aes(fill=fit),width=.4,outlier.shape=NA,alpha=.55)+
 geom_line(aes(group=gene),color='#7F868C',linewidth=.3,alpha=.7)+
 geom_point(size=1.5,alpha=.85)+
 ggrepel::geom_text_repel(data=long[long$fit==fits[2],],aes(label=label),size=2.6,direction='y',
  nudge_x=.45,hjust=0,segment.size=.2,segment.color='#9AA0A6',min.segment.length=0,box.padding=.12,
  max.overlaps=Inf,max.time=Inf,seed=1)+
 facet_wrap(~panel)+
 scale_fill_manual(values=c('#A0A5AB','#286DA8'))+
 scale_x_discrete(expand=expansion(add=c(.5,1)))+
 scale_y_continuous(breaks=seq(0,1.2,.2),limits=c(0,1.2),expand=expansion(mult=c(.01,.02)))+
 labs(title='Variance remaining for classic T-cell marker genes and transcription factors',
  subtitle='Residual variance / gene variance in the data each fit is evaluated on; lines join the same gene',
  x=NULL,y='Residual variance / data variance',caption=caption)+
 theme_bw(base_size=12)+theme(legend.position='none',panel.grid.minor=element_blank(),
  plot.title=element_text(face='bold'),plot.caption=element_text(hjust=0,size=9),strip.text=element_text(size=11))
ggsave(file.path(assets, "r2b.pdf"),p,width=11,height=8)

# --- doc:r2c ---
# The selected sample contains the original 407 cells per group, in display
# order (lineage, cluster, dominant GP, then decreasing dominant loading).
sample <- read.csv(file.path(inputs, "structure-sample.csv.gz"))
sel <- read.csv(file.path(inputs, "lineage_gp_selection.csv"))
A <- as.matrix(sample[sel$gp])
rownames(A) <- as.character(seq_len(nrow(A)))
A <- sweep(A, 2, apply(A, 2, max), "/")
groups <- factor(sample$level1, levels = unique(sample$level1))
n <- as.integer(table(groups)[1])
stopifnot(all(table(groups) == n))
ord <- seq_len(nrow(A))
colnames(A) <- sprintf('%s (%s)',sel$gp,sel$lineage)
p <- structure_plot(A,topics=colnames(A),grouping=groups,loadings_order=ord,gap=20,
 colors=sel$color,ggplot_call=rasterized_structure_plot_call)+
 labs(title='Lineage-defining GPs (Figure 3B) in projected IGT97-104 cells',
  subtitle=sprintf('%d randomly sampled cells per lineage (%s of %s projected cells)',n,
   format(nrow(A),big.mark=','),format(run$n_cells,big.mark=',')),
  y='Max-normalized GP loading',fill='',
  caption=paste0('Cell loadings from the fixed-F projection, fitted on all IGT97-104 cells. DP (2 cells), thymocyte and unclear excluded; nonT retained.\n',
   'Each GP divided by its maximum over the sampled cells; stacks are not row-normalized and can exceed 1.\n',
   'Within lineage: ordered by annotated cluster, then dominant GP and its loading. Sampling seed 20260914.\n',
   'Projection: ',status,'.'))+
 theme(legend.position='bottom',legend.margin=margin(b=8),axis.text.x=element_text(size=11),
  plot.title=element_text(face='bold'),plot.caption=element_text(size=9,hjust=0))+
 guides(fill=guide_legend(nrow=1))
ggsave(file.path(assets, "r2c.pdf"),p,width=14,height=6.3)

# --- doc:r2d ---
cut <- 0.8
res <- read.csv(file.path(inputs, "heldout-auc.csv"))
x <- subset(res, dimension == "cluster" & training_max_auc >= cut)
x$zero <- x$test_nonzero_fraction==0
x$text <- sprintf('%s (%s)',x$gp,x$training_category)
act <- x[!x$zero,]
p <- ggplot(x,aes(training_max_auc,test_auc_same_category))+
 geom_abline(slope=1,intercept=0,linetype=2,color='#555555')+
 geom_hline(yintercept=cut,linetype='dotted',color='#999999')+
 geom_point(data=act,color='#286DA8',size=2,alpha=.85)+
 geom_point(data=x[x$zero,],color='#7F868C',shape=4,size=2)+
 geom_text_repel(aes(label=text),color='#333333',size=2.4,min.segment.length=0,seed=1,max.overlaps=Inf,max.time=Inf,
  segment.size=.2,segment.alpha=.6,box.padding=.25,point.padding=.1)+
 scale_x_continuous(limits=c(cut,1))+
 labs(title='Cluster-predictive GPs in projected IGT97-104 cells',
  subtitle=sprintf('%d GPs with training max AUC >= %.1f over %d level-2 clusters shared by both data sets\nMedian AUC %.3f (training) vs %.3f (test); %d of %d at or above %.1f in test',
   nrow(x),cut,x$n_shared_categories[1],median(act$training_max_auc),median(act$test_auc_same_category),
   sum(act$test_auc_same_category>=cut),nrow(act),cut),
  x='Training max AUC (best cluster)',y='Test AUC for the same GP and cluster',
  caption=sprintf('Label: GP (cluster with the highest training AUC).\nCrosses: %d GPs zero in every test cell (AUC 0.5 by construction); medians exclude them.',sum(x$zero)))+
 theme_bw(base_size=12)+theme(panel.grid.minor=element_blank(),
  plot.title=element_text(face='bold'),plot.caption=element_text(hjust=0,size=9))
ggsave(file.path(assets, "r2d.pdf"),p,width=9,height=9)

# --- doc:r2e ---
d <- read.csv(file.path(inputs, "reconstruction.csv.gz"))
d$ratio <- d$centred_resid_var / d$data_var
d$dataset <- factor(d$dataset, unique(d$dataset))
tests <- setdiff(levels(d$dataset), 'Training (IGT1-96)')
common <- Reduce(intersect, split(d$gene, d$dataset))
det <- Reduce(intersect, lapply(tests, function(s) d$gene[d$dataset == s & d$detect >= .01]))
# Top 1,000 genes by training data variance among the genes present in every dataset.
trv <- d[d$dataset == 'Training (IGT1-96)' & d$gene %in% common, ]
top <- head(trv$gene[order(-trv$data_var)], 1000)
dcol <- setNames(c("#6b6b6b", "#2a78d6", "#eb6834"), levels(d$dataset))
sets <- list(top = top, detected = intersect(det, common))
g2 <- rbind(data.frame(d[d$gene %in% sets$top, ], set = sprintf('Top %d genes by training variance', length(sets$top))),
            data.frame(d[d$gene %in% sets$detected, ], set = sprintf('%d genes detected in >= 1%% of cells in every test dataset', length(sets$detected))))
g2$set <- factor(g2$set, unique(g2$set))
fl <- 1e-3
g2$explained <- 1 - g2$ratio
g2$y <- pmax(g2$explained, fl)
ne <- do.call(rbind, lapply(split(g2, list(g2$dataset, g2$set), drop = TRUE), function(x) data.frame(
  dataset = x$dataset[1], set = x$set[1], median = median(x$explained), n_ge_0.3 = sum(x$explained >= .3),
  n_ge_0.1 = sum(x$explained >= .1), n_floor = sum(x$explained <= fl), n = nrow(x))))
pe <- ggplot(g2, aes(dataset, y, colour = dataset)) +
  geom_hline(yintercept = c(.1, .3), colour = 'grey80', linewidth = .3) +
  geom_boxplot(width = .55, outlier.size = .35) +
  geom_text(data = ne, aes(y = 1.6, label = sprintf('>= 0.3: %d\n>= 0.1: %d', n_ge_0.3, n_ge_0.1)), size = 2.5,
            colour = 'grey20', lineheight = .9) +
  geom_text(data = ne, aes(y = fl * .62, label = sprintf('<= 0.001: %d', n_floor)), size = 2.5, colour = 'grey35') +
  geom_text(data = ne, aes(y = median, label = sprintf('%.3f', median)), nudge_x = .38, hjust = 0, size = 2.5, colour = 'grey20') +
  facet_wrap(~set, ncol = 2) + scale_x_discrete(expand = expansion(add = c(.6, 1))) +
  scale_y_log10(breaks = c(.001, .003, .01, .03, .1, .3, 1), labels = c('<= 0.001', '0.003', '0.01', '0.03', '0.1', '0.3', '1')) +
  coord_cartesian(ylim = c(fl * .5, 2.2)) + scale_colour_manual(values = dcol, guide = 'none') +
  labs(x = NULL, y = 'Fraction of variance explained by the GPs (log scale)',
       subtitle = paste0('Fixed-F EBMF on original counts (training: the GP fit). 1 - var(Y - LF\') / var(Y) per gene;\n',
                         'counts of genes explained >= 0.3 and >= 0.1 above each box; median to the right')) +
  theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(assets, "r2e.pdf"), pe, width = 7.5, height = 4.8)
