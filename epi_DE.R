require(scran)
require(scater)
require(scrapper)
################
# LOAD / RESET Epithelial SCE
################
require(HDF5Array)
require(SingleCellExperiment)
sce <- loadHDF5SummarizedExperiment('data/combined8reclus/')
sce <- sce[ ,which(sce$leiden.r1 %in% c(2,14,21,22,32,33,35))]
anno <- read.csv('data/umap_epi_coordinates.csv', row.names = 1)
sce <- sce[, match(rownames(anno), colnames(sce))]
all(colnames(sce) == rownames(anno)) # check
sce$clus.epi <- anno$epi.clus
reducedDim(sce,'umap.epi') <- anno[,c('UMAP1','UMAP2')]
sce$clus.epi.named <- anno$epi.clus.named
rm(anno)
###############
# add logcounts
sce <- logNormCounts(sce)


# get L/R data from CellChat
load('data/CellChatDB.mouse.rda')
db <- CellChatDB.mouse; rm(CellChatDB.mouse)
# db$interaction lists ligand/receptor pairs
# db$geneInfo lists gene Symbol and Synonym (alt. name)

# get list of RECEPTORS
receptors <- unique(c(db$interaction$receptor,
                      db$geneInfo$Synonym[db$geneInfo$Symbol %in% db$interaction$receptor],
                      db$geneInfo$Symbol[db$geneInfo$Synonym %in% db$interaction$receptor]))

# Differential Expression
# E3 vs. E1+E2
sub <- sce[, sce$clus.epi %in% c('E1','E2','E3')]

de <- scran::scoreMarkers(sub, groups = sub$clus.epi, block = sub$sample, assay.type = 'logcounts')
de <- de$E3
de$adj.mean.AUC <- de$mean.AUC
de$adj.mean.AUC[de$mean.AUC < .5] <- 1 - de$mean.AUC[de$mean.AUC < .5]
de$receptor <- rownames(de) %in% receptors

# Violin plots
plotExpression(sub, exprs_values = "logcounts",
               features = head(rownames(de[order(de$mean.AUC, decreasing = TRUE), ])), 
               x="condition", colour_by="condition")

plotExpression(sub, exprs_values = "logcounts",
               features = head(rownames(de[order(de$mean.AUC, decreasing = FALSE), ])), 
               x="clus.epi", colour_by="clus.epi")

# receptors only
plotExpression(sub, exprs_values = "logcounts",
               features = head(rownames(de[de$receptor, ][order(de$mean.AUC[de$receptor], decreasing = FALSE), ])), 
               x="clus.epi", colour_by="clus.epi")



# "Volcano" plot
plot(de$mean.logFC.cohen, de$mean.AUC, cex=.5, col=rgb(0,0,0,.5))
# points(de$mean.logFC.cohen[de$receptor], de$mean.AUC[de$receptor], cex=.75, col=2)
abline(v=0,lty=2,col='grey'); abline(h=.5, lty=2,col='grey')
text(de$mean.logFC.cohen, de$mean.AUC, labels = rownames(de), cex=.5)

plot(de$mean.logFC.cohen, de$adj.mean.AUC, cex=.5)
# points(de$mean.logFC.cohen[de$receptor], de$adj.mean.AUC[de$receptor], cex=.75, col=2)
abline(v=0,lty=2,col='grey'); abline(h=.5, lty=2,col='grey')
# text(de$mean.logFC.cohen, de$adj.mean.AUC, labels = rownames(de), cex=.5)






##################
# OLD SEURAT WAY #
##################

# DE between E4 and other AT2s
#  - what is E4?

##################
# MAKE SEURAT OBJECT
##################
require(Seurat); require(Matrix)
x <- sce
assayNames(x)[2] <- 'logcounts'
assay(x,'counts') <- realize(assay(x,'counts'))
assay(x,'counts') <- as(assay(x,'counts'), 'dgCMatrix')
assay(x,'logcounts') <- realize(assay(x,'logcounts'))
assay(x,'logcounts') <- as(assay(x,'logcounts'), 'dgCMatrix')
so <- as.Seurat(x)
rm(x)

###################
# DIFFERENTIAL EXPRESSION
###################
e4de <- FindMarkers(so, test.use = 'negbinom',
                    ident.1 = colnames(sce)[which(sce$clus.epi == 'E4')],
                    ident.2 = colnames(sce)[which(sce$clus.epi %in% c('E1','E2'))])
e4de$p_val_adj[e4de$p_val_adj == 0] <- min(e4de$p_val_adj[e4de$p_val_adj != 0]) / 2

# volcano
plot(e4de$avg_log2FC, -log10(e4de$p_val_adj))

tolabel <- which(e4de$avg_log2FC > 15 |
                   -log10(e4de$p_val_adj) > 70 |
                   e4de$avg_log2FC < -19 |
                   (-log10(e4de$p_val_adj) > 40 & e4de$avg_log2FC < -10)
)

plot(e4de$avg_log2FC, -log10(e4de$p_val_adj),
     col = rgb((e4de$p_val_adj < .01)/1.5, (abs(e4de$avg_log2FC) > 1)/1.5, 0,.25))
abline(v=0, lty=2)
text(e4de$avg_log2FC[tolabel], -log10(e4de$p_val_adj)[tolabel], rownames(e4de)[tolabel], cex=.75)

text(e4de$avg_log2FC, -log10(e4de$p_val_adj), rownames(e4de), cex=.5)








hornsde <- FindMarkers(so, test.use = 'negbinom',
                    ident.1 = colnames(sce)[which(sce$clus.epi == 'E5')],
                    ident.2 = colnames(sce)[which(sce$clus.epi == 'E6')])
hornsde$p_val_adj[hornsde$p_val_adj == 0] <- min(hornsde$p_val_adj[hornsde$p_val_adj != 0]) / 2


plot(hornsde$avg_log2FC, -log10(hornsde$p_val_adj),
     col = rgb((hornsde$p_val_adj < .01)/1.5, (abs(hornsde$avg_log2FC) > 1)/1.5, 0,.25))
abline(v=0, lty=2)
text(hornsde$avg_log2FC, -log10(hornsde$p_val_adj), rownames(hornsde), cex=.5)





at2de <- FindMarkers(so, test.use = 'negbinom',
                    ident.1 = colnames(sce)[which(sce$clus.epi == 'E3')],
                    ident.2 = colnames(sce)[which(sce$clus.epi %in% c('E1','E2'))])
at2de$p_val_adj[at2de$p_val_adj == 0] <- min(at2de$p_val_adj[at2de$p_val_adj != 0]) / 2

plot(at2de$avg_log2FC, -log10(at2de$p_val_adj),
     col = rgb((at2de$p_val_adj < .01)/1.5, (abs(at2de$avg_log2FC) > 1)/1.5, 0,.25))
abline(v=0, lty=2)
text(at2de$avg_log2FC, -log10(at2de$p_val_adj), rownames(at2de), cex=.5)

plot(-log10(at2de$p_val_adj), at2de$avg_log2FC,
     col = rgb((at2de$p_val_adj < .01)/1.5, (abs(at2de$avg_log2FC) > 1)/1.5, 0,.25))
abline(h=0, lty=2)
text(-log10(at2de$p_val_adj), at2de$avg_log2FC, rownames(at2de), cex=.5)







################
# GENE ONTOLOGY ANALYSIS
################
### functions
require(topGO)
require(limma)
addEntrezIDs <- function(df){
  require(org.Mm.eg.db)
  anno <- AnnotationDbi::select(org.Mm.eg.db, keys=rownames(df), 
                 columns="ENTREZID", keytype="SYMBOL")
  stopifnot(all(rownames(df)==anno$SYMBOL))
  df$Entrez <- anno$ENTREZID
  df
}
topTerms <- function(res){
  stopifnot(any(c('Pathway','Term') %in% names(res)))
  type <- c('Pathway','Term')[which.max(c('Pathway','Term') %in% names(res))]
  ind <- which(res$p.adj < .05)
  if(length(ind)==0){
    ind <- 1:10
  }
  return(res[ind, ])
}
topTermsPlot <- function(res, topn = 10, ...){
  stopifnot(any(c('Pathway','Term') %in% names(res)))
  type <- c('Pathway','Term')[which.max(c('Pathway','Term') %in% names(res))]
  df <- res[topn:1, ]
  barplot(-log10(df$P.DE), horiz = TRUE, 
          xlab = '-log10 P-val', ylab = type, ...)
  t.x <- -log10(df$P.DE[nrow(df)])
  t.y <- seq(0.7, 0.7+1.2*(topn - 1), by = 1.2)
  text(t.x,t.y, df[[type]], pos = 2, cex=.8)
}



### Set comparison
de <- at2de
### e4de, hornsde, at2de

de <- addEntrezIDs(de)
univ <- select(org.Mm.eg.db, keys=rownames(sce), 
               columns="ENTREZID", keytype="SYMBOL")$ENTREZID

# *** split into up/down
deUP <- de[de$avg_log2FC > 0 & de$p_val_adj < .05, ]
deDN <- de[de$avg_log2FC < 0 & de$p_val_adj < .05, ]

# GO terms
goUP <- goana(deUP$Entrez, universe = univ, species = "Mm")
goUP <- goUP[order(goUP$P.DE), ]
goUP$p.adj <- p.adjust(goUP$P.DE, method = 'fdr')
goDN <- goana(deDN$Entrez, universe = univ, species = "Mm")
goDN <- goDN[order(goDN$P.DE), ]
goDN$p.adj <- p.adjust(goDN$P.DE, method = 'fdr')

topTerms(goUP)
topTerms(goDN)

topTermsPlot(goUP, main='Up in E3')
topTermsPlot(goDN, main='Down in E3')

# KEGG pathways
goUP <- kegga(deUP$Entrez, universe = univ, species = "Mm")
goUP <- goUP[order(goUP$P.DE), ]
goUP$p.adj <- p.adjust(goUP$P.DE, method = 'fdr')
goDN <- kegga(deDN$Entrez, universe = univ, species = "Mm")
goDN <- goDN[order(goDN$P.DE), ]
goDN$p.adj <- p.adjust(goDN$P.DE, method = 'fdr')



# E4 is not noticeably lower quality
# boxplot(sce$nCount_RNA ~ sce$clus.epi, log='y')
# boxplot(sce$nFeature_RNA ~ sce$clus.epi, log='y')



#############
# FORBIDDEN #
#############

# within cell types (AT1,AT2), do DE between conditions

celltype <- 'AT2'

sub <- sce[, grep(paste0('^',celltype,'-E.*'), sce$clus.epi.named)]

de <- scran::scoreMarkers(sub, groups = sub$condition, assay.type = 'logcounts')
de <- de$HO85
de$adj.mean.AUC <- de$mean.AUC
de$adj.mean.AUC[de$mean.AUC < .5] <- 1 - de$mean.AUC[de$mean.AUC < .5]
de$receptor <- rownames(de) %in% receptors

# "Volcano" plot
plot(de$mean.logFC.cohen, de$mean.AUC, cex=.5, col=rgb(0,0,0,.1))
# points(de$mean.logFC.cohen[de$ligand], de$mean.AUC[de$ligand], cex=.75, col=2)
abline(v=0,lty=2,col='grey'); abline(h=-.5, lty=2,col='grey')
text(de$mean.logFC.cohen, de$mean.AUC, labels = rownames(de), cex=.5)
points(de$mean.logFC.cohen[de$ligand], de$mean.AUC[de$ligand], cex=.75, col=2)
text(de$mean.logFC.cohen[de$ligand], de$mean.AUC[de$ligand], labels = rownames(de)[de$ligand], cex=.5, col=2)


# lists of up- and down-regulated genes in hyperoxia for AT2 cells
de <- de[order(de$mean.AUC, decreasing = TRUE), ]
head(de, n=10)
tail(de, n=10)


################
################

################
# LOAD / RESET Epithelial SCE from fullSCE
################
require(HDF5Array)
require(SingleCellExperiment)
sce <- loadHDF5SummarizedExperiment('data/fullSCE/')
sce <- sce[ ,which(!is.na(sce$clus.epi))]
################
################
# add logcounts
sce <- logNormCounts(sce)


# get marker genes for each cluster
de <- scran::scoreMarkers(sce, groups = sce$clus.epi, block = sce$sample, assay.type = 'logcounts')

# get top 10 marker genes per cluster
genes <- NULL
for(i in seq_along(de)){
  d <- de[[i]]
  d <- d[order(d$mean.AUC, decreasing = TRUE), ]
  genes <- c(genes, rownames(d)[1:10])
}
genes <- unique(genes)

# dot plot - top 10 markers per cluster
require(scDotPlot)
png("~/Desktop/dots.png", width = 1000, height = 3200, res=200)
scDotPlot(sce, features = genes, group = 'clus.epi.named')
dev.off()



# AT2 Pathway analysis
sub <- sce[, sce$clus.epi %in% c('E1','E2','E3')]
de <- scran::scoreMarkers(sub, groups = sub$clus.epi, block = sub$sample, assay.type = 'logcounts')
de <- de$E3
de$adj.mean.AUC <- de$mean.AUC
de$adj.mean.AUC[de$mean.AUC < .5] <- 1 - de$mean.AUC[de$mean.AUC < .5]
# add names
de <- addEntrezIDs(de)
# define "universe"
univ <- AnnotationDbi::select(org.Mm.eg.db, keys=rownames(sce), 
               columns="ENTREZID", keytype="SYMBOL")$ENTREZID

# *** split into up/down
deUP <- de[de$mean.AUC > .55, ]
deDN <- de[de$mean.AUC < .45, ]

# GO terms
goUP <- goana(deUP$Entrez, universe = univ, species = "Mm")
goUP <- goUP[order(goUP$P.DE), ]
goUP$p.adj <- p.adjust(goUP$P.DE, method = 'fdr')
goDN <- goana(deDN$Entrez, universe = univ, species = "Mm")
goDN <- goDN[order(goDN$P.DE), ]
goDN$p.adj <- p.adjust(goDN$P.DE, method = 'fdr')

topTerms(goUP)
topTerms(goDN)
topTermsPlot(goUP, main='Up in E3')
topTermsPlot(goDN, main='Down in E3')

# KEGG pathways
goUP <- kegga(deUP$Entrez, universe = univ, species = "Mm")
goUP <- goUP[order(goUP$P.DE), ]
goUP$p.adj <- p.adjust(goUP$P.DE, method = 'fdr')
goDN <- kegga(deDN$Entrez, universe = univ, species = "Mm")
goDN <- goDN[order(goDN$P.DE), ]
goDN$p.adj <- p.adjust(goDN$P.DE, method = 'fdr')

topTerms(goUP)
topTerms(goDN)
topTermsPlot(goUP, main='Up in E3')
topTermsPlot(goDN, main='Down in E3')


# "Volcano" plot
plot(de$mean.logFC.cohen, de$mean.AUC, cex=.5, col=rgb(0,0,0,0))
# points(de$mean.logFC.cohen[de$receptor], de$mean.AUC[de$receptor], cex=.75, col=2)
abline(v=0,lty=2,col='grey'); abline(h=.5, lty=2,col='grey')
text(de$mean.logFC.cohen, de$mean.AUC, labels = rownames(de), cex=.5)

plot(de$mean.logFC.cohen, de$adj.mean.AUC, cex=.5)
# points(de$mean.logFC.cohen[de$receptor], de$adj.mean.AUC[de$receptor], cex=.75, col=2)
abline(v=0,lty=2,col='grey'); abline(h=.5, lty=2,col='grey')
# text(de$mean.logFC.cohen, de$adj.mean.AUC, labels = rownames(de), cex=.5)

