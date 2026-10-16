# *** AT1/2 "scores"
# *** make AT2->1 trajectory (or at least healthy lineage)

################
# LOAD / RESET Epithelial SCE
################
require(HDF5Array)
require(SingleCellExperiment)
sce <- loadHDF5SummarizedExperiment('data/combined8reclus/')
sce <- sce[ ,which(sce$leiden.r1 %in% c(2,14,21,22,32,33,35))]
epi <- read.csv('data/umap_epi_coordinates.csv', row.names = 1)
epi <- epi[match(colnames(sce), rownames(epi)), ]
all(colnames(sce)[!is.na(epi$UMAP1)] == rownames(epi)[!is.na(epi$UMAP1)]) # check
rownames(epi) <- colnames(sce)
sce$clus.epi <- epi$epi.clus.named
reducedDim(sce,'umap.epi') <- epi[,c('UMAP1','UMAP2')]
rm(epi)
################

plot(reducedDim(sce,'umap.epi'),asp=1,col=colorby(as.character(sce$clus.epi)))
#legendby(as.character(sce$clus.epi))
labelby(reducedDim(sce,'umap.epi'),as.character(sce$clus.epi))


##################
# SET UP MARKERS #
##################
markers <- list(
  AT1 = c('Ager','Rtkn2','Sema3b','Akap5','Cldn18','Emp2','Aqp5','Clic5','Msln','Lmo7','Hopx'),
  AT2 = c('Lamp3','Abca3','Kcnj15','Sftpa1','Lyz2','Lyz3','Lyz1','Sftpb','Sftpc','Slc34a2','Chi3l1'),
  ClubCil = c('Scgb1a1','Scgb3a2','Foxj1','Dynlrb2')#,
  #Other = c('Retnla')
)
markers$AT1 <- markers$AT1[markers$AT1 %in% rownames(sce)]
markers$AT2 <- markers$AT2[markers$AT2 %in% rownames(sce)]
markers$ClubCil <- markers$ClubCil[markers$ClubCil %in% rownames(sce)]


##################
# AT1/AT2 SCORES #
##################
require(Seurat)
so <- sce
assayNames(so)[2] <- 'logcounts'
assay(so,'counts') <- as(assay(so,'counts'), 'dgCMatrix')
assay(so,'logcounts') <- as.matrix(assay(so,'logcounts'))
so <- as.Seurat(so)
so <- AddModuleScore(so, features = markers, name = c('AT1_','AT2_','ClubCil'))
sce$AT1score <- so$AT1_1
sce$AT2score <- so$AT2_2
sce$ClubCilscore <- so$ClubCil3
rm(so)

layout(matrix(1:2,nrow=1))
plot(reducedDim(sce,'umap.epi'),asp=1,col=colorby(sce$AT1score, colors = c('grey90','red','darkred')), main = 'AT1 Score', cex=.5)
plot(reducedDim(sce,'umap.epi'),asp=1,col=colorby(sce$AT2score, colors = c('grey90','blue','darkblue')), main = 'AT2 Score', cex=.5)
layout(1)

# difference
plot(reducedDim(sce,'umap.epi'),asp=1,col=colorby(sce$AT2score-sce$AT1score, colors = c('darkred','red', 'grey90','blue','darkblue')), main = 'AT2 - AT1 Score')
ind <- sample(ncol(sce))
plot(reducedDim(sce,'umap.epi')[ind,],asp=1,col=colorby(sce$condition)[ind], main = 'Condition')
legendby(sce$condition)

# distributions
boxplot(sce$AT1score ~ sce$clus.epi)
boxplot(sce$AT2score ~ sce$clus.epi)



################
# GET EPITHELIAL PCA
################
anno <- readRDS('data/epithelialANNO.rds')
all(colnames(sce) == rownames(anno$pca.epi)) # check
reducedDim(sce,'pca.epi') <- anno$pca.epi
rm(anno)


options(rgl.useNULL = TRUE)
library(rgl)
options(rgl.printRglwidget = TRUE)

plot3d(reducedDim(sce,'pca.epi')[,1:3], col=colorby(as.character(sce$clus.epi)), aspect = 1)



# focused on healthy lineage
sub <- sce[, which(sce$clus.epi %in% c('AT2-E2','AT2-E1','AT2-E6','AT1-E8','AT1-E7'))]

require(BiocSingular)
pca <- runPCA(reducedDim(sub,'fastMNN'), rank = 50)
plot(pca$sdev^2) # non-linear: ~6

plot(pca$x,asp=1,col=colorby(as.character(sub$clus.epi)))
labelby(pca$x,as.character(sub$clus.epi))


plot3d(pca$x[,1:3], col=colorby(as.character(sub$clus.epi)), aspect = 1)


require(slingshot)
pto <- slingshot(pca$x[,1:5], sub$clus.epi, start.clus = 'AT2-E2', dist.method = 'mnn')
slingLineages(pto)


plot(pca$x[,1:2], asp=1, col = colorby(as.character(sub$clus.epi)))
lines(as.SlingshotDataSet(pto))


plot3d(pca$x[,1:3], col=colorby(as.character(sub$clus.epi)), aspect = 1)
crv <- slingCurves(pto)$Lineage1
lines3d(crv$s[crv$ord,1], crv$s[crv$ord,2], crv$s[crv$ord,3], lwd=5)

plot(sub$AT1score - sub$AT2score, slingPseudotime(pto)[,1], col = colorby(as.character(sub$clus.epi)),
     xlab = 'AT1score - AT2score', ylab='Pseudotime')


cor(sub$AT1score - sub$AT2score, slingPseudotime(pto)[,1])
cor(sub$AT1score - sub$AT2score, slingPseudotime(pto)[,1], method='spearman')



# marker x pseudotime
layout(matrix(1:9,nrow=3))
for(gene in markers$AT2){
  plot(slingPseudotime(pto)[,1], assay(sub,'binomial_deviance_residuals')[gene,],
       col = colorby(as.character(sub$clus.epi)),
       main = gene, ylab='')
}



