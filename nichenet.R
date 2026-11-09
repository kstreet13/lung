################
# LOAD / RESET full data from fullSCE
################
require(HDF5Array)
require(SingleCellExperiment)
sce <- loadHDF5SummarizedExperiment('data/fullSCE/')
################
################
# add logcounts
sce <- logNormCounts(sce)


require(nichenetr)


gene <- 'Lyz2' # 'Ctgf'
plot(reducedDim(sce,'umap.epi'), asp=1, col='grey90', main=gene, cex=.5)
ind <- which(assay(sce,'counts')[gene,]>0)
points(reducedDim(sce,'umap.epi')[ind,],
       col=colorby(assay(sce,'logcounts')[gene,],
                 colors = c('grey90','darkgreen','blue','darkblue'))[ind],
     cex=.5)


boxplot(assay(sce,'logcounts')[gene,] ~ sce$celltype, las=2)



