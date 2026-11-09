require(SingleCellExperiment)
require(HDF5Array)
require(RColorBrewer)

############
# FIGURE 1 #
############
sce <- loadHDF5SummarizedExperiment('data/fullSCE/')
require(scuttle)
sce <- logNormCounts(sce)

# set up colors
cv <- rep('grey80', ncol(sce))
# endothelial
ind <- which(!is.na(sce$clus.endo))
cv[ind] <- colorby(as.character(sce$leiden.r1[ind]), colors = brewer.pal(9,'Greens')[-c(1,2)])
# epithelial
ind <- which(!is.na(sce$clus.epi))
cv[ind] <- colorby(as.character(sce$leiden.r1[ind]), colors = brewer.pal(9,'Purples')[-c(1,2)])
# mesenchymal
ind <- which(!is.na(sce$clus.mes))
cv[ind] <- colorby(as.character(sce$leiden.r1[ind]), colors = brewer.pal(9,'Blues')[-c(1,2)])
# immune
ind <- which(!is.na(sce$clus.imm))
cv[ind] <- colorby(as.character(sce$leiden.r1[ind]), colors = brewer.pal(9,'Reds')[-c(1,2)])


plot(reducedDim(sce,'umap'), asp=1, col=cv, cex=.25)

# helper
plot(reducedDim(sce,'umap'), asp=1, col=colorby(sce$clus.imm), cex=.25)
labelby(reducedDim(sce,'umap'), sce$clus.imm)


# MARKER GENES
gene <- 'App'
#png("~/Desktop/dots.png", width = 600, height = 600, res=200)
par(mar=c(.5,.5,.5,.5))
plot(reducedDim(sce,'umap'), asp=1, col = 'grey90', cex=.25, pch=16, axes=FALSE)
ind <- which(assay(sce,'counts')[gene,] > 0)
points(reducedDim(sce,'umap')[ind,], cex=.25, pch=16,
       col=colorby(c(0,assay(sce,'logcounts')[gene,ind]),
                   colors = c('grey90','cornflowerblue','darkblue','purple4'), alpha=.5)[-1])
box()
legend('topleft',title=gene,legend='',bty='n')
#dev.off()
par(mar=c(5,4,4,2)+.1)









