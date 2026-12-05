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


################
# MARKER GENES #
################
gene <- 'Nkx2-1'

png("~/Desktop/nkx.png", width = 700, height = 600, res=300)
layout(matrix(c(1,1,1,1,1,1,2),nrow=1))
par(mar=c(.5,.5,.5,.5))
plot(reducedDim(sce,'umap'), asp=1, col = 'grey90', cex=.25, pch=16, axes=FALSE)
ind <- which(assay(sce,'counts')[gene,] > 0)
points(reducedDim(sce,'umap')[ind,], cex=.25, pch=16,
       col=colorby(c(0,assay(sce,'logcounts')[gene,ind]),
                   colors = c('grey90','cornflowerblue','darkblue','purple4'), alpha=.5)[-1])
box()
# gene name
legend('topleft',title=gene,legend='',bty='n')
# legend
par(mar=c(0,0,0,0))
plot(0:1,0:1, col='transparent',axes=FALSE,xlab='',ylab='')
li <- as.raster(matrix(colorby(seq(1,0,length.out=50), colors = c('grey90','cornflowerblue','darkblue','purple4')), ncol=1))
rasterImage(li, 0, .3, .2, .7)
# make nice intervals?
mx <- max(c(0,assay(sce,'logcounts')[gene,ind]))
text(c(.15,.15), c(.3,.3+.4*floor(mx)/mx), c(0, floor(mx)), pos=4, cex=.75)
dev.off()

# reset
layout(1)
par(mar=c(5,4,4,2)+.1)


#############
# RA vs. HO #
#############

# RA
png("~/Desktop/ra.png", width = 600, height = 600, res=300)
par(mar=c(.5,.5,.5,.5))
plot(reducedDim(sce,'umap'), asp=1, col = 'grey90', cex=.1, pch=16, axes=FALSE)
ind <- which(sce$condition == 'RA')
points(reducedDim(sce,'umap')[ind,], cex=.1, pch=16,
       col=alpha(4,.5))
box()
# gene name
legend('topleft',title='Room Air',legend='',bty='n',cex=.75)
dev.off()

# HO85
png("~/Desktop/ho85.png", width = 600, height = 600, res=300)
par(mar=c(.5,.5,.5,.5))
plot(reducedDim(sce,'umap'), asp=1, col = 'grey90', cex=.1, pch=16, axes=FALSE)
ind <- which(sce$condition == 'HO85')
points(reducedDim(sce,'umap')[ind,], cex=.1, pch=16,
       col=alpha(2,.5))
box()
# gene name
legend('topleft',title='Hyperoxia',legend='',bty='n',cex=.75)
dev.off()

# reset
layout(1)
par(mar=c(5,4,4,2)+.1)


############
# BARPLOTS #
############

# Epithelial, Mesenchymal, Endothelial, Immune
# after running update in immune.R
celltypeorder <- c('AT1','AT2','Airway',
                   'FIB','Pericyte','Meso','SM',
                   'aCAP','gCAP','Artery','Lymph','Vein','OtherEndo',
                   'Tcell','Bcell','Dendritic','Macrophage')
spc <- c(.8,.2,.2,
         .8,.2,.2,.2,
         .8,.2,.2,.2,.2,.2,
         .8,.2,.2,.2)

pcts <- sapply(celltypeorder, function(ct){
  ind <- which(sce$celltype == ct)
  m1 <- mean(sce$condition[ind] == 'RA')
  m2 <- 1-m1
  return(c(RA=m1,HO85=m2))
})
cts <- sapply(celltypeorder, function(ct){
  return(sum(sce$celltype == ct, na.rm = TRUE))
})


layout(matrix(c(1,1,2,2,2),ncol=1))

par(mar=c(.5,4,.5,.5))
barplot(cts, axisnames = FALSE, space = spc, las=2)

par(mar=c(5,4,.5,.5))
barplot(100*pcts, col=c(4,2), las=2, space = spc, cex.names = .8)
abline(h=50, col='grey50')
barplot(100*pcts, col=c(4,2), las=2, space = spc, add=TRUE, cex.names = .8)


# reset
layout(1)
par(mar=c(5,4,4,2)+.1)


