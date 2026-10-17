# set up full SCE object with all cluster labels, UMAPs

# Load SCE
require(HDF5Array)
require(SingleCellExperiment)
sce <- loadHDF5SummarizedExperiment('data/combined8reclus/')


###############################
# EDIT EPITHELIAL ANNOTATIONS #
###############################
anno <- read.csv('data/umap_epi_coordinates.csv', row.names = 1)
anno$epi.clus.named[anno$epi.clus.named == 'OtherEpi-E9'] <- 'Airway-E9'
anno$celltype <- gsub('-E[0-9]+$','',anno$epi.clus.named)

#######################
# ADD EPITHELIAL DATA #
#######################
anno <- anno[match(colnames(sce), rownames(anno)), ]
# check
all(rownames(anno)[!is.na(anno$UMAP1)] == colnames(sce)[!is.na(anno$UMAP1)])
# clusters
sce$clus.epi <- anno$epi.clus
sce$clus.epi.named <- anno$epi.clus.named
sce$celltype <- anno$celltype
# umap
rownames(anno) <- colnames(sce)
reducedDim(sce,'umap.epi') <- anno[,c('UMAP1','UMAP2')]
rm(anno)
#######################


################################
# EDIT MESENCHYMAL ANNOTATIONS #
################################
anno <- read.csv('data/umap_mes_coordinates.csv', row.names = 1)
anno$celltype <- gsub('-M[0-9]+$','',anno$mes.clus.named)
anno$celltype[anno$celltype %in% c('DFB','LFB','MFB','MFB/LFB','Other_mes')] <- 'FIB'
anno$celltype[anno$celltype == 'MC'] <- 'Meso'

########################
# ADD MESENCHYMAL DATA #
########################
anno <- anno[match(colnames(sce), rownames(anno)), ]
# check
all(rownames(anno)[!is.na(anno$UMAP1)] == colnames(sce)[!is.na(anno$UMAP1)])
# clusters
sce$clus.mes <- anno$mes.clus
sce$clus.mes.named <- anno$mes.clus.named
sce$celltype[!is.na(anno$celltype)] <- anno$celltype[!is.na(anno$celltype)]
# umap
rownames(anno) <- colnames(sce)
reducedDim(sce,'umap.mes') <- anno[,c('UMAP1','UMAP2')]
rm(anno)
#######################


################################
# EDIT ENDOTHELIAL ANNOTATIONS #
################################
anno <- readRDS('data/endothelialANNO.rds')
anno <- data.frame(clus.endo = anno$clus.endo, UMAP1 = anno$umap2.endo[,1], UMAP2 = anno$umap2.endo[,2])
clusnames <- rep('OtherEndo', nrow(anno))
clusnames[anno$clus.endo %in% c('endo1')] <- 'gCAP'
clusnames[anno$clus.endo %in% c('endo2','endo4')] <- 'aCAP'
clusnames[anno$clus.endo %in% c('endo7')] <- 'Artery'
clusnames[anno$clus.endo %in% c('endo8')] <- 'Vein'
clusnames[anno$clus.endo %in% c('endo9')] <- 'Lymph'
anno$clus.endo.named <- paste0(clusnames, '-', anno$clus.endo)
anno$celltype <- gsub('-endo[0-9]+$','',anno$clus.endo.named)
rm(clusnames)

########################
# ADD ENDOTHELIAL DATA #
########################
anno <- anno[match(colnames(sce), rownames(anno)), ]
# check
all(rownames(anno)[!is.na(anno$UMAP1)] == colnames(sce)[!is.na(anno$UMAP1)])
# clusters
sce$clus.endo <- anno$clus.endo
sce$clus.endo.named <- anno$clus.endo.named
sce$celltype[!is.na(anno$celltype)] <- anno$celltype[!is.na(anno$celltype)]
# umap
rownames(anno) <- colnames(sce)
reducedDim(sce,'umap.endo') <- anno[,c('UMAP1','UMAP2')]
rm(anno)
#######################


###########################
# EDIT IMMUNE ANNOTATIONS #
###########################
anno <- readRDS('data/immuneANNO.rds')
anno <- data.frame(clus.imm = anno$clus.imm, UMAP1 = anno$umap2.imm[,1], UMAP2 = anno$umap2.imm[,2])
clusnames <- rep('Immune', nrow(anno))
anno$clus.imm.named <- paste0(clusnames, '-', anno$clus.imm)
anno$celltype <- clusnames
rm(clusnames)

###################
# ADD IMMUNE DATA #
###################
anno <- anno[match(colnames(sce), rownames(anno)), ]
# check
all(rownames(anno)[!is.na(anno$UMAP1)] == colnames(sce)[!is.na(anno$UMAP1)])
# clusters
sce$clus.imm <- anno$clus.imm
sce$clus.imm.named <- anno$clus.imm.named
sce$celltype[!is.na(anno$celltype)] <- anno$celltype[!is.na(anno$celltype)]
# umap
rownames(anno) <- colnames(sce)
reducedDim(sce,'umap.imm') <- anno[,c('UMAP1','UMAP2')]
rm(anno)
#######################







##########
# CHECKS #
##########

# plot(reducedDim(sce,'umap.epi'),asp=1,col=colorby(sce$clus.epi.named))
# labelby(reducedDim(sce,'umap.epi'), sce$clus.epi.named)
# 
# plot(reducedDim(sce,'umap.mes'),asp=1,col=colorby(sce$clus.mes.named))
# labelby(reducedDim(sce,'umap.mes'), sce$clus.mes.named)
# 
# plot(reducedDim(sce,'umap.endo'),asp=1,col=colorby(sce$clus.endo.named))
# labelby(reducedDim(sce,'umap.endo'), sce$clus.endo.named)
# 
# plot(reducedDim(sce,'umap.imm'),asp=1,col=colorby(sce$clus.imm.named))
# labelby(reducedDim(sce,'umap.imm'), sce$clus.imm.named)
# 
# plot(reducedDim(sce,'umap'),asp=1,col=colorby(sce$celltype))
# labelby(reducedDim(sce,'umap'), sce$celltype)

# # Epithelial checks
# anno <- read.csv('data/umap_epi_coordinates.csv', row.names = 1)
# all(colnames(sce)[!is.na(sce$clus.epi)] %in% rownames(anno))
# all(rownames(anno) %in% colnames(sce)[!is.na(sce$clus.epi)])
# all(rownames(anno) %in% colnames(sce)[!is.na(sce$clus.epi.named)])
# all(rownames(anno) %in% colnames(sce)[!is.na(reducedDim(sce,'umap.epi'))])
# 
# # Mesenchymal checks
# anno <- read.csv('data/umap_mes_coordinates.csv', row.names = 1)
# all(colnames(sce)[!is.na(sce$clus.mes)] %in% rownames(anno))
# all(rownames(anno) %in% colnames(sce)[!is.na(sce$clus.mes)])
# all(rownames(anno) %in% colnames(sce)[!is.na(sce$clus.mes.named)])
# all(rownames(anno) %in% colnames(sce)[!is.na(reducedDim(sce,'umap.mes'))])
# 
# # Endothelial checks
# anno <- readRDS('data/endothelialANNO.rds')
# all(colnames(sce)[!is.na(sce$clus.endo)] %in% rownames(anno$umap2.endo))
# all(rownames(anno$umap2.endo) %in% colnames(sce)[!is.na(sce$clus.endo)])
# all(rownames(anno$umap2.endo) %in% colnames(sce)[!is.na(sce$clus.endo.named)])
# all(rownames(anno$umap2.endo) %in% colnames(sce)[!is.na(reducedDim(sce,'umap.endo'))])
# 
# # Immune checks
# anno <- readRDS('data/immuneANNO.rds')
# all(colnames(sce)[!is.na(sce$clus.imm)] %in% rownames(anno$umap2.imm))
# all(rownames(anno$umap2.imm) %in% colnames(sce)[!is.na(sce$clus.imm)])
# all(rownames(anno$umap2.imm) %in% colnames(sce)[!is.na(sce$clus.imm.named)])
# all(rownames(anno$umap2.imm) %in% colnames(sce)[!is.na(reducedDim(sce,'umap.imm'))])



saveHDF5SummarizedExperiment(sce, dir='data/fullSCE')

