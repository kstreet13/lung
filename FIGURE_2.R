require(SingleCellExperiment)
require(HDF5Array)
require(RColorBrewer)

############
# FIGURE 2 #
############
sce <- loadHDF5SummarizedExperiment('data/fullSCE/')
require(scuttle)
sce <- logNormCounts(sce)
sub <- sce[, !is.na(sce$clus.epi)]
sub$clus.epi <- factor(sub$clus.epi,
                       levels = paste0('E',1:11))

#################################
# UMAP by CLUSTER and CONDITION #
#################################
# CLUSTER
#png("~/Desktop/clus.png", width = 600, height = 600, res=300)
layout(matrix(c(1,1,1,1,1,1,2),nrow=1))

par(mar=c(.5,.5,.5,.5))
plot(reducedDim(sub,'umap.epi'), asp=1,
     col = colorby(sub$clus.epi),
     cex=.25, pch=16, axes=FALSE)
box()

plot.new()
legendby(sub$clus.epi, pos = 'left')

dev.off()



###############
# SC DOT PLOT #
###############




##################
# AT1 and AT2 DE #
##################

library(scuttle)
library(DESeq2)

# Settings: replace with your labels
celltype_use <- "AT1"
reference_condition <- "RA"
test_condition <- "HO85"

min_cells <- 10L  # Minimum cells of this type per sample; adjust as needed

# 1. Subset to the cell type and conditions of interest
stopifnot(
  all(c("celltype", "condition", "sample") %in% colnames(colData(sce))),
  "counts" %in% assayNames(sce)
)

keep <- !is.na(sce$celltype) &
  sce$celltype == celltype_use &
  sce$condition %in% c(reference_condition, test_condition) &
  !is.na(sce$sample)

sce_sub <- sce[, keep]
if (ncol(sce_sub) == 0L) stop("No cells match the requested subset.")

# Each sample must belong to exactly one condition
sample_info <- unique(data.frame(
  sample = as.character(sce_sub$sample),
  condition = as.character(sce_sub$condition)
))

if (anyDuplicated(sample_info$sample)) {
  stop("Some sample IDs occur in multiple conditions; use unique sample IDs.")
}

# 2. Sum raw counts across cells within each sample
pb <- scuttle::aggregateAcrossCells(
  sce_sub,
  ids = S4Vectors::DataFrame(sample = as.character(sce_sub$sample)),
  use.assay.type = "counts",
  statistics = "sum"
)

# Remove samples with too few cells or no counts
pb <- pb[, pb$ncells >= min_cells & colSums(counts(pb)) > 0]
if (ncol(pb) == 0L) stop("No samples remain after filtering.")

# Align sample metadata with pseudobulk count columns
sample_data <- sample_info[
  match(as.character(pb$sample), sample_info$sample),
  , drop = FALSE
]
rownames(sample_data) <- sample_data$sample
sample_data$ncells <- pb$ncells
sample_data$condition <- factor(
  sample_data$condition,
  levels = c(reference_condition, test_condition)
)

pb_counts <- as.matrix(counts(pb))
colnames(pb_counts) <- rownames(sample_data)

# Inspect retained samples and replication
print(sample_data)
if (any(table(sample_data$condition) < 2L)) {
  stop("This workflow requires at least two biological samples per condition.")
}

# 3. Construct DESeq2 object and filter low-count genes
dds <- DESeqDataSetFromMatrix(
  countData = pb_counts,
  colData = sample_data,
  design = ~ condition
)

# Example filter: at least 5 counts in at least 2 samples
dds <- dds[rowSums(DESeq2::counts(dds) >= 5) >= 2, ]
if (nrow(dds) == 0L) stop("No genes remain after filtering.")

# 4. Fit model and extract treated versus control
dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c("condition", test_condition, reference_condition),
  alpha = 0.05
)

head(res)

plot(res_df$log2FoldChange, -log10(res_df$padj))




