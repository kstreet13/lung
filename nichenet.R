################
# LOAD / RESET full data from fullSCE
################
require(HDF5Array)
require(SingleCellExperiment)
sce <- loadHDF5SummarizedExperiment('data/fullSCE/')
################
################

# As output, NicheNet returns the ranking of ligands that best explain the CCC
# event of interest, as well as candidate target genes with high potential to be
# regulated by these ligands.

require(nichenetr)
library(tidyverse)

# Get Nichenet L/R/T networks
#if(organism == "mouse"){
# options(timeout=1000)
# lr_network <- readRDS(url("https://zenodo.org/record/7074291/files/lr_network_mouse_21122021.rds"))
# ligand_target_matrix <- readRDS(url("https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final_mouse.rds"))
# weighted_networks <- readRDS(url("https://zenodo.org/record/7074291/files/weighted_networks_nsga2r_final_mouse.rds"))
lr_network <- readRDS('data/nichenet/lr_network.rds')
ligand_target_matrix <- readRDS('data/nichenet/ligand_target_matrix.rds')
weighted_networks <- readRDS('data/nichenet/weighted_networks.rds')

lr_network <- lr_network |> distinct(from, to)

# update gene names
rowData(sce)$original_names <- rownames(sce)
rownames(sce) <- convert_alias_to_symbols(rownames(sce), 'mouse')

# my versions of nichenet functions
{
  get_expressed_genes_SCE <- function(celltype_oi, object, pct = 0.1){
    cutoff <- sum(object$celltype == celltype_oi, na.rm=TRUE) * pct
    out <- rownames(object)[
      rowSums(counts(object[,which(object$celltype==celltype_oi)]) > 0) > cutoff
    ]
    return(out)
  }
}

# SPECIFY RECEIVER
receiver <- "AT2"
# expressed_genes_receiver <- get_expressed_genes(receiver, so)
# finds genes expressed in at least 10% of cells
expressed_genes_receiver <- get_expressed_genes_SCE(receiver, sce)


# Get a list of all receptors available in the ligand-receptor network, and
# define expressed receptors as genes that are in the ligand-receptor network
# and expressed in the receiver. Then, define the potential ligands as all
# ligands whose cognate receptors are expressed.
all_receptors <- unique(lr_network$to)
expressed_receptors <- intersect(all_receptors, expressed_genes_receiver)
potential_ligands <- lr_network |> filter(to %in% expressed_receptors) |> pull(from) |> unique()



######################
# 2. Define the gene set of interest
######################

condition_oi <-  "HO85"
condition_reference <- "RA"

receiver_ind <- which(sce$celltype==receiver)
cts <- as(counts(sce[,receiver_ind]),'dgCMatrix')
rownames(cts) <- rowData(sce)$original_names
seurat_obj_receiver <- CreateSeuratObject(cts)
rm(cts)
seurat_obj_receiver <- NormalizeData(seurat_obj_receiver)
seurat_obj_receiver$condition <- sce$condition[receiver_ind]
Idents(seurat_obj_receiver) <- seurat_obj_receiver$condition

DE_table_receiver <-  FindMarkers(object = seurat_obj_receiver,
                                  ident.1 = condition_oi, ident.2 = condition_reference,
                                  group.by = "condition",
                                  min.pct = 0.05) |> rownames_to_column("gene")

geneset_oi <- DE_table_receiver |> filter(p_val_adj <= 0.05 & abs(avg_log2FC) >= 0.25) |> pull(gene)
geneset_oi <- convert_alias_to_symbols(geneset_oi, 'mouse') # no different, but probably worth doing
geneset_oi <- geneset_oi[geneset_oi %in% rownames(ligand_target_matrix)]

######################
# 3. Define the background genes
######################

background_expressed_genes <- expressed_genes_receiver[expressed_genes_receiver %in% rownames(ligand_target_matrix)]

######################
# 4. Perform NicheNet ligand activity analysis
######################

ligand_activities <- predict_ligand_activities(geneset = geneset_oi,
                                               background_expressed_genes = background_expressed_genes,
                                               ligand_target_matrix = ligand_target_matrix,
                                               potential_ligands = potential_ligands)

# histogram of ligand activity scores
p_hist_lig_activity <- ggplot(ligand_activities, aes(x=aupr_corrected)) + 
  geom_histogram(color="black", fill="darkorange")  + 
  geom_vline(aes(xintercept=min(ligand_activities %>% top_n(30, aupr_corrected) %>% pull(aupr_corrected))),
             color="red", linetype="dashed", size=1) + 
  labs(x="ligand activity (PCC)", y = "# ligands") +
  theme_classic()
p_hist_lig_activity

# Top ligands
best_upstream_ligands <- ligand_activities %>% top_n(30, aupr_corrected) %>% arrange(-aupr_corrected) %>% pull(test_ligand)

vis_ligand_aupr <- ligand_activities %>% filter(test_ligand %in% best_upstream_ligands) %>%
  column_to_rownames("test_ligand") %>% select(aupr_corrected) %>% arrange(aupr_corrected) %>% as.matrix(ncol = 1)

(make_heatmap_ggplot(vis_ligand_aupr,
                     "Prioritized ligands", "Ligand activity", 
                     legend_title = "AUPR", color = "darkorange") + 
    theme(axis.text.x.top = element_blank()))  


(ligand_activities <- ligand_activities |> arrange(-aupr_corrected) |>
    mutate(rank = rank(desc(aupr_corrected))))

best_upstream_ligands <- ligand_activities %>% top_n(30, aupr_corrected) %>%
  arrange(-aupr_corrected) %>% pull(test_ligand)

best_upstream_ligands

######################
# 5. Infer target genes and receptors of top-ranked ligands
######################

active_ligand_target_links_df <- best_upstream_ligands |>
  lapply(get_weighted_ligand_target_links,
         geneset = geneset_oi,
         ligand_target_matrix = ligand_target_matrix,
         n = 200) |> bind_rows()

active_ligand_target_links <- prepare_ligand_target_visualization(
  ligand_target_df = active_ligand_target_links_df,
  ligand_target_matrix = ligand_target_matrix,
  cutoff = 0.25)

order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) |> rev()
order_targets <- active_ligand_target_links_df$target |> unique() |> intersect(rownames(active_ligand_target_links))

# Ligand -> Target heatmap
# The rows of the heatmap are ordered based on the rankings of the ligands, and the columns are ordered alphabetically.
vis_ligand_target <- t(active_ligand_target_links[order_targets,order_ligands])
p_ligand_target_network <- make_heatmap_ggplot(vis_ligand_target, "Prioritized ligands", "Predicted Target genes",
                                               color = "purple", legend_title = "Regulatory potential") +
  scale_fill_gradient2(low = "whitesmoke",  high = "purple")
p_ligand_target_network


# Receptors of top-ranked ligands


ligand_receptor_links_df <- get_weighted_ligand_receptor_links(
  best_upstream_ligands, expressed_receptors,
  lr_network, weighted_networks$lr_sig) 

vis_ligand_receptor_network <- prepare_ligand_receptor_visualization(
  ligand_receptor_links_df,
  best_upstream_ligands,
  order_hclust = "both") 

(make_heatmap_ggplot(t(vis_ligand_receptor_network), 
                     y_name = "Ligands", x_name = "Receptors",  
                     color = "mediumvioletred", legend_title = "Prior interaction potential"))

######################
# 6. Sender-focused approach
######################


sender_celltypes <- c("FIB")

# Use lapply to get the expressed genes of every sender cell type separately here
list_expressed_genes_sender <- sender_celltypes |> unique() |> lapply(get_expressed_genes_SCE, sce)
expressed_genes_sender <- list_expressed_genes_sender |> unlist() |> unique()

potential_ligands_focused <- intersect(potential_ligands, expressed_genes_sender) 

# To perform the sender-focused approach, simply subset the ligand activities to
# only contain expressed ligands from all populations (calculated in Step 1). We
# can then perform target gene and receptor inference as above.

ligand_activities_all <- ligand_activities 
best_upstream_ligands_all <- best_upstream_ligands

ligand_activities <- ligand_activities |> filter(test_ligand %in% potential_ligands_focused)
best_upstream_ligands <- ligand_activities |> top_n(30, aupr_corrected) |> arrange(-aupr_corrected) |>
  pull(test_ligand) |> unique()

ligand_aupr_matrix <- ligand_activities |> filter(test_ligand %in% best_upstream_ligands) |>
  column_to_rownames("test_ligand") |> select(aupr_corrected) |> arrange(aupr_corrected)
vis_ligand_aupr <- as.matrix(ligand_aupr_matrix, ncol = 1) 

p_ligand_aupr <- make_heatmap_ggplot(vis_ligand_aupr,
                                     "Prioritized ligands", "Ligand activity", 
                                     legend_title = "AUPR", color = "darkorange") + 
  theme(axis.text.x.top = element_blank())

p_ligand_aupr


# Target gene plot
active_ligand_target_links_df <- best_upstream_ligands %>%
  lapply(get_weighted_ligand_target_links,
         geneset = geneset_oi,
         ligand_target_matrix = ligand_target_matrix,
         n = 100) %>%
  bind_rows() %>% drop_na()

active_ligand_target_links <- prepare_ligand_target_visualization(
  ligand_target_df = active_ligand_target_links_df,
  ligand_target_matrix = ligand_target_matrix,
  cutoff = 0.33) 

order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
order_targets <- active_ligand_target_links_df$target %>% unique() %>% intersect(rownames(active_ligand_target_links))

vis_ligand_target <- t(active_ligand_target_links[order_targets,order_ligands])

p_ligand_target <- make_heatmap_ggplot(vis_ligand_target, "Prioritized ligands", "Predicted target genes",
                                       color = "purple", legend_title = "Regulatory potential") +
  scale_fill_gradient2(low = "whitesmoke",  high = "purple")

p_ligand_target


# Receptor plot
ligand_receptor_links_df <- get_weighted_ligand_receptor_links(
  best_upstream_ligands, expressed_receptors,
  lr_network, weighted_networks$lr_sig) 

vis_ligand_receptor_network <- prepare_ligand_receptor_visualization(
  ligand_receptor_links_df,
  best_upstream_ligands,
  order_hclust = "both") 

p_ligand_receptor <- make_heatmap_ggplot(t(vis_ligand_receptor_network), 
                                         y_name = "Ligands", x_name = "Receptors",  
                                         color = "mediumvioletred", legend_title = "Prior interaction potential")

p_ligand_receptor

###################
# END Sender-focused approach
###################
ligand_activities <- ligand_activities_all
best_upstream_ligands <- best_upstream_ligands_all


# Visualizing expression and log-fold change in sender cells


# Dotplot of sender-focused approach
require(scDotPlot)
require(scran)
sce <- logNormCounts(sce)
scDotPlot(sce, features = best_upstream_ligands, group = 'celltype', clusterRows = FALSE)

sce$ident <- paste0(sce$condition,'_',sce$celltype)
scDotPlot(sce, features = best_upstream_ligands, group = 'ident', clusterRows = FALSE)






