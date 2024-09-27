setwd(dir = "../digemed/Mydata/scRNA/Test_scRNA/")

# Load required libraries
library(Seurat)
library(dplyr)
library(ggplot2)
# Load data
UMI_Normal_heart <- as.matrix(read.csv('GSE109816_Normal_Heart/GSE109816_normal_heart_umi_matrix.csv.gz', row.names = 1))
Normal_heart_metadata <- read.delim('GSE109816_Normal_Heart/GSE109816_metadata_barcodes_9994cells.txt.gz', row.names = 1)
cell_info <- read.delim('GSE109816_Normal_Heart/GSE109816_normal_heart_cell_info.txt.gz', row.names = 1)
cell_first_tsne <- read.delim('GSE109816_Normal_Heart/GSE109816_normal_heart_cell_cluster_info.txt.gz', row.names = 1)

CardioUMI <- as.matrix(read.csv("GSE121893_coronary_atherosclerotic_heart_disease_and_dilated_cardiomyopathy/GSE121893_human_heart_sc_umi.csv.gz", row.names = 1))
CadrioMetadata <- read.delim("GSE121893_coronary_atherosclerotic_heart_disease_and_dilated_cardiomyopathy/GSE121893_human_heart_sc_info.txt", row.names = 1)
Cardioinfo <- read.delim("GSE121893_coronary_atherosclerotic_heart_disease_and_dilated_cardiomyopathy/GSE121893_all_heart_cell_cluster_info.txt.gz", row.names = 1)

# Identify mitochondrial genes in the Normal heart dataset
mito_genes_normal <- grep("^MT-", rownames(UMI_Normal_heart), value = TRUE)

# Remove mitochondrial genes from the UMI matrix in the Normal heart dataset
UMI_Normal_heart <- UMI_Normal_heart[!rownames(UMI_Normal_heart) %in% mito_genes_normal, ]

# Recreate Seurat object without mitochondrial genes
seurat_obj_Normal <- CreateSeuratObject(counts = UMI_Normal_heart, min.cells = 3, min.features = 200)
seurat_obj_Normal <- AddMetaData(seurat_obj_Normal, metadata = cell_first_tsne, col.name = "CellType")

# Identify mitochondrial genes in the Cardio dataset
mito_genes_cardio <- grep("^MT-", rownames(CardioUMI), value = TRUE)

# Remove mitochondrial genes from the UMI matrix in the Cardio dataset
CardioUMI <- CardioUMI[!rownames(CardioUMI) %in% mito_genes_cardio, ]

# Recreate Seurat object without mitochondrial genes
seurat_obj_Cardio <- CreateSeuratObject(counts = CardioUMI, min.cells = 3, min.features = 200)

View(seurat_obj_Normal@meta.data)
View(seurat_obj_Cardio@meta.data)

barcodes_from_tsne <- rownames(cell_first_tsne)

#barcodes_from_tsne <- gsub("_", "-", barcodes_from_tsne)

# Step 2: Subset 'seurat_obj_Normal' and 'seurat_obj_Cardio' using these barcodes
# Subset 'seurat_obj_Normal'
seurat_obj_Normal_subset <- subset(seurat_obj_Normal, cells = barcodes_from_tsne)

# Subset 'seurat_obj_Cardio' based on 'barcodes_from_tsne'
seurat_obj_Cardio_subset <- subset(seurat_obj_Cardio, cells = barcodes_from_tsne)

# Step 3: Merge the subsetted Seurat objects
seurat_obj_merged <- merge(seurat_obj_Normal_subset, y = seurat_obj_Cardio_subset)

# View the merged Seurat object
seurat_obj_merged

View(seurat_obj_merged@meta.data)

seurat_obj_merged <- AddMetaData(seurat_obj_merged, metadata = cell_first_tsne, col.name = "CellType")


########################################################################################
# Normalize the data
seurat_obj_merged <- NormalizeData(seurat_obj_merged)

# Identify highly variable features (genes)
seurat_obj_merged <- FindVariableFeatures(seurat_obj_merged, selection.method = "vst", nfeatures = 2000)

# Scale the data
seurat_obj_merged <- ScaleData(seurat_obj_merged)

View(seurat_obj_merged@assays$RNA@cells)
# Run PCA on the scaled data
seurat_obj_merged <- RunPCA(seurat_obj_merged, features = VariableFeatures(object = seurat_obj_merged))

# Visualize the variance explained by each principal component
ElbowPlot(seurat_obj_merged)

# Find neighbors (shared nearest neighbor graph)
seurat_obj_merged <- FindNeighbors(seurat_obj_merged, dims = 1:10)

# Perform clustering
seurat_obj_merged <- FindClusters(seurat_obj_merged, resolution = 1)  

# Run t-SNE for dimensional reduction
seurat_obj_merged <- RunTSNE(seurat_obj_merged, dims = 1:10)

# Plot t-SNE results
DimPlot(seurat_obj_merged, reduction = "tsne", group.by = "CellType", pt.size = 2) + 
  ggtitle("t-SNE Plot")



View(seurat_obj_merged)
# Run t-SNE for dimensional reduction
seurat_obj_merged <- RunUMAP(seurat_obj_merged, dims = 1:10)

# Plot t-SNE results
DimPlot(seurat_obj_merged, reduction = "umap", group.by = "CellType", pt.size = 2) + 
  ggtitle("UMAP Plot")


seurat_obj_merged
####################################################################################################


# # Join layers if they are not joined
# seurat_obj_merged <- JoinLayers(seurat_obj_merged)
# 
# 
# 
# # Identify all the unique cell types in your object
# cell_types <- unique(seurat_obj_merged$CellType)
# 
# # Create a list to store the markers for each cell type
# cell_type_markers <- list()
# 
# # Loop through each cell type and find markers
# # for (cell_type in cell_types) {
# #   # Find markers for the current cell type against all others
# #   markers <- FindMarkers(seurat_obj_merged, ident.1 = cell_type, group.by = "CellType")
# #   
# #   # Store the markers in the list
# #   cell_type_markers[[cell_type]] <- markers
# # }
# # 
# # # Print the markers for each cell type
# # print(cell_type_markers)
# # View(cell_type_markers$EC)
# # View(cell_type_markers$CM)
# # View(seurat_obj_merged@meta.data)


##############################################FINDALLMARKERS###########################################################

# Set cell identities to the 'CellType' column
Idents(seurat_obj_merged) <- seurat_obj_merged$CellType

# Join layers if they are not joined
seurat_obj_merged <- JoinLayers(seurat_obj_merged)

# Find all markers across different cell types
all_markers <- FindAllMarkers(
  object = seurat_obj_merged,
  test.use = "wilcox",          
  min.pct = 0.2,                
  logfc.threshold = 0.2,        
  min.diff.pct = 0.1,           
  only.pos = TRUE,              
  return.thresh = 0.05          
)

filtered_markers <- all_markers %>%
  filter(p_val_adj < 1e-6)

# Select the top 20 markers per cluster based on the smallest p-values
top20_markers <- filtered_markers %>%
  group_by(cluster) %>%
  top_n(n = -20, wt = p_val)  # Use -p_val to prioritize smaller p-values

View(top20_markers)








####################################################################################################

top_genes <- unique(top20_markers$gene)

# Define the full list of genes you want to label in the heatmap
genes_to_label <- c("TNNT2", "MYH7", "MYH6", 
                    "VWF", "IFI27", "PECAM1", "DCN", 
                    "C7", "LUM", "FBLN1", "COL1A2", 
                    "PTPRC", "CD163", "CCL4", "ACTA2", 
                    "CALD1", "MYH11", "CXCL8")

# Ensure the genes are present in the dataset
genes_to_label <- intersect(genes_to_label, rownames(seurat_obj_merged))

# Generate the heatmap for the selected genes only
pdf(file = "heatmapp.pdf", height = 10, width = 10)
DoHeatmap(seurat_obj_merged, features = genes_to_label, group.by = "CellType") + 
  scale_fill_gradientn(colors = c("cyan", "white", "red")) +
  theme(text = element_text(size = 12)) +
  ggtitle("Heatmap of Selected Marker Genes")
dev.off()

#####################################################HeatMAP###############################################


seurat_obj_merged <- AddMetaData(seurat_obj_merged, metadata = cell_first_tsne, col.name = "Condition")


CM_cells <- subset(seurat_obj_merged, subset = CellType == "CM")
CM_cells <- AddMetaData(CM_cells, metadata = cell_first_tsne, col.name = "Cluster_ID")

View(CM_cells@meta.data)


CM_cells@meta.data
# Normalize the data
CM_cells <- NormalizeData(CM_cells)

# Identify highly variable features (genes)
CM_cells <- FindVariableFeatures(CM_cells, selection.method = "vst", nfeatures = 2000)

# ################################################################################################
# # Remove old scale.data                                                                       ##
# CM_cells@assays$RNA@features[["scale.data"]] <- NULL                                          ##
#                                                                                               ##
# # Perform scaling again                                                                       ##
# CM_cells <- ScaleData(CM_cells, features = rownames(CM_cells@assays$RNA$scale.data))          ##
#                                                                                               ##
# CM_cells <- ScaleData(CM_cells, features = rownames(CM_cells@assays$RNA$data))                ##
# # Scale the data based on the 'counts' slot if 'data' is not available                        ##
# CM_cells <- ScaleData(CM_cells, features = rownames(CM_cells@assays$RNA@counts))              ##
# ################################################################################################


all.genes <- rownames(CM_cells[["RNA"]])

DefaultAssay(CM_cells) <- "RNA"
CM_cells <- ScaleData(CM_cells, features = all.genes)

CM_cells@assays$RNA@layers$counts
# Scale the data

View(CM_cells@assays$RNA@features@.Data)
View(CM_cells@assays$RNA@cells)
# Run PCA on the scaled data
CM_cells <- RunPCA(CM_cells, features = VariableFeatures(object = CM_cells))

# Visualize the variance explained by each principal component
ElbowPlot(CM_cells)

# Find neighbors (shared nearest neighbor graph)
CM_cells <- FindNeighbors(CM_cells, dims = 1:10)

# Perform clustering
CM_cells <- FindClusters(CM_cells, resolution = 1)  

# Run t-SNE for dimensional reduction
CM_cells <- RunTSNE(CM_cells, dims = 1:10)

# Plot t-SNE results
DimPlot(CM_cells, reduction = "tsne", group.by = "Cluster_ID", pt.size = 2) + 
  ggtitle("t-SNE Plot")




DimPlot(CM_cells, reduction = "tsne", group.by = "Condition", pt.size = 1) + 
  ggtitle("t-SNE Plot")



DimPlot(CM_cells, reduction = "tsne", group.by = "Cluster_ID", pt.size = 2) + 
  ggtitle("t-SNE Plot of Cardiomyocytes")





################################################################################





saveRDS(CM_cells, file = "CM_cells.RDS")

cm_CELLS = LoadSeuratRds("CM_cells.RDS")




# Create a new column "Grouping" in the metadata for AV, LA, and LV
CM_cells$Grouping <- ifelse(CM_cells@meta.data$Cluster_ID == "AV", "AV",
                            ifelse(grepl("LA", CM_cells@meta.data$Cluster_ID), "LA", "LV"))

table(CM_cells$Grouping)

# CM_cells@meta.data$Condition
# ####################################################################################################
# 
# 
# # Assuming `top_genes` has been defined previously as the list of top genes
# genes_to_plot <- intersect(top_genes, rownames(CM_cells))
# 
# # Define color palette for heatmap
# heatmap_colors <- colorRampPalette(c("blue", "white", "red"))(100)
# 
# # Generate heatmap, grouping by 'Grouping' (AV, LA, LV)
# pdf(file = "hh.pdf", height = 12, width = 15)
# DoHeatmap(CM_cells, features = genes_to_plot, group.by = "Grouping") +
#   scale_fill_gradientn(colors = heatmap_colors) +
#   ggtitle("Heatmap of Top Genes for Cardiomyocytes (Grouped by AV, LA, LV)") +
#   theme(
#     axis.text.y = element_blank(),   # Remove y-axis gene labels
#     axis.ticks.y = element_blank()   # Remove y-axis ticks
#   )
# dev.off()
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# # 
# # Identify DEGs between the LA and LV sub populations
# Idents(CM_cells) <- CM_cells@meta.data$Grouping
# DEGs_LA_vs_AV <- FindMarkers(CM_cells,ident.1 = "AV" )
# DEGs_LA_vs_LA <- FindMarkers(CM_cells,ident.1 = "LA" )
# DEGs_LA_vs_LV <- FindMarkers(CM_cells,ident.1 = "LV" )
# # Identify DEGs between AV and LA+LV combined (if needed)
# DEGs_AV_vs_others <- FindMarkers(CM_cells, ident.1 = "AV", ident.2 = c("LA", "LV"), group.by = "Grouping")

# # Combine the DEGs
# DEGs <- unique(c(rownames(DEGs_LA_vs_LV), rownames(DEGs_AV_vs_others)))
# 
# # Print the number of DEGs
# length(DEGs)
# ##############################################################################
# DEGs_combined <- unique(rbind(DEGs_LA_vs_LV, DEGs_AV_vs_others))
# 
# # Sort by adjusted p-value (or log fold change)
# DEGs_combined_sorted <- DEGs_combined[order(DEGs_combined$p_val_adj), ]  # Sort by p-value
# 
# library(tibble)
# # Select the top 424 genes
# top_DEGs <- DEGs_combined_sorted[1:424, ]
# top_DEGs = rownames_to_column(top_DEGs, var = "Gene")
# # Print the selected top DEGs
# print(top_DEGs)
# 
# ##########################################################################################################################
# 
# Set correct identity class based on the Grouping column
Idents(CM_cells) <- CM_cells@meta.data$Condition

# # Identify DEGs between AV and LA
# DEGs_AV_vs_LA <- FindMarkers(CM_cells, ident.1 = "AV", ident.2 = "LA")
# 
# # Identify DEGs between LA and LV
# DEGs_LA <- FindMarkers(CM_cells, ident.1 = "LA")
# 
# # Identify DEGs between AV and LV
# DEGs_LV <- FindMarkers(CM_cells, ident.1 = "LV")


# Find DEGs for "LA" group
DEGs_LA <- FindMarkers(
  object = CM_cells, 
  ident.1 = "LA",       # Specify the "LA" group
  min.pct = 0.1,        # Minimum percentage of cells expressing the gene
  logfc.threshold = 0.25, # Minimum log fold change threshold
  test.use = "wilcox"   # Use the Wilcoxon test (default)
)
DEGs_LA$Clusters <- "LA"




DEGs_LV <- FindMarkers(
  object = CM_cells, 
  ident.1 = "LV",       # Specify the "LA" group
  min.pct = 0.1,        # Minimum percentage of cells expressing the gene
  logfc.threshold = 0.25, # Minimum log fold change threshold
  test.use = "wilcox"   # Use the Wilcoxon test (default)
)
DEGs_LV$Clusters <- "LV"



Idents(CM_cells) <- CM_cells@meta.data$Grouping
DEGs_AV <- FindMarkers(
  object = CM_cells, 
  ident.1 = "AV",       # Specify the "LA" group
  min.pct = 0.1,        # Minimum percentage of cells expressing the gene
  logfc.threshold = 0.25, # Minimum log fold change threshold
  test.use = "wilcox"   # Use the Wilcoxon test (default)
)
DEGs_AV$Clusters <- "AV"


saveRDS(DEGs_LA, file = "DEGs_LA.RDS")
saveRDS(DEGs_LV, file = "DEGs_LV.RDS")
saveRDS(DEGs_AV, file = "DEGs_AV.RDS")
saveRDS(CM_cells, file = "CMs.RDS")

# # Filter DEGs to include only those with avg_logFC between 0.25 and 2.35
# filtered_DEGs_LA <- DEGs_LA %>%
#   filter(avg_log2FC >= 0.25 & avg_log2FC <= 2.35)
# 
# # View the filtered DEGs
# View(filtered_DEGs_LA)


# # Optionally, compare AV against both LA and LV combined
# DEGs_AV_vs_others <- FindMarkers(CM_cells, ident.1 = "AV", ident.2 = c("LA", "LV"))
# 
# # Sort by adjusted p-value
# sorted_DEGs_LA_vs_LV <- DEGs_LA_vs_LV[order(DEGs_LA_vs_LV$p_val_adj), ]
# 
# # Select the top 10 DEGs
# top10_DEGs_LA_vs_LV <- head(sorted_DEGs_LA_vs_LV, 424)
# print(top10_DEGs_LA_vs_LV)
# CM_cells@meta.data$
# 
# # Example of filtering significant DEGs
# significant_DEGs_LA_vs_LV <- subset(DEGs_LA_vs_LV, p_val_adj < 0.05)


# # Sort by log2 fold change
# sorted_DEGs_by_FC <- DEGs_LA_vs_LV[order(-DEGs_LA_vs_LV$avg_log2FC), ]
# 
# # Select the top 10 DEGs by fold change
# top10_DEGs_by_FC <- head(sorted_DEGs_by_FC, 424)
# print(top10_DEGs_by_FC)
# 
# # Filter DEGs with p-value < 0.05 and log2 fold change > 1
# filtered_DEGs_LA_vs_LV <- subset(DEGs_LA_vs_LV, p_val_adj < 0.05 & abs(avg_log2FC) > 1)
# 
# # Select top 10 filtered DEGs
# top10_filtered_DEGs <- head(filtered_DEGs_LA_vs_LV[order(filtered_DEGs_LA_vs_LV$p_val_adj), ], 424)
# print(top10_filtered_DEGs)
# 
# # Sort and select top 10 DEGs between AV and LA
# sorted_DEGs_AV_vs_LA <- DEGs_AV_vs_LA[order(DEGs_AV_vs_LA$p_val_adj), ]
# top10_DEGs_AV_vs_LA <- head(sorted_DEGs_AV_vs_LA, 424)
# 
# # Print top DEGs
# print(top10_DEGs_AV_vs_LA)
# 
# 
# # Get the gene names of the top DEGs
# top_DEGs_genes <- rownames(top10_DEGs_LA_vs_LV)
# 
# # Generate a heatmap of top DEGs
# pdf(file = "HEATMAP.pdf", height = 50, width = 15)
# DoHeatmap(CM_cells, features = top_DEGs_genes, group.by = "Grouping", label = FALSE) + 
#   scale_fill_gradientn(colors = c("blue", "white", "red"))
# dev.off()
# 
# #################################################################################################################################
# 
# 
# 
# 
# #Heatmap of AV LA LV
# View(CM_cells@meta.data)
# valid_DEGs <- top_DEGs_genes[top_DEGs_genes %in% rownames(CM_cells@assays$RNA@features)]
# # Generate heatmap grouped by AV, LA, and LV
# DoHeatmap(CM_cells, features = top10_DEGs_LA_vs_LV, group.by = "Grouping") + 
#   scale_fill_gradientn(colors = c("blue", "white", "red"))
# 
# 
# DoHeatmap(CM_cells, features = valid_DEGs, assay = "RNA", group.by = "Grouping") +
#   scale_fill_gradientn(colors = c("blue", "white", "red"))












###############################################################################################################


Idents(CM_cells) <- paste(CM_cells@meta.data$Grouping, CM_cells@meta.data$Condition, sep = "_")
CM_cells@meta.data



unique(Idents(CM_cells))






# Step 1: Select the top 140 genes from each group
top_140_LA <- DEGs_LA %>% 
  arrange(p_val_adj) %>%  # Sort by adjusted p-value
  head(228)

top_140_LV <- DEGs_LV %>% 
  arrange(p_val_adj) %>% 
  head(150)

top_140_AV <- DEGs_AV %>% 
  arrange(p_val_adj) %>% 
  head(46)



new_top_140_LA <- top_140_LA %>% 
  arrange(desc(avg_log2FC))

new_top_140_AV <- top_140_AV %>% 
  arrange(desc(avg_log2FC))

new_top_140_LV <- top_140_LV %>% 
  arrange(desc(avg_log2FC))

Merged_DEGs <- rbind(new_top_140_LA, new_top_140_LV, new_top_140_AV)




top10_DEGs_LA_vs_LV <- Merged_DEGs %>%
  filter(Clusters %in% c("LA", "LV", "AV")) %>%
  arrange(desc(avg_log2FC)) %>% 
  head(424) %>%
  rownames()


pdf(file = "LALVAVHeatmap.pdf", height = 18, width = 10)
DoHeatmap(CM_cells, 
          features = top10_DEGs_LA_vs_LV, 
          group.by = "Grouping", 
          label = FALSE) + 
  scale_fill_gradientn(colors = c("blue", "white", "red")) +
  theme(axis.text.y = element_blank(),   
        axis.ticks.y = element_blank()) + 
  ggtitle("Top 424 DEGs Heatmap: LA vs LV vs AV")
dev.off()

######################################################### GO ENRICHMENT ANALYSIS ########################################





# Install required packages
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("clusterProfiler")
BiocManager::install("org.Hs.eg.db") # For human gene annotations
BiocManager::install("enrichplot")   # For plotting enrichment results





library(clusterProfiler)
library(org.Hs.eg.db)  # Human genome annotation
library(enrichplot)    # For enrichment visualization

# Assuming top10_DEGs_LA_vs_LV contains gene symbols
gene_symbols <- top10_DEGs_LA_vs_LV 

# Convert gene symbols to Entrez IDs
gene_entrez_ids <- bitr(gene_symbols, 
                        fromType = "SYMBOL", 
                        toType = "ENTREZID", 
                        OrgDb = org.Hs.eg.db)

# Identify the genes that were not mapped
unmapped_genes <- setdiff(gene_symbols, gene_entrez_ids$SYMBOL)

# Print the unmapped genes to inspect them
print(unmapped_genes)


# library(AnnotationDbi)
# 
# # Attempt to map all genes again using select()
# all_entrez_ids <- AnnotationDbi::select(org.Hs.eg.db, 
#                                         keys = gene_symbols, 
#                                         columns = "ENTREZID", 
#                                         keytype = "SYMBOL")
# 
# # Identify the genes that were not mapped in this round
# unmapped_genes_v2 <- setdiff(gene_symbols, all_entrez_ids$SYMBOL)
# 
# # Check how many genes remain unmapped after using select()
# print(unmapped_genes_v2)
# 
# # View the combined Entrez IDs for all mapped genes
# head(all_entrez_ids)



# Perform GO enrichment for Biological Process (BP)
go_enrichment <- enrichGO(gene         = gene_entrez_ids$ENTREZID,  # Entrez IDs
                          OrgDb        = org.Hs.eg.db,              # Database for human
                          ont          = "ALL",                      # Can be "BP", "CC", or "MF"
                          pAdjustMethod = "BH",                     # Adjust p-values with Benjamini-Hochberg
                          pvalueCutoff = 0.05,                      # Significance threshold
                          qvalueCutoff = 0.2,                       # False discovery rate threshold
                          readable     = TRUE)                      # Convert Entrez IDs back to gene symbols

# View the results
head(go_enrichment)


barplot(go_enrichment, showCategory = 10, title = "GO Enrichment Analysis - ALL")




######################################################################################################################

library(tibble)

new_merged= rownames_to_column(Merged_DEGs, var = "Gene_Symbol")

# Subset genes for LA and LV from Merged_DEGs (or any other source)
LA_genes <- new_merged %>%
  filter(Clusters == "LA") %>%
  pull(Gene_Symbol)  # Extract gene symbols

LV_genes <- new_merged %>%
  filter(Clusters == "LV") %>%
  pull(Gene_Symbol)  # Extract gene symbols
#################################################EntrezID#########################################################



# Convert LA genes to Entrez IDs
LA_entrez_ids <- bitr(LA_genes, 
                      fromType = "SYMBOL", 
                      toType = "ENTREZID", 
                      OrgDb = org.Hs.eg.db)

# Convert LV genes to Entrez IDs
LV_entrez_ids <- bitr(LV_genes, 
                      fromType = "SYMBOL", 
                      toType = "ENTREZID", 
                      OrgDb = org.Hs.eg.db)




# GO enrichment for LA
go_enrichment_LA <- enrichGO(gene         = LA_entrez_ids$ENTREZID,  
                             OrgDb        = org.Hs.eg.db,              
                             ont          = "ALL",                      
                             pAdjustMethod = "BH",                     
                             pvalueCutoff = 0.05,                      
                             qvalueCutoff = 0.2,                       
                             readable     = TRUE)

# View LA GO enrichment results
head(go_enrichment_LA)




# GO enrichment for LV
go_enrichment_LV <- enrichGO(gene         = LV_entrez_ids$ENTREZID,  
                             OrgDb        = org.Hs.eg.db,              
                             ont          = "ALL",                      
                             pAdjustMethod = "BH",                     
                             pvalueCutoff = 0.05,                      
                             qvalueCutoff = 0.2,                       
                             readable     = TRUE)

# View LV GO enrichment results
head(go_enrichment_LV)
LV_ENRICH= as.data.frame(go_enrichment_LV)
LA_ENRICH = as.data.frame(go_enrichment_LA)
# Compare enrichment across LA and LV
comparison <- compareCluster(geneClusters = list(LA = LA_entrez_ids$ENTREZID, 
                                                 LV = LV_entrez_ids$ENTREZID), 
                             fun = "enrichGO", 
                             OrgDb = org.Hs.eg.db, 
                             ont = "ALL", 
                             pAdjustMethod = "BH", 
                             pvalueCutoff = 0.05, 
                             qvalueCutoff = 0.1)

# Visualize the comparison
barplot(comparison, showCategory = 10, title = "GO Enrichment Comparison: LA vs LV")
dotplot(comparison, showCategory = 10, title = "GO Enrichment Comparison: LA vs LV")

cnetplot(comparison, showCategory = 10) +
  ggtitle("GO Category Network: LA vs LV")


# Compute term similarity matrix for the comparison object
comparison <- pairwise_termsim(comparison)

# Now you can generate the enrichment map plot
emapplot(comparison, showCategory = 10) +
  ggtitle("GO Enrichment Map: LA vs LV")


























#####################################################################################################################################

library(tibble)

new_merged = rownames_to_column(Merged_DEGs, var = "gene")

library(clusterProfiler)
library(org.Hs.eg.db)  # For human data, or use the appropriate database

# Assuming Merged_DEGs has a 'gene' column
gene_list <- new_merged$gene

# For GO Biological Process (BP) enrichment analysis:
ego_BP <- enrichGO(
  gene = gene_list,
  OrgDb = org.Hs.eg.db,
  ont = "BP", 
  keyType = "SYMBOL", 
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)

# Get specific GO categories related to contraction, metabolism, and secretion/membrane
go_categories <- c("muscle contraction", "cell communication by electrical coupling",  "ATP metabolic process", "muscle filament sliding")

#gap junction assembly", "Respiratory electron transport chain", "Fatty acid oxidation", "regulation of blood pressure"
# Filter for categories of interest
filtered_ego <- ego_BP %>%
  filter(Description %in% go_categories)

# Visualize the result
barplot(filtered_ego, showCategory=20)  # Adjust to show the top categories of interest

####################################################################################################





















# library(clusterProfiler)
# library(org.Hs.eg.db)  # Assuming you are using human data
# 
# # Example for LA region
# degs_la <- FindMarkers(CM_cells, ident.1 = "LA")
# 
# degs_la= rownames_to_column(degs_la, var = "gene")
# go_la <- enrichGO(gene         = degs_la$gene,
#                   OrgDb        = org.Hs.eg.db,
#                   ont          = "BP",
#                   pvalueCutoff = 0.05,
#                   keyType      = "SYMBOL")
# 
# # Example for LV region
# degs_lv <- FindMarkers(CM_cells, ident.1 = "LV")
# 
# degs_lv= rownames_to_column(degs_lv, var = "gene")
# go_lv <- enrichGO(gene         = degs_lv$gene,
#                   OrgDb        = org.Hs.eg.db,
#                   ont          = "BP",
#                   pvalueCutoff = 0.05,
#                   keyType      = "SYMBOL")
# 
# 
# 
# library(ggplot2)
# 
# # Convert GO results to data frame
# go_la_df <- as.data.frame(go_la)
# go_lv_df <- as.data.frame(go_lv)
# 
# # Select the top GO terms (adjust this based on your data)
# top_go_terms_la <- go_la_df[1:5, ]  # Select top 5 GO terms for LA
# top_go_terms_lv <- go_lv_df[1:5, ]  # Select top 5 GO terms for LV

# Merge the two dataframes for plotting
go_terms <- rbind(
  data.frame(Term = top_go_terms_la$Description, 
             LogP = -log10(top_go_terms_la$p.adjust), 
             Region = "LA"),
  data.frame(Term = top_go_terms_lv$Description, 
             LogP = -log10(top_go_terms_lv$p.adjust), 
             Region = "LV")
)

# Plot the data
ggplot(go_terms, aes(x = reorder(Term, LogP), y = LogP, fill = Region)) + 
  geom_bar(stat = "identity", position = "dodge") + 
  coord_flip() + 
  theme_minimal() + 
  labs(title = "GO Enrichment Terms", x = "GO Terms", y = "-log(P)") + 
  scale_fill_manual(values = c("LA" = "salmon", "LV" = "steelblue"))






##########################################################################################################




filtered_data_LA <- new_merged[new_merged$Cluster %in% c("LA"), ]

filtered_data_LV <- new_merged[new_merged$Cluster %in% c("LV"), ]

gene_list_LA = filtered_data_LA$gene

gene_list_LV = filtered_data_LV$gene


ego_BP_LA <- enrichGO(
  gene = gene_list_LA,
  OrgDb = org.Hs.eg.db,
  ont = "BP", 
  keyType = "SYMBOL", 
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)


ego_BP_LV <- enrichGO(
  gene = gene_list_LV,
  OrgDb = org.Hs.eg.db,
  ont = "BP", 
  keyType = "SYMBOL", 
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)

LA_DATA = as.data.frame(ego_BP_LA)
LV_DATA = as.data.frame(ego_BP_LV)


LA_DATA_NEW <- LA_DATA[1:5, ]
LV_DATA_NEW <- LV_DATA[1:5, ]

go_terms <- rbind(
  data.frame(Term = LA_DATA_NEW$Description, 
             LogP = -log10(LA_DATA_NEW$p.adjust), 
             Region = "LA"),
  data.frame(Term = LV_DATA_NEW$Description, 
             LogP = -log10(LV_DATA_NEW$p.adjust), 
             Region = "LV")
)


# Plot the data
ggplot(go_terms, aes(x = reorder(Term, LogP), y = LogP, fill = Region)) + 
  geom_bar(stat = "identity", position = "dodge") + 
  coord_flip() + 
  theme_minimal() + 
  labs(title = "GO Enrichment Terms", x = "GO Terms", y = "-log(P)") + 
  scale_fill_manual(values = c("LA" = "salmon", "LV" = "steelblue"))

