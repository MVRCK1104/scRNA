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


CardioUMI = as.matrix(read.csv("GSE121893_coronary_atherosclerotic_heart_disease_and_dilated_cardiomyopathy/GSE121893_human_heart_sc_umi.csv.gz", row.names = 1))
CadrioMetadata = read.delim("GSE121893_coronary_atherosclerotic_heart_disease_and_dilated_cardiomyopathy/GSE121893_human_heart_sc_info.txt", row.names = 1)
Cardioinfo = read.delim("GSE121893_coronary_atherosclerotic_heart_disease_and_dilated_cardiomyopathy/GSE121893_all_heart_cell_cluster_info.txt.gz", row.names = 1)
# Convert the UMI data frame to matrix

seurat_obj_Normal <- CreateSeuratObject(counts = UMI_Normal_heart, min.cells = 3, min.features = 200)
seurat_obj_Normal <- AddMetaData(seurat_obj_Normal, metadata = cell_first_tsne, col.name = "Condition")
seurat_obj_Normal <- AddMetaData(seurat_obj_Normal, metadata = cell_first_tsne, col.name = "CellType")

table(seurat_obj_Normal@meta.data$CellType)
seurat_obj_Cardio <- CreateSeuratObject(counts = CardioUMI, min.cells = 3, min.features = 200)
seurat_obj_Cardio <- AddMetaData(seurat_obj_Cardio, metadata = CadrioMetadata, col.name = "CellType")



# Extract the cell names present in the metadata
selected_cells = rownames(cell_first_tsne)

# Subset the Seurat object to include only these cells
seurat_obj_filtered = subset(seurat_obj_Normal, cells = selected_cells)

# Verify the number of cells in the filtered Seurat object
View(seurat_obj_filtered@meta.data)
View(seurat_obj_filtered@assays$RNA)
View(seurat_obj_Normal@assays$RNA)

# Get the rownames (cell names) from the Seurat object metadata
seurat_cells <- rownames(seurat_obj_filtered@meta.data)

# Get the rownames (cell names) from the t-SNE metadata
tsne_cells <- rownames(cell_first_tsne)

# Find rownames present in Seurat but not in t-SNE metadata
not_in_tsne <- setdiff(seurat_cells, tsne_cells)

# Find rownames present in t-SNE metadata but not in Seurat
not_in_seurat <- setdiff(tsne_cells, seurat_cells)

########################################################################################################

# Extract IDs from cardiometadata (assuming it's rownames)
cardiometadata_ids <- rownames(CadrioMetadata)

# Check which IDs from `not_in_seurat` are present in `cardiometadata`
ids_in_cardiometadata <- not_in_seurat[not_in_seurat %in% cardiometadata_ids]

# Display the results
print("IDs not in Seurat but present in cardiometadata:")
print(ids_in_cardiometadata)

# Optionally, extract the rows from cardiometadata corresponding to these IDs
matching_cardiometadata <- CadrioMetadata[ids_in_cardiometadata, ]


table(matching_cardiometadata$Individual)

# Extract rows where the Individual column is either N13 or N14
subset_N13_N14 <- CadrioMetadata[CadrioMetadata$Individual %in% c("N13", "N14"), ]




# Normalize the data
seurat_obj_filtered <- NormalizeData(seurat_obj_filtered)

# Identify highly variable features (genes)
seurat_obj_filtered <- FindVariableFeatures(seurat_obj_filtered, selection.method = "vst", nfeatures = 2000)

# Scale the data
seurat_obj_filtered <- ScaleData(seurat_obj_filtered)


# Run PCA on the scaled data
seurat_obj_filtered <- RunPCA(seurat_obj_filtered, features = VariableFeatures(object = seurat_obj_filtered))

# Visualize the variance explained by each principal component
ElbowPlot(seurat_obj_filtered)

# Find neighbors (shared nearest neighbor graph)
seurat_obj_filtered <- FindNeighbors(seurat_obj_filtered, dims = 1:10)

# Perform clustering
seurat_obj_filtered <- FindClusters(seurat_obj_filtered, resolution = 1)  

# Run t-SNE for dimensional reduction
seurat_obj_filtered <- RunTSNE(seurat_obj_filtered, dims = 1:10)

# Plot t-SNE results
DimPlot(seurat_obj_filtered, reduction = "tsne", group.by = "CellType", pt.size = 1) + 
  ggtitle("t-SNE Plot")

# # Replace the marker genes in the 'features' argument with appropriate genes for your analysis
# FeaturePlot(seurat_obj_filtered, features = c("MYH7", "PECAM1", "DCN", "CD68", "ACTA2"))
# 
# # Create a heatmap of marker gene expression
# DoHeatmap(seurat_obj_filtered, features = c("MYH7", "PECAM1", "DCN", "CD68", "ACTA2"))







###############################################################################################



# # Define markers for different cell types
# CM_markers <- c("MYH7", "TTN", "MYH6", "TNNT2")      # Cardiomyocyte
# EC_markers <- c("PECAM1", "IFI27", "VWF")    # Endothelial cell
# FB_markers <- c("DCN", "C7", "LUM")       # Fibroblast
# MP_markers <- "CD68"      # Macrophage
# SMC_markers <- "ACTA2"    # Smooth muscle cell
# 
# # Use marker genes to classify cells into major cell types
# seurat_obj_filtered$CellType <- ifelse(seurat_obj_filtered@assays$RNA@data[CM_markers, ] > 1, "Cardiomyocyte",
#                                        ifelse(seurat_obj_filtered@assays$RNA@data[EC_markers, ] > 1, "Endothelial Cell",
#                                               ifelse(seurat_obj_filtered@assays$RNA@data[FB_markers, ] > 1, "Fibroblast",
#                                                      ifelse(seurat_obj_filtered@assays$RNA@data[MP_markers, ] > 1, "Macrophage",
#                                                             ifelse(seurat_obj_filtered@assays$RNA@data[SMC_markers, ] > 1, "Smooth Muscle Cell", "Unknown")))))
