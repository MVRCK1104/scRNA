# Set working directory
setwd(dir = "../digemed/Mydata/scRNA/Test_scRNA/")

# Load required libraries
library(Seurat)
library(dplyr)

# Load data
UMI_Normal_heart <- as.matrix(read.csv('GSE109816_Normal_Heart/GSE109816_normal_heart_umi_matrix.csv.gz', row.names = 1))
Normal_heart_metadata <- read.delim('GSE109816_Normal_Heart/GSE109816_metadata_barcodes_9994cells.txt.gz', row.names = 1)
cell_info <- read.delim('GSE109816_Normal_Heart/GSE109816_normal_heart_cell_info.txt.gz', row.names = 1)
cell <- read.delim('GSE109816_Normal_Heart/GSE109816_normal_heart_cell_cluster_info.txt.gz', row.names = 1)
#rm(cell)

CardioUMI = as.matrix(read.csv("GSE121893_coronary_atherosclerotic_heart_disease_and_dilated_cardiomyopathy/GSE121893_human_heart_sc_umi.csv.gz", row.names = 1))
CadrioMetadata = read.delim("GSE121893_coronary_atherosclerotic_heart_disease_and_dilated_cardiomyopathy/GSE121893_human_heart_sc_info.txt", row.names = 1)
info = read.delim("GSE121893_coronary_atherosclerotic_heart_disease_and_dilated_cardiomyopathy/GSE121893_all_heart_cell_cluster_info.txt.gz", row.names = 1)
# Convert the UMI data frame to matrix
#UMI_matrix <- as.matrix(UMI_Normal_heart)

cell_info$Sample = rownames(cell_info)
cell$Sample = rownames(cell)
merged_df = merge(cell_info, cell, by = "Sample", all.x = TRUE)

#rownames(UMI_matrix) <- gsub("_", "-", rownames(UMI_matrix))
# Create Seurat object
seurat_obj_Normal <- CreateSeuratObject(counts = UMI_Normal_heart, min.cells = 3, min.features = 200)
seurat_obj_Cardio = CreateSeuratObject(counts = CardioUMI, min.cells = 3, min.features = 200)

# Add metadata
seurat_obj_Normal <- AddMetaData(seurat_obj_Normal, metadata = cell, col.name = "CellType")
seurat_obj_Cardio <- AddMetaData(seurat_obj_Cardio, metadata = CadrioMetadata, col.name = "CellType")

###################################################################################################

CM_metadata <- seurat_obj_Normal@meta.data %>% filter(CellType == "CM")

CM_cells <- rownames(CM_metadata)

CM_UMI <- UMI_Normal_heart[, CM_cells]
CM_UMI = as.data.frame(CM_UMI)

Normal_CM <- CreateSeuratObject(counts = CM_UMI, min.cells = 3, min.features = 200)
Normal_CM <- AddMetaData(Normal_CM, metadata = cell, col.name = "CellType")



# Calculate mitochondrial gene percentage
seurat_obj_Normal[["percent.mt"]] <- PercentageFeatureSet(seurat_obj_Normal, pattern = "^MT-")
seurat_obj_Cardio[["percent.mt"]] <- PercentageFeatureSet(seurat_obj_Cardio, pattern = "^MT-")

# Identify mitochondrial genes (starting with "MT-")
mt_genes_Normal <- grep("^MT-", rownames(seurat_obj_Normal), value = TRUE)
mt_genes_Cardio <- grep("^MT-", rownames(seurat_obj_Cardio), value = TRUE)

# Subset the data to exclude mitochondrial genes
seurat_obj_Normal <- subset(seurat_obj_Normal, features = setdiff(rownames(seurat_obj_Normal), mt_genes_Normal))
seurat_obj_Cardio <- subset(seurat_obj_Cardio, features = setdiff(rownames(seurat_obj_Cardio), mt_genes_Cardio))

# Log10 UMI for filtering
seurat_obj_Normal$log10UMI <- log10(seurat_obj_Normal$nCount_RNA)
seurat_obj_Cardio$log10UMI <- log10(seurat_obj_Cardio$nCount_RNA)

# Calculate mean and standard deviation of log10 UMI
umi_mean_Normal <- mean(seurat_obj_Normal$log10UMI)
umi_sd_Normal <- sd(seurat_obj_Normal$log10UMI)

umi_mean_cardio <- mean(seurat_obj_Cardio$log10UMI)
umi_sd_cardio <- sd(seurat_obj_Cardio$log10UMI)
# Filtering cells based on the criteria:
# 1. Minimum expression of 500 genes per cell
# 2. UMI within 2 s.d. of log10 UMI
# 3. Unique read alignment rate > 50% (if this is available in metadata)
# 4. Mitochondrial read percentage < 72% (mean + s.d.)
# 5. For CM cells from CM-enriched digests, at least 10,000 UMIs required

# Apply the filtering
filtered_cells_Normal <- subset(seurat_obj_Normal, 
                         subset = nFeature_RNA > 500 & 
                           log10UMI > (umi_mean_Normal - 2 * umi_sd_Normal) & 
                           log10UMI < (umi_mean_Normal + 2 * umi_sd_Normal) & 
                           percent.mt < 72)

filtered_cells_cardio <- subset(seurat_obj_Cardio, 
                                subset = nFeature_RNA > 500 & 
                                  log10UMI > (umi_mean_cardio - 2 * umi_sd_cardio) & 
                                  log10UMI < (umi_mean_cardio + 2 * umi_sd_cardio) & 
                                  percent.mt < 72)



# Normalize the filtered data sets
filtered_cells_Normal <- NormalizeData(filtered_cells_Normal)
filtered_cells_cardio <- NormalizeData(filtered_cells_cardio)

#Identify variable features based on log[TPM] and dispersion
filtered_cells_Normal <- FindVariableFeatures(filtered_cells_Normal, selection.method = "vst", 
                                              mean.cutoff = c(0.01, 3), dispersion.cutoff = 1)
filtered_cells_cardio <- FindVariableFeatures(filtered_cells_cardio, selection.method = "vst", 
                                              mean.cutoff = c(0.01, 3), dispersion.cutoff = 1)

#Scale the data and regress out nUMI
filtered_cells_Normal <- ScaleData(filtered_cells_Normal, vars.to.regress = "nCount_RNA")
filtered_cells_cardio <- ScaleData(filtered_cells_cardio, vars.to.regress = "nCount_RNA")

#Align the datasets using CCA (after filtering)
seurat_anchors <- FindIntegrationAnchors(object.list = list(filtered_cells_Normal, filtered_cells_cardio), 
                                         anchor.features = 2000, reduction = "cca")

#Integrate the data
seurat_integrated <- IntegrateData(anchorset = seurat_anchors, dims = 1:20)

head(seurat_integrated@assays$RNA)
# Step 6: Scale and run PCA on the integrated data
seurat_integrated <- ScaleData(seurat_integrated)
seurat_integrated <- RunPCA(seurat_integrated)

# Step 2: Perform clustering using the SNN-cliq method
seurat_integrated <- FindNeighbors(seurat_integrated, dims = 1:10, k.param = 30)
seurat_integrated <- FindClusters(seurat_integrated, resolution = 1)

# Step 3: Visualize clusters using t-SNE
seurat_integrated <- RunTSNE(seurat_integrated, dims = 1:10)
pdf(file = "tsne.pdf", height = 8, width = 5)
DimPlot(seurat_integrated, reduction = "tsne", group.by = "CellType")
dev.off()
# Step 4: Generate a heatmap of key markers
# Identify top 10 markers for each cluster
cluster_markers <- FindAllMarkers(seurat_integrated, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top10 <- cluster_markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

# Plot heatmap of the top 10 markers
pdf(file = "heatmap.pdf", height = 50, width = 25)
DoHeatmap(seurat_integrated, features = top10$gene) + NoLegend()
dev.off()

View(seurat_integrated@meta.data)
# Subset EC cells
EC_cells <- subset(seurat_integrated, idents = "EC")

# Perform sub-clustering with canonical correlation and varying resolutions
EC_cells <- FindClusters(EC_cells, resolution = 0.8)
EC_cells <- RunTSNE(EC_cells, dims = 1:10)

# Visualize the sub-group clustering
DimPlot(EC_cells, reduction = "tsne")

# Evaluate cluster markers
EC_markers <- FindAllMarkers(EC_cells, test.use = "wilcox", min.pct = 0.2, logfc.threshold = 0.2)


top10_markers <- EC_markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

# Plot heatmap for top 10 markers per cluster
DoHeatmap(EC_cells, features = top10_markers$gene) + NoLegend()











#################################################################################################################################################







View(filtered_cells_Normal@meta.data)


# Step 2: Identify variable features
filtered_cells_Normal <- FindVariableFeatures(filtered_cells_Normal, selection.method = "vst", nfeatures = 2000)

# Step 3: Scale the data
filtered_cells_Normal <- ScaleData(filtered_cells_Normal)

# Step 4: Run PCA
filtered_cells_Normal <- RunPCA(filtered_cells_Normal, features = VariableFeatures(object = filtered_cells_Normal))

# Step 5: Run t-SNE (using the first 10 principal components)
filtered_cells_Normal <- RunTSNE(filtered_cells_Normal, dims = 1:10)

# Now, you can plot the t-SNE
DimPlot(filtered_cells_Normal, reduction = "tsne", group.by = "CellType")



##########################################################################


# Step 2: Identify variable features
filtered_cells_cardio <- FindVariableFeatures(filtered_cells_cardio, selection.method = "vst", nfeatures = 2000)

# Step 3: Scale the data
filtered_cells_cardio <- ScaleData(filtered_cells_cardio)

# Step 4: Run PCA
filtered_cells_cardio <- RunPCA(filtered_cells_cardio, features = VariableFeatures(object = filtered_cells_cardio))

# Step 5: Run t-SNE (using the first 10 principal components)
filtered_cells_cardio <- RunTSNE(filtered_cells_cardio, dims = 1:10)

# Now, you can plot the t-SNE
DimPlot(filtered_cells_cardio, reduction = "tsne", group.by = "CellType")
















# Features_CM = filtered_cells@assays$RNA@features
# View(Features_CM)
# # If CM cells require further filtering based on UMI (10,000):
# # Example: Assuming CM cells are identified in metadata (as `CM`), apply further filtering
# filtered_cells <- subset(filtered_cells, subset = nCount_RNA > 10000 )
# View(filtered_cells@meta.data)
# 
# # View the filtered Seurat object
# filtered_cells
# 
# #####################################NOrmalizez the data ###################################
# 
# 
# seurat_obj2 <- NormalizeData(seurat_obj)
# filtered_cells2 <- NormalizeData(filtered_cells)
# 
# 
# ############################################Before and After filring ########################################
# library(cowplot)
# library(ggplot2)
# # Generate plots
# before_plot <- VlnPlot(seurat_obj2, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), ncol = 3)
# 
# after_plot <- VlnPlot(filtered_cells2, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), ncol = 3)
# 
# options(scipen = 999)
# before_plot
# after_plot
# 
# ###################################################
# 
# 
# 
# # Identify mitochondrial genes (gene symbols starting with "MT-")
# mito_genes <- grep("^MT-", rownames(filtered_cells), value = TRUE)
# 
# # Remove mitochondrial genes from the Seurat object
# New_seurat_obj = subset(filtered_cells, features = setdiff(rownames(filtered_cells), mito_genes))
# 
# View(New_seurat_obj@meta.data)
# View(New_seurat_obj@assays$RNA)
# 
# 
# ###################################################################################################################################
# ##############################After filtering out the Mitochondrial genes ##########################################################
# 
# 
# umi_matrix = GetAssayData(object = New_seurat_obj, layer = "counts")
# 
# head(umi_matrix)
# #Total UMI in the matrix 
# 
# total_UMI_per_cell <- Matrix::colSums(umi_matrix)
# 
# 
# tpm_matrix <- sweep(umi_matrix, 2, total_UMI_per_cell, "/") * 10000
# 
# log_tpm_matrix <- log1p(tpm_matrix) 
# head(log_tpm_matrix)
# 
# 
# 
# #######################################################on Filtered cells #################################################
# 
# 
# New_set_data <- SetAssayData(filtered_cells, layer = "data", new.data = log_tpm_matrix)
# 
# 
# New_set_data2 <- ScaleData(New_set_data)
# 
# View(New_set_data2@meta.data)
# View(New_set_data2@assays$RNA)
# 
# ######################################################################################################################################
# 
# # Get the log-transformed TPM data
# log_tpm_matrix <- GetAssayData(New_set_data2, layer = "data")
# 
# # Calculate the average log(TPM) for each gene
# avg_log_tpm <- Matrix::rowMeans(log_tpm_matrix)
# 
# # Calculate the variance for each gene
# variance_tpm <- apply(log_tpm_matrix, 1, var)
# 
# # Calculate dispersion as the variance-to-mean ratio
# dispersion_tpm <- variance_tpm / avg_log_tpm
# 
# # Filter genes based on the given thresholds
# selected_genes <- names(avg_log_tpm)[which(avg_log_tpm > 0.01 & avg_log_tpm < 3 & dispersion_tpm > 1)]
# 
# # Subset the Seurat object to keep only selected genes
# New_set_data2 <- subset(New_set_data2, features = selected_genes)
# 
# # Normalize the data
# New_set_data2 <- NormalizeData(New_set_data2)
# 
# # Scale the data
# New_set_data2 <- ScaleData(New_set_data2)
# 
# # Proceed with clustering or further analysis
# View(New_set_data2@meta.data)
# 
# seurat_object <- FindVariableFeatures(New_set_data2,
#                                       selection.method = "vst",     # Variance Stabilizing Transformation
#                                       mean.cutoff = c(0.01, 3),     # Set average log[TPM] restriction
#                                       dispersion.cutoff = c(1, Inf)) 
# 
# variable_genes <- VariableFeatures(seurat_object)
# variable_genes = as.data.frame(variable_genes)
# r = grepl("ANKRD2", ignore.case = FALSE, variable_genes)
# table(r)
# 
# 
# ribosomal_genes <- grep("^RPS|^RPL", rownames(filtered_cells), value = TRUE)
# ribosomal_genes = as.data.frame(ribosomal_genes)
# 
# 
# 
# 
# 
# 
# 
# ####################################################tsnE#################################################################
# # Add the CellType information to the Seurat object
# seurat_object <- AddMetaData(seurat_object, metadata = cell$CellType, col.name = "CellType")
# 
# seurat_object <- NormalizeData(seurat_object)
# seurat_object <- FindVariableFeatures(seurat_object)
# seurat_object <- ScaleData(seurat_object)
# seurat_object <- RunPCA(seurat_object)
# 
# pbmc <- FindNeighbors(seurat_object, dims = 1:10)
# new = FindClusters(pbmc, res = 0.1)
# 
# seurat_object <- RunTSNE(new, dims = 1:10)
# seurat_object <- RunUMAP(new, dims = 1:10)
# 
# DimPlot(seurat_object, reduction = "umap", group.by = "CellType") + ggtitle("t-SNE Plot by Cell Type")
