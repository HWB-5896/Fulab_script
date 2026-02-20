library(Seurat)
library(dplyr)
library(ggplot2)
library(pheatmap)

### Create Seurat object
counts <- read.table("GSE132465_GEO_processed_CRC_10X_natural_log_TPM_matrix.txt", row.names = 1, header = T)
crc <- CreateSeuratObject(counts = counts)
rm(counts)

# Find highly variable genes
crc [["percent.mt"]] <- PercentageFeatureSet(crc, pattern = "^MT.")
crc [["percent.HSP"]] <- PercentageFeatureSet(crc, pattern = "^HSP")
VlnPlot(crc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.HSP"), ncol = 3, pt.size = 0)

# tSNE plot
crc <- NormalizeData(crc)
crc <- FindVariableFeatures(crc, selection.method = "vst", nfeatures = 2000)
crc <- ScaleData(crc, vars.to.regress = c("percent.mt", "percent.HSP"))
crc <- RunPCA(crc, features = VariableFeatures(object = crc), npcs = 50)
DimPlot(crc, reduction = "pca", dims = c(1,2))
DimHeatmap(crc, dims = 1:10, cells = 500, balanced = TRUE)

ElbowPlot(crc)

crc <- FindNeighbors(crc, dims = 1:15)
crc <- FindClusters(crc, resolution = 0.8)
crc <- RunTSNE(crc, dims = 1:15)
DimPlot(crc, reduction = "tsne", pt.size = 0.5, label = T) + NoLegend() + ggtitle("63,689 Total CRC cells (SMC)")

save(crc, file = 'crc.rdata')
# crc.markers <- FindAllMarkers(crc,  only.pos = TRUE, min.pct = 0.25, logfc.threshold = 1.5)

celltype_marker = c(
  "EPCAM", "KRT8", "KRT13", # Epithelial cells
  "DCN", "VIM", # Stromal cells
  "CD68", "CD163", # Myeloid cells
  "CD79A", "CD79B", "MS4A1", # B cells
  "CD3D", "CD3E", "CD3G", # T cells
  "KIT", "TPSAB1", "TPSB2" # Mast cells
)

DotPlot(crc, features = celltype_marker)+
  coord_flip() + 
  theme(axis.text.x=element_text(angle = 45, hjust = 0.5, vjust=0.5))+ 
  labs(x=NULL,y=NULL) + 
  guides(size = guide_legend("Percent Expression") )+ #legend
  scale_color_gradientn(colours = c('#330066','#336699','#66CC66','#FFCC33'))+ 
  scale_y_discrete()

Idents(crc)
levels(crc)
head(crc@meta.data)
new.cluster.ids <- c(
  "T cells","T cells","T cells","Epithelial cells","Myeloid cells","B cells",
  "Epithelial cells","B cells","T cells","Myeloid cells","Epithelial cells",
  "Epithelial cells","B cells","Stromal cells","Stromal cells","Epithelial cells",
  "Stromal cells","Epithelial cells","Epithelial cells","Epithelial cells",
  "Stromal cells","Stromal cells","Mast cells","Epithelial cells","Epithelial cells",
  "Myeloid cells","Stromal cells","Stromal cells","T cells","B cells"
)
names(new.cluster.ids) <- levels(crc)
crc <- RenameIdents(crc, new.cluster.ids)

major_types <- as.data.frame(Idents(crc))
crc <- AddMetaData(crc, major_types, col.name = "major_types")

DimPlot(crc, reduction = "tsne", pt.size = 1, label = T, label.size = 8, repel = T) + NoLegend() + ggtitle("63,689 Total CRC cells (SMC)")

# Extract T cells
VlnPlot(crc, features = 'CD3D', pt.size = 0)
T_cells <- subset(crc, ident = c('0','1','2','7','29'))

# tSNE Plot
T_cells <- FindVariableFeatures(T_cells, selection.method = "vst", nfeatures = 2000)
T_cells <- ScaleData(T_cells, vars.to.regress = c("percent.mt", "percent.HSP"))
T_cells <- RunPCA(T_cells, features = VariableFeatures(object = T_cells), npcs = 50)
ElbowPlot(T_cells)

T_cells <- FindNeighbors(T_cells, dims = 1:15)
T_cells <- FindClusters(T_cells, resolution = 1.4)
T_cells <- RunTSNE(T_cells, dims = 1:15)
DimPlot(T_cells, reduction = "tsne")
FeaturePlot(T_cells, features = T_cells_marker, label = T)
VlnPlot(T_cells, features = c("CD8A","IL7R","NKG7","TRDC"), pt.size = 0)
save(T_cells, file = 'T_cells.rdata')

### Extract CD8+ T cells
CD8T <- subset(T_cells, ident = c('0','6','7','14','15','16','17'))
CD8T <- FindVariableFeatures(CD8T, selection.method = "vst", nfeatures = 2000)
CD8T <- ScaleData(CD8T, vars.to.regress = c("percent.mt", "percent.HSP"))

CD8T <- RunPCA(CD8T, features = VariableFeatures(object = CD8T), npcs = 50)
ElbowPlot(CD8T)

CD8T <- FindNeighbors(CD8T, dims = 1:5)
CD8T <- FindClusters(CD8T, resolution = 0.22)
CD8T <- RunTSNE(CD8T, dims = 1:5)

library(viridis)
DimPlot(CD8T, reduction = "tsne", cols = viridis(4))
plot2 <- DimPlot(CD8T, reduction = "tsne", cols = c("#F98F34","#00BFC4","#FF6F6F","#069DFF"), pt.size = 1)
plot2
ggsave("S1A.tiff", plot = plot2, dpi = 600, width = 4, height = 2.8)

CD8T.markers <- FindAllMarkers(CD8T,  only.pos = TRUE, min.pct = 0.25, logfc.threshold = 1)
save(CD8T, file = 'CD8T.rdata')

CD8_markers <- c('GZMK','GZMH','TNF','CMC1','KLRG1','FGFBP2','CCR7','IL7R','LMNA','GPR183','XCL1','XCL2','MKI67','TOP2A','ASPM','TUBB','CXCL13','LAYN','ENTPD1','HAVCR2')
Idents(CD8T)
levels(CD8T)
new.cluster.ids <- c("Teff","Tex","Tem","Tprolif")
names(new.cluster.ids) <- levels(CD8T)
CD8T <- RenameIdents(CD8T, new.cluster.ids)
new_order <- c("Teff","Tem","Tprolif","Tex")  
levels(CD8T) <- new_order

#Complexheatmap
library(ComplexHeatmap)
library(circlize)
library(tidyverse)
library(scater)

col_exprs  <- colorRamp2(c(-1.5,-1,-0.5,0,0.5,1,1.5), 
                         c("#3951A2","#72AACF","#CAE8F2","#FEFBA6","#FDB96B","#EC5D3B","#A80326"))
mean <- AverageExpression(CD8T, features = CD8_markers)
mean <- as.data.frame(mean$RNA)
mean <- t(scale(t(mean), center = T, scale = T))
mean_transposed <- t(mean)
mean_transposed <- mean_transposed[, CD8_markers]

plot3 <- Heatmap(mean_transposed,
                 col = col_exprs ,
                 name = "Scaled Average Expression",
                 show_row_names = TRUE, 
                 show_column_names = TRUE,
                 show_row_dend = FALSE,
                 row_names_side = "left",
                 cluster_columns = F,
                 row_names_rot = 0,
                 row_names_gp = gpar(fontface = 'bold', fontsize = 10),
                 column_names_gp = gpar(fontface = 'italic', fontsize = 10),
                 show_heatmap_legend = F,
                 heatmap_legend_param = list(direction = "horizontal"),
                 row_names_max_width = max_text_width(rownames(mean_transposed))
)
plot3

tiff("S1B.tiff", width = 3.8, height = 2, units = "in", res = 600)
draw(plot3)
dev.off()+

install.packages("scCustomize")
library(scCustomize)
plot5 <- FeaturePlot_scCustom(CD8T, reduction = 'tsne', pt.size = 0.5, label = F, num_columns = 5, features = c("PDCD1","HAVCR2","GZMK","TNF","MKI67"), colors_use = c("#3951A2","#72AACF","#CAE8F2","#FEFBA6","#FDB96B","#EC5D3B","#A80326"))
plot5
ggsave("S1C.tiff", plot = plot5, dpi = 300, width = 14, height = 2.5)
