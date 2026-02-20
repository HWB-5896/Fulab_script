Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = TRUE)
rm(list=ls())

setwd("/home/fulab12345/ZXH")
### Loading packages
library(SeuratObject)
library(Seurat)
library(ggplot2)
library(tidyverse)
library(dplyr)
library(patchwork)
library(harmony)
library(future)

### Creating seurat object
scRNA.PBS = Read10X("PBS/")
scRNA.PBS = CreateSeuratObject(scRNA.PBS, project = "PBS", min.cells = 3, min.features = 200)
scRNA.PBS[["percent.mt"]] <- PercentageFeatureSet(scRNA.PBS, pattern = "^mt-")
scRNA.PBS[["percent.hsp"]] <- PercentageFeatureSet(scRNA.PBS, pattern = "^Hsp")
Idents(scRNA.PBS)
levels(scRNA.PBS)
new.cluster.ids <- replicate(96, "PBS")
names(new.cluster.ids) <- levels(scRNA.PBS)
scRNA.PBS <- RenameIdents(scRNA.PBS, new.cluster.ids)
scRNA.PBS$orig.ident <- "PBS"

### Filtering data 
plot1=FeatureScatter(scRNA.PBS, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2=FeatureScatter(scRNA.PBS, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot3=FeatureScatter(scRNA.PBS, feature1 = "nCount_RNA", feature2 = "percent.hsp")
pearplot <- CombinePlots(plots = list(plot1, plot2, plot3), nrow = 1, legend = "none") 
pearplot

scRNA.PBS <- subset(scRNA.PBS, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & percent.mt < 10 & percent.hsp < 3 & nCount_RNA < 40000)

### Process data
scRNA.PBS <- NormalizeData(scRNA.PBS)
scRNA.PBS <- FindVariableFeatures(scRNA.PBS)
plan("sequential")
scRNA.PBS <- ScaleData(scRNA.PBS, vars.to.regress = c("percent.mt", "percent.hsp"))

scRNA.PBS <- RunPCA(scRNA.PBS, features = VariableFeatures(scRNA.PBS), npcs = 50)
ElbowPlot(scRNA.PBS, ndims = 20, reduction = "pca")

### Cell subset clustering
scRNA.PBS <- FindNeighbors(scRNA.PBS, dims = 1:12) %>% FindClusters(resolution = 0.3)
markers <- FindAllMarkers(object = scRNA.PBS, test.use = "wilcox",
                          only.pos = TRUE,
                          min.pct = 0.25,
                          logfc.threshold = 2)   
all.markers = markers %>% dplyr::select(gene, everything()) %>% subset(p_val < 0.00001)
top10 = all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

scRNA.PBS <- RunUMAP(scRNA.PBS, reduction = "pca", dims = 1:12)
plot1 <- DimPlot(scRNA.PBS, reduction = "umap", label = T, label.size = 6) 
plot1

VlnPlot(scRNA.PBS, features = c("Ptprc", "Cd3d", "Nkg7", "Cd8a", "Cd4", "Foxp3", "Trdc", "Cd79a", "Cd68", "Zfp366", "Cd14", "Fcgr3", "Col3a1"), ncol = 3, pt.size = 0)
save(scRNA.PBS, file = 'scRNA.PBS.rdata')

### Extract CD8 T cell subsets
CD8 <- subset(scRNA.PBS, ident = c(3, 9))

CD8 <- NormalizeData(CD8)
CD8 <- FindVariableFeatures(CD8)
CD8 <- ScaleData(CD8)

### Calculate cell cyle scores
cc.genes
CaseMatch(c(cc.genes$s.genes,cc.genes$g2m.genes), VariableFeatures(CD8))
g2m_genes = cc.genes$g2m.genes
g2m_genes = CaseMatch(search = g2m_genes, match = rownames(CD8))
s_genes = cc.genes$s.genes
s_genes = CaseMatch(search = s_genes, match = rownames(CD8))
CD8<- CellCycleScoring(object = CD8, g2m.features = g2m_genes, s.features = s_genes)

CD8 <- ScaleData(CD8, vars.to.regress = c("percent.mt", "percent.hsp", "S.Score", "G2M.Score"))
CD8 <- RunPCA(CD8, features = VariableFeatures(CD8), npcs = 50)
ElbowPlot(CD8, ndims = 20, reduction = "pca")
DimHeatmap(CD8, dims = 1:6, cells = 500, balanced = TRUE)

### CD8 subset clustering
CD8 <- FindNeighbors(CD8, dims = 1:10) %>% FindClusters(resolution = 0.3)
markers <- FindAllMarkers(object = CD8, test.use = "wilcox",
                          only.pos = TRUE,
                          min.pct = 0.25,
                          logfc.threshold = 2)   
all.markers = markers %>% dplyr::select(gene, everything()) %>% subset(p_val < 0.00001)
top10 = all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

CD8 <- RunUMAP(CD8, reduction = "pca", dims = 1:10)
plot1 <- DimPlot(CD8, reduction = "umap", label = T, label.size = 6) 
plot1

save(CD8, file = 'CD8.rdata')

FeaturePlot(CD8, features = c("Pdcd1", "Havcr2", "Tcf7", "Mki67", "Cd8a", "Cd4", "Foxp3", "Cd14", "Fcgr3", "Cd68"), label = T)
FeaturePlot(CD8, features = c("Pdcd1", "Havcr2", "Cd28", "Tcf7", "Mki67", "Bcl2"))

### Remove low-quality cells and further extract CD8 T cell subsets
CD8_new <- subset(CD8, ident = c(0,2))
CD8_new <- subset(CD8_new, ident = c(0,1,2,3))
CD8_new <- NormalizeData(CD8_new)
CD8_new <- FindVariableFeatures(CD8_new)
CD8_new <- ScaleData(CD8_new, vars.to.regress = c("percent.mt", "percent.hsp"))

CD8_new <- RunPCA(CD8_new, features = VariableFeatures(CD8_new), npcs = 50)
ElbowPlot(CD8_new, ndims = 20, reduction = "pca")
DimHeatmap(CD8_new, dims = 1:6, cells = 500, balanced = TRUE)

CD8_new <- FindNeighbors(CD8_new, dims = 1:12) %>% FindClusters(resolution = 0.4)
markers <- FindAllMarkers(object = CD8_new, test.use = "wilcox",
                          only.pos = TRUE,
                          min.pct = 0.25,
                          logfc.threshold = 1)   
all.markers = markers %>% dplyr::select(gene, everything()) %>% subset(p_val < 0.00001)
top10 = all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

CD8_new <- RunUMAP(CD8_new, reduction = "pca", dims = 1:12)
DimPlot(CD8_new, reduction = "umap")
FeaturePlot(CD8_new, features = c("Pdcd1", "Havcr2", "Tcf7", "Mki67", "Bcl2", "Cd28", "Cxcr3", "Cx3cr1", "Cd69", "Tbx21"), label = T)

plot1 <- DimPlot(CD8_new, reduction = "umap", label = F, label.size = 6, cols = c('#009E8A','#FF6F6F','#00B8E7','#EE934E'))+NoLegend()
plot1
ggsave("Fig1A.tiff", plot = plot1, dpi = 600, width = 3, height = 2.75)

FeaturePlot(CD8_new, features = c("Pdcd1", "Havcr2", "Cd28", "Tcf7", "Mki67", "Bcl2"), label = T, ncol = 3)
FeaturePlot(CD8_new, features = c("Cx3cr1", "Entpd1", "Cd101", "Cxcl13", "Itgae", "Slamf6", "Tox", "Cd69"), label = T, ncol = 4)
FeaturePlot(CD8_new, features = "Tbx21")
Idents(CD8_new)
levels(CD8_new)
new.cluster.ids <- c("Intermediate exhausted","Exhausted","Proliferating","Naive/stem-like")
names(new.cluster.ids) <- levels(CD8_new)
CD8_new <- RenameIdents(CD8_new, new.cluster.ids)

new_order <- c("Naive/stem-like","Proliferating","Intermediate exhausted","Exhausted")  # 替换为实际分群名称
levels(CD8_new) <- new_order

### Complexheatmap
library(ComplexHeatmap)
library(circlize)
library(tidyverse)
library(scater)

gene_list <- c('Tcf7','Sell','Bcl2','Cd28','Mki67','Ccna2','Tbx21','Tnf','Pdcd1','Entpd1','Havcr2','Lag3','Cx3cr1','Gzmb','Gzmc')
col_exprs  <- colorRamp2(c(-1.5,-1,-0.5,0,0.5,1,1.5), 
                         c("#44045A","#413E85","#30688D","#1F928B","#35B777","#91D542","#F8E620"))

col_exprs  <- colorRamp2(c(-1.5,-1,-0.5,0,0.5,1,1.5), 
                         c("#3951A2","#72AACF","#CAE8F2","#FEFBA6","#FDB96B","#EC5D3B","#A80326"))
mean <- AverageExpression(CD8_new, features = gene_list)
mean <- as.data.frame(mean$RNA)
mean <- t(scale(t(mean), center = T, scale = T))
mean_transposed <- t(mean)

plot3 <- Heatmap(mean_transposed,
                 col = col_exprs ,
                 name = "Scaled Average Expression",
                 show_row_names = TRUE, 
                 show_column_names = TRUE,
                 row_names_side = "right",
                 row_order = c("Naive/stem-like","Proliferating","Intermediate exhausted","Exhausted"),
                 cluster_columns = F,
                 row_names_rot = 0,
                 row_names_gp = gpar(fontface = 'bold', fontsize = 10, col = c('#009E8A','#FF6F6F','#00B8E7','#EE934E')),
                 column_names_gp = gpar(fontface = 'italic', fontsize = 10),
                 show_heatmap_legend = F,
                 heatmap_legend_param = list(direction = "horizontal"),
                 row_names_max_width = max_text_width(rownames(mean_transposed))
)
plot3

tiff("Fig1C.tiff", width = 5, height = 2.25, units = "in", res = 600)
draw(plot3)
dev.off()

### scCustomize
install.packages("scCustomize")
library(scCustomize)
plot7 <- FeaturePlot_scCustom(CD8_new, pt.size = 0.2, label = F, features = c("Tcf7", "Pdcd1", "Havcr2", "Cd28", "Mki67", "Bcl2"), num_columns = 3, colors_use = c("#3951A2","#72AACF","#CAE8F2","#FEFBA6","#FDB96B","#EC5D3B","#A80326"))
plot7
ggsave("Fig1B.tiff", plot = plot7, dpi = 300, width = 8, height = 5)
