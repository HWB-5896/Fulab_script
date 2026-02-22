Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = TRUE)
rm(list=ls())

setwd("/home/fulab12345/ZXH")
### Loading packages
library(tidyverse)
library(dplyr)
library(patchwork)
library(harmony)

### Creating seurat object (Ctrl)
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

### Filtering data (Ctrl)
plot1=FeatureScatter(scRNA.PBS, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2=FeatureScatter(scRNA.PBS, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot3=FeatureScatter(scRNA.PBS, feature1 = "nCount_RNA", feature2 = "percent.hsp")
pearplot <- CombinePlots(plots = list(plot1, plot2, plot3), nrow = 1, legend = "none") 
pearplot

scRNA.PBS <- subset(scRNA.PBS, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & percent.mt < 10 & percent.hsp < 3 & nCount_RNA < 40000)

### Creating seurat object (BiDT)
scRNA.IFN = Read10X("IFN/")
scRNA.IFN = CreateSeuratObject(scRNA.IFN, project = "IFN", min.cells = 3, min.features = 200)
scRNA.IFN[["percent.mt"]] <- PercentageFeatureSet(scRNA.IFN, pattern = "^mt-")
scRNA.IFN[["percent.hsp"]] <- PercentageFeatureSet(scRNA.IFN, pattern = "^Hsp")
Idents(scRNA.IFN)
levels(scRNA.IFN)
new.cluster.ids <- replicate(96, "IFN")
names(new.cluster.ids) <- levels(scRNA.IFN)
scRNA.IFN <- RenameIdents(scRNA.IFN, new.cluster.ids)
scRNA.IFN$orig.ident <- "IFN"

### Filtering data (BiDT)
plot1=FeatureScatter(scRNA.IFN, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2=FeatureScatter(scRNA.IFN, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot3=FeatureScatter(scRNA.IFN, feature1 = "nCount_RNA", feature2 = "percent.hsp")
pearplot <- CombinePlots(plots = list(plot1, plot2, plot3), nrow = 1, legend = "none") 
plot1
plot2
plot3
pearplot

scRNA.IFN <- subset(scRNA.IFN, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & percent.mt < 10 & percent.hsp < 3 & nCount_RNA < 30000)

### Merge data
scRNA_harmony <- merge(scRNA.IFN, y=c(scRNA.PBS))
rm(scRNA.PBS)
rm(scRNA.IFN)

### Process data
scRNA_harmony[["RNA"]] <- as(object = scRNA_harmony[["RNA"]], Class = "Assay")
scRNA_harmony <- NormalizeData(scRNA_harmony)
scRNA_harmony <- FindVariableFeatures(scRNA_harmony)
scRNA_harmony <- ScaleData(scRNA_harmony)
cc.genes
CaseMatch(c(cc.genes$s.genes,cc.genes$g2m.genes), VariableFeatures(scRNA_harmony))
g2m_genes = cc.genes$g2m.genes
g2m_genes = CaseMatch(search = g2m_genes, match = rownames(scRNA_harmony))
s_genes = cc.genes$s.genes
s_genes = CaseMatch(search = s_genes, match = rownames(scRNA_harmony))
scRNA_harmony <- CellCycleScoring(object = scRNA_harmony, g2m.features = g2m_genes, s.features = s_genes)

scRNA_harmony <- ScaleData(scRNA_harmony, vars.to.regress = c("percent.mt", "percent.hsp", "S.Score", "G2M.Score"))
scRNA_harmony <- RunPCA(scRNA_harmony, features = VariableFeatures(scRNA_harmony), npcs = 50) 
### Check batch effect
batch <- DimPlot(scRNA_harmony, reduction = "pca", group.by = "orig.ident", split.by = "orig.ident")
ggsave("batch.pdf", batch, width = 8, height = 6)

ElbowPlot(scRNA_harmony, ndims = 20, reduction = "pca")

### Cell subset clustering
scRNA_harmony <- FindNeighbors(scRNA_harmony, dims = 1:12) %>% FindClusters(resolution = 0.3)
#markers <- FindAllMarkers(object = scRNA_harmony, test.use = "wilcox",
                          #only.pos = TRUE,
                          #min.pct = 0.25,
                          #logfc.threshold = 2)   
#all.markers = markers %>% dplyr::select(gene, everything()) %>% subset(p_val < 0.00001)
#top10 = all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
scRNA_harmony <- RunUMAP(scRNA_harmony, reduction = "pca", dims = 1:12)
plot1 <- DimPlot(scRNA_harmony, reduction = "umap", label = T, repel = T, label.size = 6)
plot1
VlnPlot(scRNA_harmony, features = c("Ptprc", "Cd3d", "Nkg7", "Cd8a", "Cd4", "Foxp3", "Tcrg-C1", "Cd79a", "Cd68", "Zfp366", "Cd14", "Fcgr3", "Col3a1"), ncol = 3, pt.size = 0)
CD45_markers = c("Ptprc", "Cd68", "Arg1", "Slc7a8", "Cd14", "G0s2", "Ly6c2", "S100a8", "S100a9", "C1qa", "C1qb", "C1qc", "Cd3d", "Cd8a", "Cd4", "Il7r", "Foxp3", "Nkg7", "Klrb1c", "Plcb1", "Plac8", "Zfp366", "Flt3", "Tcrg-C1", "Cd79a", "Cd19")
plot2 <- DotPlot(scRNA_harmony, features = CD45_markers)+
  theme(axis.text.x=element_text(angle = 90, hjust = 0.5, vjust = 0.5))+ #轴标签
  labs(x=NULL,y=NULL) + 
  guides(size = guide_legend("Percent Expression") )+ #legend
  scale_color_gradientn(colours = c('#4F94CD','#FFFFFF','#CD2626'))+ #颜色
  scale_y_discrete()
plot2
load('scRNA_harmony.rdata')
save(scRNA_harmony, file = 'scRNA_harmony.rdata')

### Extract T cell subsets
T_cells <- subset(scRNA_harmony, ident = 1)
T_cells <- NormalizeData(T_cells)
T_cells <- FindVariableFeatures(T_cells)
T_cells <- ScaleData(T_cells, vars.to.regress = c("percent.mt", "percent.hsp", "S.Score", "G2M.Score"))

T_cells <- RunPCA(T_cells, features = VariableFeatures(T_cells), npcs = 50) 
ElbowPlot(T_cells, ndims = 20, reduction = "pca")

markers_T_cells <- FindAllMarkers(object = T_cells, test.use = "wilcox",
                                  only.pos = TRUE,
                                  min.pct = 0.25,
                                  logfc.threshold = 1)   
all.markers_T_cells = markers_T_cells %>% dplyr::select(gene, everything()) %>% subset(p_val < 0.01)
top10_T_cells = all.markers_T_cells %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

T_cells <- FindNeighbors(T_cells, dims = 1:10, reduction = "pca") %>% FindClusters(resolution = 0.2)
T_cells <- RunUMAP(T_cells, reduction = "pca", dims = 1:10)
plot1_T_cells = DimPlot(T_cells, reduction = "umap", label = T, label.size = 6) 
plot1_T_cells

FeaturePlot(T_cells, features = c("Cd8a","Cd68","Cd14","Cd4","Foxp3"), label = T)
DimPlot(T_cells, reduction = "umap", label = T, label.size = 6, split.by = 'orig.ident') 

###Further extract and define CD8 T subsets
T_cells <- subset(T_cells, ident = c(0,1,4))
T0 <- subset(T_cells, ident = '0')
T0 <- NormalizeData(T0)
T0 <- FindVariableFeatures(T0)
T0 <- ScaleData(T0, vars.to.regress = c("percent.mt", "percent.hsp", "S.Score", "G2M.Score"))

T0 <- RunPCA(T0, features = VariableFeatures(T0), npcs = 50) 
ElbowPlot(T0, ndims = 20, reduction = "pca")

T0 <- FindNeighbors(T0, dims = 1:15, reduction = "pca") %>% FindClusters(resolution = 0.3)
markers_T0 <- FindAllMarkers(object = T0, test.use = "wilcox",
                                  only.pos = TRUE,
                                  min.pct = 0.25,
                                  logfc.threshold = 1)   
all.markers_T0 = markers_T0 %>% dplyr::select(gene, everything()) %>% subset(p_val < 0.01)
top10_T0 = all.markers_T0 %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

T0 <- RunUMAP(T0, reduction = "pca", dims = 1:15)
plot1_T0 = DimPlot(T0, reduction = "umap", label = T, label.size = 6) 
plot1_T0
FeaturePlot(T0, features = c("Havcr2","Pdcd1","Gzmb","Prf1","Ifng","Mki67"), ncol = 3, label = T, label.size = 6, pt.size = 1)

Idents(T0)
levels(T0)
new.cluster.ids <- c("CD8_ex_term","Intermediate exhausted")
names(new.cluster.ids) <- levels(T0)
T0 <- RenameIdents(T0, new.cluster.ids)

cell_types <- as.data.frame(Idents(T0))
T0 <- AddMetaData(T0, cell_types, col.name = "cell_types")

###########################
T1 <- subset(T_cells, ident = '1')
T4 <- subset(T_cells, ident = '4')
Idents(T4)
levels(T4)
new.cluster.ids <- c("Naive/stem-like")
names(new.cluster.ids) <- levels(T4)
T4 <- RenameIdents(T4, new.cluster.ids)

cell_types <- as.data.frame(Idents(T4))
T4 <- AddMetaData(T4, cell_types, col.name = "cell_types")


T1 <- NormalizeData(T1)
T1 <- FindVariableFeatures(T1)
T1 <- ScaleData(T1, vars.to.regress = c("percent.mt", "percent.hsp", "S.Score", "G2M.Score"))

T1 <- RunPCA(T1, features = VariableFeatures(T1), npcs = 50) 
DimPlot(T1, reduction = "pca", group.by = "orig.ident")
DimHeatmap(T1, dims = 1:6, cells = 500, balanced = TRUE)

ElbowPlot(T1, ndims = 20, reduction = "pca")

T1 <- FindNeighbors(T1, dims = 1:10, reduction = "pca") %>% FindClusters(resolution = 0.3)

markers_T1 <- FindAllMarkers(object = T1, test.use = "wilcox",
                             only.pos = TRUE,
                             min.pct = 0.25,
                             logfc.threshold = 1)   
all.markers_T1 = markers_T1 %>% dplyr::select(gene, everything()) %>% subset(p_val < 0.01)
top10_T1 = all.markers_T1 %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

T1 <- RunUMAP(T1, reduction = "pca", dims = 1:10)
plot1_T1 = DimPlot(T1, reduction = "umap", label = T, label.size = 6) 
plot1_T1
DimPlot(T1, reduction = "umap", label = T, label.size = 6, split.by = 'orig.ident') 
FeaturePlot(T1, features = c("Havcr2","Pdcd1","Gzmb","Prf1","Ifng","Mki67"), ncol = 3, label = T, label.size = 6, pt.size = 1)

Idents(T1)
levels(T1)
new.cluster.ids <- c("CD8_ex_term","Intermediate exhausted")
names(new.cluster.ids) <- levels(T1)
T1 <- RenameIdents(T1, new.cluster.ids)

cell_types <- as.data.frame(Idents(T1))
T1 <- AddMetaData(T1, cell_types, col.name = "cell_types")
#############################################################
###############################################################

T_new <- merge(T0, y=c(T1, T4))
T_new <- NormalizeData(T_new)
T_new <- FindVariableFeatures(T_new)
T_new <- ScaleData(T_new, vars.to.regress = c("percent.mt", "percent.hsp", "S.Score", "G2M.Score"))

T_new <- RunPCA(T_new, features = VariableFeatures(T_new), npcs = 50) 
DimPlot(T_new, reduction = "pca", group.by = "cell_types")
T_new <- FindNeighbors(T_new, dims = 1:10, reduction = "pca") %>% FindClusters(resolution = 0.2)

markers_T_new <- FindAllMarkers(object = T_new, test.use = "wilcox",
                                  only.pos = TRUE,
                                  min.pct = 0.25,
                                  logfc.threshold = 1)   
all.markers_T_new = markers_T_new %>% dplyr::select(gene, everything()) %>% subset(p_val < 0.01)
top10_T_new = all.markers_T_new %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

T_new$cell_types <- factor(
  T_new$cell_types,
  levels = c(
    "Naive/stem-like", 
    "Intermediate exhausted",
    "Exhausted",
    "Effector-like exhausted"
  )
)

T_new <- RunUMAP(T_new, reduction = "pca", dims = 1:10)
plot1_T_new = DimPlot(T_new, reduction = "umap", label = F, label.size = 6, group.by = 'cell_types',
                      cols = c('#009E8A','#00B8E7','#EE934E','#FF6F6F')) 
plot2_T_new = DimPlot(subset(T_new, subset = orig.ident == 'IFN'), reduction = "umap", label = F, label.size = 6, group.by = 'cell_types',
                      cols = c('#009E8A','#00B8E7','#EE934E','#FF6F6F')) + NoLegend()
plot3_T_new = DimPlot(subset(T_new, subset = orig.ident == 'PBS'), reduction = "umap", label = F, label.size = 6, group.by = 'cell_types',
                      cols = c('#009E8A','#00B8E7','#EE934E','#FF6F6F')) + NoLegend()
#combinate
plot1_T_new
ggsave("B1.tiff", plot = plot1_T_new, dpi = 600, width = 4, height = 3)
plot2_T_new
ggsave("B2.tiff", plot = plot2_T_new, dpi = 300, width = 2.5, height = 2.5)
plot3_T_new
ggsave("B3.tiff", plot = plot3_T_new, dpi = 300, width = 2.5, height = 2.5)

save(T_new, file = 'T_new.rdata')

FeaturePlot(T_new, features = c('Cxcr3','Cx3cr1','Entpd1','Cd101','Slamf6','Cd69','Tbx21','Tox'), ncol = 4, by.col = FALSE)
remotes::install_version("ggplot2", version = "3.5.2")
new_idents <- ifelse(T_new$orig.ident == "PBS", "Ctrl", "BiDT")
T_new$orig.ident <- new_idents
T_new$orig.ident <- factor(T_new$orig.ident, levels=c('Ctrl','BiDT'))
library(ggpubr)
plot12 <- VlnPlot(CD8_new, features="Bcl2", group.by = 'orig.ident',pt.size = 0,y.max = 5) +
  stat_compare_means(comparisons = list(c('Ctrl', 'BiDT')),
                     method = "t.test", 
                     label = "p.format")
ggsave("VlnPlot_Bcl2.tiff", plot = plot11, dpi = 300, width = 3.79, height = 3.58)

plot13 <- VlnPlot(T_new, features = "Cd28", group.by = 'cell_types',pt.size = 0,y.max = 5) +
  stat_compare_means(comparisons = list(c('Proliferating', 'Intermediate exhausted','Exhausted')),
                     method = "t.test", 
                     label = "p.format") 
plot13

library(Seurat)
library(ggplot2)
#Complexheatmap
library(ComplexHeatmap)
library(circlize)
library(tidyverse)
library(scater)

gene_list <- c('Tcf7','Sell','Slamf6','Cd69','Bcl2','Tbx21','Tnf','Entpd1','Pdcd1','Havcr2','Lag3','Tigit','Mki67','Ccl3','Ccl4','Il2ra','Il10ra','Ifng','Gzmc','Gzmf','Gzmb','Fasl','Cd28')
col_exprs  <- colorRamp2(c(-1.5,-1,-0.5,0,0.5,1,1.5), 
                         c("#44045A","#413E85","#30688D","#1F928B","#35B777","#91D542","#F8E620"))

col_exprs  <- colorRamp2(c(-1.5,-1,-0.5,0,0.5,1,1.5), 
                         c("#3951A2","#72AACF","#CAE8F2","#FEFBA6","#FDB96B","#EC5D3B","#A80326"))
mean <- AverageExpression(T_new, features = gene_list, group.by = 'cell_types')
mean <- as.data.frame(mean$RNA)
mean <- t(scale(t(mean), center = T, scale = T))
mean_transposed <- t(mean)

T_new$cell_types[which(T_new$cell_types == "Terminal exhausted")] <- "Exhausted"
T_new$cell_types[which(T_new$cell_types == "Functional terminal exhausted")] <- "Effector-like exhausted"

plot3 <- Heatmap(mean_transposed,
                 col = col_exprs ,
                 name = "Scaled Average Expression",
                 show_row_names = TRUE, 
                 show_column_names = TRUE,
                 row_order = c("Naive/stem-like","Intermediate exhausted","Exhausted","Effector-like exhausted"),
                 row_names_side = "right",
                 cluster_columns = F,
                 row_names_rot = 0,
                 row_names_gp = gpar(fontface = 'bold', fontsize = 10, col = c('#FF6F6F','#EE934E','#00B8E7','#009E8A')),
                 column_names_gp = gpar(fontface = 'italic', fontsize = 10),
                 show_heatmap_legend = F,
                 heatmap_legend_param = list(direction = "horizontal"),
                 row_names_max_width = max_text_width(rownames(mean_transposed))
                 )
plot3

tiff("D1.tiff", width = 6, height = 2.25, units = "in", res = 600)
draw(plot3)
dev.off()

install.packages("scCustomize")
library(scCustomize)
plot7 <- FeaturePlot_scCustom(T_new, pt.size = 0.2, features = c("Mki67"), colors_use = c("#3951A2","#72AACF","#CAE8F2","#FEFBA6","#FDB96B","#EC5D3B","#A80326")) +
  theme(plot.title = element_text(face = 'italic'))
plot7
ggsave("E.tiff", plot = plot7, dpi = 300, width = 12, height = 5)


###################### GSEA
table(T_new@active.ident)
Idents(T_new) = "cell_types"
deg = FindMarkers(T_new, ident.1 = "Functional terminal exhausted", ident.2 = "Terminal exhausted", min.pct = 0.01, logfc.threshold = 0.01)
genelist = deg$avg_log2FC

names(genelist) = rownames(deg)
genelist <- sort(genelist, decreasing = T)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(GSEABase)
library(enrichplot)
geneset=read.gmt("HALLMARK_IL2_STAT5_SIGNALING.v2024.1.Mm.gmt")
geneset=read.gmt("REACTOME_CD28_CO_STIMULATION.v2024.1.Mm.gmt")
geneset=read.gmt("BIOCARTA_TCR_PATHWAY.v2024.1.Mm.gmt")
geneset=read.gmt("REACTOME_DOWNSTREAM_TCR_SIGNALING.v2024.1.Mm.gmt")
geneset=read.gmt("HALLMARK_INTERFERON_GAMMA_RESPONSE.v2024.1.Mm.gmt")
geneset=read.gmt("RADAEVA_RESPONSE_TO_IFNA1_UP.v2025.1.Hs.gmt")

length(unique(geneset$gene))
egmt=GSEA(genelist, TERM2GENE = geneset,
          minGSSize = 1, pvalueCutoff = 0.1)

plot6 <- gseaplot2(egmt, geneSetID = 1, subplots = 1:2, pvalue_table = F)
plot6
ggsave("F2.tiff", plot = plot6, dpi = 300, width = 4, height = 2)


kegg.res=egmt@result
down.kegg.res<-kegg.res[(kegg.res$pvalue<0.05 & kegg.res$enrichmentScore < -0.3),]
down.kegg.res$group=1



