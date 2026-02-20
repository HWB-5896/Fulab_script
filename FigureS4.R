library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)

raw.counts <- read.table("Melanoma-PRJEB23709.Response.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE, row.names = 1)
###
new_rownames <- raw.counts[, 1]     
raw.counts <- raw.counts[, -1]               
rownames(raw.counts) <- new_rownames  

response <- read.table("Melanoma-PRJEB23709.clinical.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE, row.names = 1)
filtered.counts <- raw.counts[rowMeans(raw.counts) > 5, ]

conditions <- factor(response$response_NR,levels = c("N", "R"))
library(limma)
design <- model.matrix(~conditions)

###
v <- voom(filtered.counts, design)  
fit <- lmFit(v, design)
fit <- eBayes(fit)
results <- topTable(fit, coef=2, adjust="fdr", number=Inf)

genelist = results$logFC
names(genelist) = rownames(results)
genelist <- sort(genelist, decreasing = T)

library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(GSEABase)
library(enrichplot)
geneset=read.gmt("R-HSA-909733.gmt")

length(unique(geneset$gene))
egmt=GSEA(genelist, TERM2GENE = geneset,
          minGSSize = 1, pvalueCutoff = 0.1)

plot6 <- gseaplot2(egmt, geneSetID = 1, subplots = 1:2, pvalue_table = F)
plot6
ggsave("S1D.tiff", plot = plot6, dpi = 300, width = 4, height = 2)
