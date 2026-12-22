library(dplyr)
library(Seurat)
library(patchwork)
#Reads the individual RDS
SS17 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS17_allsamples_merged.rds")
SS20 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS20_allsamples_merged.rds")

immune.combined<- merge(x=SS17, y=SS20)
#Cell cycle scoring
cc.genes <- readLines("~/share/Modalities/Kids_Adults_Integrated/analysis/cellcycle.txt")
s.genes <- cc.genes[1:43]
g2m.genes <- cc.genes[44:97]
immune.combined <- CellCycleScoring(object = immune.combined, s.features = s.genes, g2m.features = g2m.genes, set.ident = T)
immune.combined$CC.Difference <- immune.combined$S.Score - immune.combined$G2M.Score

#Normalizing the data
immune.combined <- NormalizeData(immune.combined, normalization.method = "LogNormalize", scale.factor = 10000)
immune.combined <- FindVariableFeatures(immune.combined, selection.method = "vst", nfeatures = 2000)

all.genes <- rownames(immune.combined)
immune.combined <- ScaleData(immune.combined, features = all.genes)

immune.combined <- RunPCA(immune.combined, features = VariableFeatures(object = immune.combined))


pdf("TFHDepletions_CXCR5neg_merged_logNormalized_PCA.pdf")
DimPlot(immune.combined, reduction = "pca")
dev.off()

pdf("TFHDepletions_CXCR5neg_logNormalized_logNormalized_elbowplot.pdf")
ElbowPlot(immune.combined)
dev.off()
#Determine the dimensions needed

immune.combined <- FindNeighbors(immune.combined, dims = 1:20)
immune.combined <- FindClusters(immune.combined, resolution = 0.8)
immune.combined <- RunUMAP(immune.combined, dims = 1:20)

pdf("TFHDepletions_CXCR5neg_logNormalized_immune.combined_Dim20_res0.8.pdf")
DimPlot(immune.combined, label=T)
dev.off()

#Check for batch effects
pdf("TFHDepletions_CXCR5neg_logNormalized_immune.combined_Dim20_res0.8_byExp.pdf", h=5, w=11)
DimPlot(immune.combined, split.by="Exp")
dev.off()

pdf("TFHDepletions_logNormalized_immune.combined_Dim20_res0.8_byCondition.pdf", h=5, w=11)
DimPlot(immune.combined, split.by="Condition")
dev.off()

pdf("TFHDepletions_logNormalized_immune.combined_Dim20_res0.8_byDepletion.pdf", h=5, w=11)
DimPlot(immune.combined, split.by="Depletion")
dev.off()

pdf("TFHDepletions_CXCR5neg_logNormalized_immune.combined_Dim20_res0.8_byCell.pdf", h=5, w=11)
DimPlot(immune.combined, split.by="CellGroup")
dev.off()

#Protein normalization
DefaultAssay(immune.combined) <- "Protein"
immune.combined <- NormalizeData(immune.combined, normalization.method = "CLR", margin = 2)

pdf("TFHDepletion_CXCR5neg_logNormalized_immune.combined_Dim20_res0.8_proteinFeatures.pdf", h=9, w=12)
DotPlot(immune.combined, features = rownames(immune.combined), dot.scale = 10, cols= "RdBu")+ RotatedAxis()
dev.off()

saveRDS(immune.combined, file="TFHDepletion_D7_allcells_logNormalized_immune.combined_Dim20_res0.8_UMAP.rds")

immune.markers <- FindAllMarkers(immune.combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(immune.markers, file="TFHDepletions_CXCR5neg_logNormalized_immune.combined_Dim20_res0.8_topmarkers.xls",  quote=F, row.names=F)

immune.markers %>%
    group_by(cluster) %>%
    top_n(n = 50, wt = avg_log2FC) -> top50

write.table(as.data.frame(top50), file="TFHDepletions_CXCR5neg_logNormalized_immune.combined_Dim20_res0.8_top50.xls", sep="\t", quote=F, row.names=F)
print("Done...")


#Batch correction using harmony
options(repr.plot.height = 2.5, repr.plot.width = 6)
immune.combined <- immune.combined %>% 
    RunHarmony("Exp", plot_convergence = TRUE)

immune.combined <- immune.combined %>% 
    RunUMAP(reduction = "harmony", dims = 1:20) %>% 
    FindNeighbors(reduction = "harmony", dims = 1:20) %>% 
    FindClusters(resolution = 0.8) %>% 
    identity()

saveRDS(immune.combined, file="TFHDepletion_D7_allcells_logNormalized_immune.combined_Dim20_res0.8_UMAP_HarmonyByAge.rds")
#Stacked Violins
#Heatmap of top20 markers
#Identify key markers and make bubble plot?

