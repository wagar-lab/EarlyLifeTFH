# Script to read in the rds object and generate excel sheet with gene markers, violin plots of key genes.
library(ggplot2)
library(patchwork)
library(Seurat)
library(dplyr)

args <- commandArgs(TRUE)
umap <- args[1]
prefix <- args[2]

print("Reading the rds...")
umap <- readRDS(umap)


print("Generating graphs...")
#pdf(paste(prefix, "_clusterContribution_byVaccine_absolute.pdf", sep=""))
#ggplot(umap@meta.data, aes(x=seurat_clusters, fill=Vaccine)) + geom_bar() + ggtitle(paste(prefix, "Tonsil cluster contributions by vaccine status"))
#dev.off()


#All functions
modify_vlnplot<- function(obj,
feature,
pt.size = 0,
plot.margin = margin(0, 0, 0, 0, "cm"),
...) {
p<- VlnPlot(obj, features = feature, pt.size = pt.size, ... )+
ylab(feature) +
theme(legend.position = "none",
plot.title= element_blank(),
axis.title.x = element_blank(),
axis.text.x = element_blank(),
axis.ticks.x = element_blank(),
axis.title.y = element_text(size = rel(1), angle = 0),
axis.text.y = element_text(size = rel(1)),
plot.margin = plot.margin )
return(p)
}

extract_max<- function(p){
  ymax<- max(ggplot_build(p)$layout$panel_scales_y[[1]]$range$range)
  return(ceiling(ymax))
}

StackedVlnPlot<- function(obj, features,
                          pt.size = 0,
                          plot.margin = unit(c(-0.75, 0, -0.75, 0), "cm"),
                          ...) {

  plot_list<- purrr::map(features, function(x) modify_vlnplot(obj = obj,feature = x, ...))

  # Add back x-axis title to bottom plot. patchwork is going to support this?
  plot_list[[length(plot_list)]]<- plot_list[[length(plot_list)]] +
    theme(axis.text.x=element_text(angle=45), axis.ticks.x = element_line())

  # change the y-axis tick to only max value
  ymaxs<- purrr::map_dbl(plot_list, extract_max)
  plot_list<- purrr::map2(plot_list, ymaxs, function(x,y) x +
                            scale_y_continuous(breaks = c(y)) +
                            expand_limits(y = y))

  p<- patchwork::wrap_plots(plotlist = plot_list, ncol = 1)
  return(p)
}

lineage_features <- c("CD3D", "CD4", "CD8B","IL7R", "CCR7", "CD27", "SELL", "CD69", "ITGAE", "NKG7", "CD38", "HLA-DRA", "MKI67", "PDCD1", "CXCR5")
bcell_markers <- c("CD19", "MS4A1", "JCHAIN", "CD79A", "IGHD", "IGHM", "HLA-DRA", "CD22", "FCER2", "IGLC1")
myeloid_markers <- c("CD14", "HLA-DRA", "CD68", "FCGR3A", "CLEC9A", "ITGAX", "ITGAM")
cytokine_features <- c("CXCR3", "CXCR4", "CXCR5", "CXCR6", "CCR4", "CCR6", "CCL5", "IFNG", "GNLY", "TNF", "IL4", "IL5", "IL13", "IL17A", "IL17F", "IL22", "IL10", "CXCL13", "IL21")
other_features <- c("IFIT2", "KLRB1",  "GZMA", "GZMB", "GZMH", "GZMM", "IL2RA", "FOXP3", "CTLA4", "ICOS", "BCL6", "TCF7", "TBX21", "GATA3", "RORC")
activation <- c("CD69", "ITGAE", "IL2RA", "TNFRSF4", "TNFRSF9", "CD40LG", "PDCD1", "LAG3", "HAVCR2", "CD160", "CD244")

print("Generating stacked violins...")
pdf(paste(prefix, "_Tcells_stackedVlnPlot_lineagefeatures.pdf", sep=""))
StackedVlnPlot(obj = umap, features = lineage_features)
dev.off()

pdf(paste(prefix, "_Tcells_stackedVlnPlot_bcellfeatures.pdf", sep=""))
StackedVlnPlot(obj = umap, features = bcell_markers)
dev.off()

pdf(paste(prefix, "_Tcells_stackedVlnPlot_myeloidfeatures.pdf", sep=""))
StackedVlnPlot(obj = umap, features = myeloid_markers)
dev.off()

pdf(paste(prefix, "_Tcells_stackedVlnPlot_cytokinefeatures.pdf", sep=""))
StackedVlnPlot(obj = umap, features = cytokine_features)
dev.off()

pdf(paste(prefix, "_Tcells_stackedVlnPlot_otherfeatures.pdf", sep=""))
StackedVlnPlot(obj = umap, features = other_features)
dev.off()

pdf(paste(prefix, "_Tcells_stackedVlnPlot_activationfeatures.pdf", sep=""))
StackedVlnPlot(obj = umap, features = activation)
dev.off()

print("Calculating gene markers...")
DefaultAssay(umap) <- "RNA"
tcell.markers <- FindAllMarkers(umap, only.pos=T, logfc.threshold=0.4, min.pct=0.25)
write.table(tcell.markers, file=paste(prefix, "_UMAP_Dim20_res0.8_genemarkers.xls", sep=""), sep="\t", quote=F, row.names=F)

tcell.markers %>%
    group_by(cluster) %>%
    top_n(n = 50, wt = avg_log2FC) -> top50

write.table(as.data.frame(top50), file=paste(prefix, "_UMAP_Dim20_res0.8_genemarkers_top50.xls", sep=""), sep="\t", quote=F, row.names=F)
print("Done...")


DefaultAssay(umap) <- "RNA"
lineage_features <- c("CD3D", "CD4", "CD8A", "CD8B","IL7R", "CCR7", "CD27", "SELL", "CD69", "ITGAE", "NKG7", "CD38", "HLA-DRA", "MKI67", "PDCD1", "CXCR5")
bcell_markers <- c("CD19", "MS4A1", "JCHAIN", "CD79A", "IGHD", "IGHM", "HLA-DRA", "CD22", "FCER2", "IGLC1")
myeloid_markers <- c("CD14", "HLA-DRA", "CD68", "FCGR3A", "CLEC9A", "ITGAX", "ITGAM")
cytokine_features <- c("CXCR3", "CXCR4", "CXCR5", "CXCR6", "CCR4", "CCR6", "CCL5", "IFNG", "GNLY", "TNF", "IL4", "IL5", "IL13", "IL17A", "IL17F", "IL22", "IL10", "CXCL13", "IL21")
other_features <- c("IFIT2", "KLRB1",  "GZMA", "GZMB", "GZMH", "GZMM", "IL2RA", "FOXP3", "CTLA4", "ICOS", "BCL6", "TCF7", "TBX21", "GATA3", "RORC")
activation <- c("CD69", "ITGAE", "IL2RA", "TNFRSF4", "TNFRSF9", "CD40LG", "PDCD1", "LAG3", "HAVCR2", "CD160", "CD244")

pdf(paste(prefix, "_Bubble_activationfeatures.pdf", sep=""))
DotPlot(umap, features = rev(activation), dot.scale=10, cols="RdBu") +RotatedAxis()
dev.off()

pdf(paste(prefix, "_Bubble_lineagefeatures.pdf", sep=""))
DotPlot(umap, features = rev(lineage_features), dot.scale=10,	cols="RdBu") +RotatedAxis()
dev.off()

pdf(paste(prefix, "_Bubble_cytokinefeatures.pdf", sep=""))
DotPlot(umap, features = rev(cytokine_features), dot.scale=10,	cols="RdBu") +RotatedAxis()
dev.off()

pdf(paste(prefix, "_Bubble_Otherfeatures.pdf", sep=""))
DotPlot(umap, features = rev(other_features), dot.scale=10,	cols="RdBu") +RotatedAxis()
dev.off()

print("Protein analysis....")
DefaultAssay(umap) <- "Protein"
umap <- NormalizeData(umap, normalization.method = "CLR", margin = 2)
pdf(paste(prefix, "_SurfaceProtein_BubblePlot.pdf", sep=""))
DotPlot(umap, features = rownames(umap), dot.scale = 10, cols= "RdBu")+ RotatedAxis()
dev.off()


#reorder idents
#Idents(umap) <- factor(Idents(umap),levels=c("CD4 Naive", "CD4 Naive-IFN", "CD8 Naive", "CD4 CM", "CD4 CM CCR6+", "CD4 CM/PreTFH", "GCTFH", "TFH-IL10", "CD4 TRM?", "CD4 Th17", "Tregs","DN", "CD4 Activated", "CD8 EM/TRM", "CD8 Activated"))
#lineage_features <- c("CD3D", "CD4","CD8A", "CCR7", "PDCD1", "CXCR5", "CXCR3", "CCR4", "CCR6", "IL10", "CXCL13", "IL21", "RORC", "GATA3", "FOXP3", "HLA-DRA", "CD38")

#DotPlot(umap, features = rev(lineage_features), dot.scale=10, cols="RdBu") +RotatedAxis()
#dev.off()


