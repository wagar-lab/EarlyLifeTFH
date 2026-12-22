library(lattice)
library(Seurat)
library(cowplot)
library(dplyr)
library(Matrix)
#library(gdata)
library(stringr)

inDestination <- "/share/crsp/lab/lwagar/share/TFH_depletions/cellranger_SS20"
outDestination <- "/share/crsp/lab/lwagar/share/TFH_depletions/analysis"

setwd(outDestination)
hkgenes <- read.table("/share/crsp/lab/lwagar/share/TFH_depletions/housekeeping.txt")
dirList <- list.files(inDestination)

for (i in dirList)
{
	hkgenes <- read.table("/share/crsp/lab/lwagar/share/TFH_depletions/housekeeping.txt")
	curDir <- paste(inDestination,"/", i, "/outs/per_sample_outs/", i, "/count/sample_filtered_feature_bc_matrix/", sep="")
	print(curDir)
	Exp<- str_split(i, "_")[[1]][1]
	print(Exp)
	Day <- str_split(i, "_")[[1]][2]
	print(Day)
	CellGroup <- str_split(i, "_")[[1]][3]
	print(CellGroup)
	Pool <- str_split(i, "_")[[1]][4]
	print(Pool)
	print(paste("Reading sample ", i, paste=""))

	data <- Read10X(data.dir = curDir)
	print("Suppressing TCR genes...")
	#Suppress TCR genes
	TCRA <- grep("^TRAV|^TRAJ|^TRAC|^TRAD|^TRA-",rownames(data$`Gene Expression`),value = T)
	TCRB <- grep("^TRBV|^TRBJ|^TRBC|^TRBD|^TRB-",rownames(data$`Gene Expression`),value = T)
	TCRG <- grep("^TRGV|^TRGJ|^TRGC|^TRGD|^TRG-",rownames(data$`Gene Expression`),value = T)
	TCRD <- grep("^TRDV|^TRDJ|^TRDC|^TRDD|^TRD-",rownames(data$`Gene Expression`),value = T)

	gex.counts <- data$`Gene Expression`
	custom.TCRA = gex.counts[intersect(rownames(gex.counts), c(TCRA)),] %>% as.matrix() %>% colSums()
	custom.TCRB = gex.counts[intersect(rownames(gex.counts), c(TCRB)),] %>% as.matrix() %>% colSums()
	custom.TCRG = gex.counts[intersect(rownames(gex.counts), c(TCRG)),] %>% as.matrix() %>% colSums()
	custom.TCRD = gex.counts[intersect(rownames(gex.counts), c(TCRD)),] %>% as.matrix() %>% colSums()
	# Removing all the TCR genes from GEX counts
	gex.counts = gex.counts[setdiff(rownames(gex.counts), c(TCRA, TCRB, TCRG, TCRD)),]
	
	gex.counts <- rbind(gex.counts,
                    custom.TCRA,
                    custom.TCRB,
                    custom.TCRG,
                    custom.TCRD)
	print("Adding gene expression...")
	seuratObj = CreateSeuratObject(counts = gex.counts)

	print("Adding protein and HTO info...")
	
	# Adding meta info
        seuratObj[['Protein']] = CreateAssayObject(counts = data$`Antibody Capture`)
        seuratObj[['HTO']] = CreateAssayObject(counts = data$`HTO`)
	print("Adding attributes to the object.....")
	
	# Adding mito info
	seuratObj[["percent.mt"]] <- PercentageFeatureSet(seuratObj, pattern = "^MT-")
	
	# Calculating housekeeping info
	hkgenes <- as.vector(hkgenes$V1)
	hkgenes.found <- which(toupper(rownames(GetAssayData(seuratObj))) %in% hkgenes)
	n.expressed.hkgenes <- Matrix::colSums(GetAssayData(seuratObj)[hkgenes.found, ] > 0)
	seuratObj <- AddMetaData(object = seuratObj, metadata = n.expressed.hkgenes, col.name = "n.exp.hkgenes")

	# Adding ribo info
	seuratObj[["percent.ribo"]] <- PercentageFeatureSet(seuratObj, pattern = "^RP[SL]")
	seuratObj$Exp <- Exp
	seuratObj$Day <- Day
	seuratObj$CellGroup <- CellGroup
	seuratObj$Pool <- Pool
	print("Saving raw rds object.....")
	saveRDS(seuratObj, file=paste("rds/",i, "_rawObj_prefiltered.rds", sep=""))
	print(head(seuratObj[[]]))

	# Assessing QC
	pdf(paste(outDestination,"/QC/",i, "_prefilter_QC.pdf", sep=""))
	print(VlnPlot(seuratObj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "n.exp.hkgenes", "percent.ribo"), ncol = 5, pt.size=0))
	dev.off()

	# Filtering poor quality cells.
	print("QC Filtering....")
	seuratObj_filtered <- subset(seuratObj, subset = nFeature_RNA > 200 & nFeature_RNA < 4000 & percent.mt < 10)
	print("Saving filtered rds....")
	saveRDS(seuratObj_filtered, file=paste("rds/",i, "_rawObj_postfiltered.rds", sep=""))

	pdf(paste(outDestination, "/QC/",i, "_postfilter_QC.pdf", sep=""))
	print(VlnPlot(seuratObj_filtered, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "n.exp.hkgenes", "percent.ribo"), ncol = 5, pt.size=0))
        dev.off()

	#Normalization of HTO
	seuratObj_filtered <- NormalizeData(seuratObj_filtered)
	seuratObj_filtered <- FindVariableFeatures(seuratObj_filtered, selection.method = "mean.var.plot")
	seuratObj_filtered <- ScaleData(seuratObj_filtered, features = VariableFeatures(seuratObj_filtered))

	# Possibly create a new obj
	seuratObj_filtered <- NormalizeData(seuratObj_filtered, assay = "HTO", normalization.method = "CLR")
	# Demultiplexing based on HTO distribution
	seuratObj_filtered <- HTODemux(seuratObj_filtered, assay = "HTO", positive.quantile = 0.99)
	print(table(seuratObj_filtered$HTO_classification.global))
#	write.table(table(seuratObj_filtered$HTO_classification.global), file=paste(outDestination, "/HTO/",i, "_HTO_classification.xls", sep=""), sep="\t", quote=F)

	# Building HTO distribution within sample
	pdf(paste(outDestination, "/HTOdemux/", i, "_HTODistribution_ridegplot.pdf", sep=""))
	print(RidgePlot(seuratObj_filtered, assay = "HTO", features = rownames(seuratObj_filtered[["HTO"]])[1:8], ncol = 2))
	dev.off()
	Idents(seuratObj_filtered) <- "HTO_classification.global"
	pdf(paste(outDestination, "/HTOdemux/",i, "_UMI_distribution_nCountRNA.pdf", sep=""))
	print(VlnPlot(seuratObj_filtered, features = "nCount_RNA", pt.size = 0.1))
	dev.off()
	pdf(paste(outDestination, "/HTOdemux/",i, "_UMI_distribution_nFeatureRNA.pdf", sep=""))
	print(VlnPlot(seuratObj_filtered, features = "nFeature_RNA", pt.size=0.1))
	dev.off()
	
	# Generate two dimensional tSNE embedding
	print("Doublet removal....")
	seuratObj_filtered.subset <- subset(seuratObj_filtered, idents = "Negative", invert = TRUE)
	hto.dist.mtx <- as.matrix(dist(t(GetAssayData(object = seuratObj_filtered.subset, assay = "HTO"))))
	seuratObj_filtered.subset <- RunTSNE(seuratObj_filtered.subset, distance.matrix = hto.dist.mtx, perplexity = 100)
	pdf(paste(outDestination, "/HTOdemux/", i, "_tSNE_Doublets.pdf", sep=""))
	print(DimPlot(seuratObj_filtered.subset))
	dev.off()
	pdf(paste(outDestination, "/HTOdemux/", i, "_heatmap.pdf", sep=""))
	print(HTOHeatmap(seuratObj_filtered.subset, assay = "HTO", ncells = 5000))
	dev.off()

	# Cluster and visualize cells for detection of any batch effects
	print("Assessing batch effects within singlets......")
	seuratObj.singlet <- subset(seuratObj_filtered, idents = "Doublet", invert=TRUE)
	# Select the top 1000 most variable features
	seuratObj.singlet <- FindVariableFeatures(seuratObj.singlet, selection.method = "mean.var.plot")

	# Scaling RNA data, we only scale the variable features here for efficiency
	seuratObj.singlet <- ScaleData(seuratObj.singlet, features = VariableFeatures(seuratObj.singlet))

	# Run PCA
	seuratObj.singlet <- RunPCA(seuratObj.singlet, features = VariableFeatures(seuratObj.singlet))
	# We select the top 10 PCs for clustering and tSNE based on PCElbowPlot
	seuratObj.singlet <- FindNeighbors(seuratObj.singlet, reduction = "pca", dims = 1:10)
	seuratObj.singlet <- FindClusters(seuratObj.singlet, resolution = 0.6, verbose = TRUE)
	seuratObj.singlet <- RunTSNE(seuratObj.singlet, reduction = "pca", dims = 1:10)

	# Projecting singlet identities on TSNE visualization
	pdf(paste(outDestination, "/HTOdemux/", i, "_tSNE_Singlets.pdf", sep=""))
	print(DimPlot(seuratObj.singlet, group.by = "HTO_classification"))
	dev.off()
	seuratObj.singlet$Pool <- Pool
	seuratObj.singlet$Group <- str_c(seuratObj.singlet$hash.ID, "_", seuratObj.singlet$Pool)
	print(head(seuratObj.singlet[[]]))	
	saveRDS(seuratObj.singlet, file=paste("rds/", i, "_postfiltered_singlets.rds", sep=""))
	Idents(seuratObj.singlet) <- "HTO_classification.global"
	seuratObj.singlet.labeled <- subset(seuratObj.singlet, idents = "Negative", invert = TRUE)
	# HTO mapping
	htomap <- read.table("/share/crsp/lab/lwagar/share/TFH_depletions/SS20_mapping.txt", header=T, sep="\t")
	map <- htomap$map
	donor <- htomap$donor
	condition <- htomap$condition
	depletion <- htomap$dep
	seuratObj.singlet.labeled$Donor <- plyr::mapvalues(x=seuratObj.singlet.labeled$Group, from = map, to = donor)
	seuratObj.singlet.labeled$Condition <- plyr::mapvalues(x=seuratObj.singlet.labeled$Group, from = map, to = condition)
	seuratObj.singlet.labeled$Depletion <- plyr::mapvalues(x=seuratObj.singlet.labeled$Group, from = map, to = depletion)
	print(head(seuratObj.singlet.labeled[[]]))
	saveRDS(seuratObj.singlet.labeled, file=paste("rds/",i, "_postfiltered_labeled_singlets.rds", sep=""))
	}


