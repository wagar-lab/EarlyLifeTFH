library(dplyr)
library(Seurat)
library(patchwork)

#All output files go here: ~/share/TFH_depletions/analysis/integration/rds

#Reads the individual RDS
print("Reading SS17_B1...")
SS17_B1 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS17/SS17_D7_B_1_postfiltered_labeled_singlets.rds")
SS17_B1
print("Reading SS17_B2...")
SS17_B2 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS17/SS17_D7_B_2_postfiltered_labeled_singlets.rds")
SS17_B2
print("Reading SS17_CXCR5pos1...")
SS17_CXCR5pos1 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS17/SS17_D7_CXCR5pos_1_postfiltered_labeled_singlets.rds")
SS17_CXCR5pos1
print("Reading SS17_CXCR5pos2...")
SS17_CXCR5pos2 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS17/SS17_D7_CXCR5pos_2_postfiltered_labeled_singlets.rds")
SS17_CXCR5pos2
print("Reading SS17_CXCR5neg1...")
SS17_CXCR5neg1 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS17/SS17_D7_CXCR5neg_1_postfiltered_labeled_singlets.rds")
SS17_CXCR5neg1
print("Reading SS17_CXCR5neg2...")
SS17_CXCR5neg2 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS17/SS17_D7_CXCR5neg_2_postfiltered_labeled_singlets.rds")
SS17_CXCR5neg2
#Merge by experiment SS17 and SS20
print("Merging samples...")
SS17_allsamples <- merge(x=SS17_B1, y=c(SS17_B2, SS17_CXCR5pos1, SS17_CXCR5pos2, SS17_CXCR5neg1, SS17_CXCR5neg2), add.cell.ids=c("SS17_B1", "SS17_B2", "SS17_CXCR5pos1", "SS17_CXCR5pos2", "SS17_CXCR5neg1", "SS17_CXCR5neg2"))
saveRDS(SS17_allsamples, file="SS17_allsamples_merged.rds")



print("Reading SS20_B1...")
SS20_B1 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS20/SS20_D7_B_1_postfiltered_labeled_singlets.rds")
SS20_B1
print("Reading SS17_B2...")
SS20_B2 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS20/SS20_D7_B_2_postfiltered_labeled_singlets.rds")
SS20_B2
print("Reading SS20_CXCR5pos1...")
SS20_CXCR5pos1 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS20/SS20_D7_CXCR5pos_1_postfiltered_labeled_singlets.rds")
SS20_CXCR5pos1
print("Reading SS20_CXCR5pos2...")
SS20_CXCR5pos2 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS20/SS20_D7_CXCR5pos_2_postfiltered_labeled_singlets.rds")
SS20_CXCR5pos2
print("Reading SS20_CXCR5neg1...")
SS20_CXCR5neg1 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS20/SS20_D7_CXCR5neg_1_postfiltered_labeled_singlets.rds")
SS20_CXCR5neg1
print("Reading SS20_CXCR5neg2...")
SS20_CXCR5neg2 <- readRDS("/share/crsp/lab/lwagar/share/TFH_depletions/analysis/integration/rds/SS20/SS20_D7_CXCR5neg_2_postfiltered_labeled_singlets.rds")
SS20_CXCR5neg2
#Merge by experiment SS17 and SS20
print("Merging samples...")
SS20_allsamples <- merge(x=SS20_B1, y=c(SS20_B2, SS20_CXCR5pos1, SS20_CXCR5pos2, SS20_CXCR5neg1, SS20_CXCR5neg2), add.cell.ids=c("SS20_B1", "SS20_B2", "SS20_CXCR5pos1", "SS20_CXCR5pos2", "SS20_CXCR5neg1", "SS20_CXCR5neg2"))
saveRDS(SS20_allsamples, file="SS20_allsamples_merged.rds")

