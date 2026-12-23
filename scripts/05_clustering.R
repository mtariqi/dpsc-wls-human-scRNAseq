# ==============================================================================
# Project     : dpsc-wls-human-scRNAseq
# File        : scripts/05_clustering.R
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

library(Seurat)

obj <- readRDS(
  "data/processed/GSE164157_raw.rds"
)

obj[["percent.mt"]] <- PercentageFeatureSet(
  obj,
  pattern = "^MT-"
)

png(
  "results/figures/QC_violin.png",
  width = 1800,
  height = 600
)

VlnPlot(
  obj,
  features = c(
    "nFeature_RNA",
    "nCount_RNA",
    "percent.mt"
  ),
  ncol = 3
)

dev.off()

obj <- subset(
  obj,
  subset =
    nFeature_RNA > 200 &
      nCount_RNA > 500 &
      percent.mt < 20
)

saveRDS(
  obj,
  "data/processed/GSE164157_qc.rds"
)
