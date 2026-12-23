# ==============================================================================
# Project     : dpsc-wls-human-scRNAseq
# File        : scripts/install_stage06.R
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in c("harmony", "patchwork", "dplyr", "tidyr", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
for (p in c("scDblFinder", "SingleCellExperiment", "BiocParallel")) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE, ask = FALSE)
}
if (!requireNamespace("presto", quietly = TRUE)) { # makes FindAllMarkers much faster (optional)
  try(remotes::install_github("immunogenomics/presto"), silent = TRUE)
}
if (requireNamespace("renv", quietly = TRUE)) renv::snapshot(prompt = FALSE)
message("Stage 06 packages ready.")
