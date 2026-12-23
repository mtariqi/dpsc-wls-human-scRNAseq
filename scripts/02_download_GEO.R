# ==============================================================================
# Project     : dpsc-wls-human-scRNAseq
# File        : scripts/02_download_GEO.R
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

library(GEOquery)

datasets <- c(
  "GSE164157",
  "GSE202476",
  "GSE185222"
)

for (ds in datasets) {
  cat("\nDownloading:", ds, "\n")

  tryCatch(
    {
      getGEOSuppFiles(
        GEO = ds,
        makeDirectory = TRUE,
        baseDir = "data/raw"
      )
    },
    error = function(e) {
      cat("Failed:", ds, "-", conditionMessage(e), "\n")
    }
  )
}

cat("\nDone. Downloaded files are in data/raw/\n")
