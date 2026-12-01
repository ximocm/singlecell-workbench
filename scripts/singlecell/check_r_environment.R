packages <- c(
  "SingleCellExperiment",
  "Matrix",
  "ggplot2",
  "scDblFinder",
  "scater",
  "scuttle",
  "scran",
  "dplyr",
  "PCAtools",
  "bluster",
  "SingleR",
  "celldex",
  "CellChat",
  "dyno",
  "dynwrap",
  "dyndimred",
  "edgeR",
  "EnhancedVolcano",
  "MAST",
  "DESeq2",
  "clusterProfiler",
  "enrichplot",
  "org.Hs.eg.db",
  "plyr",
  "tibble"
)

missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing) > 0) {
  stop("Missing packages: ", paste(missing, collapse = ", "))
}

message("All R packages are available.")
