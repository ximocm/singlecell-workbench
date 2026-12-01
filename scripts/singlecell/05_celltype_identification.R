######################################
#
# 05_cell_type_identification.R
#
# Este script realizar el clustering e indentifica tipos celulares 
#
######################################

# Pedir al usuario los siguientes argumentos
local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

cli <- parse_cli_args()
if (cli_has_flag(cli, "help")) {
  print_script_help("05 Cell type identification", c(
    "--project_dir=PATH",
    "--sce_object=PATH",
    "--cell_collection=MonacoImmuneData|BlueprintEncodeData|HumanPrimaryCellAtlasData",
    "--cluster_k=10",
    "--cluster_fun=walktrap|louvain|leiden",
    "--cluster_dimred=PCA|TSNE|UMAP"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

sce_object = if (!is.null(cli$options$sce_object)) resolve_project_path(cli$options$sce_object, project_dir) else project_path(project_dir, "04_dimred", "sce_dimred.RData")
output_dir = project_dir
output_dir_name = "05_celltype"
cell_collection_name = cli_option(cli, "cell_collection", "MonacoImmuneData")
cluster_k = as.integer(cli_numeric_option(cli, "cluster_k", 10))
cluster_fun = cli_option(cli, "cluster_fun", "walktrap")
cluster_dimred = cli_option(cli, "cluster_dimred", "PCA")
if (!cluster_fun %in% c("walktrap", "louvain", "leiden")) {
  stop("Unsupported cluster_fun: ", cluster_fun)
}

# Cargar paquetes
library(scran)
library(bluster)
library(SingleR)
library(celldex)
celldex_cache = project_path(project_dir, ".singlecell-manager", "celldex-cache")
dir.create(celldex_cache, recursive = TRUE, showWarnings = FALSE)
cell_collection = tryCatch({
  switch(
    cell_collection_name,
    MonacoImmuneData = celldex::fetchReference("monaco_immune", "2024-02-26", cache = celldex_cache, realize.assays = TRUE),
    BlueprintEncodeData = celldex::fetchReference("blueprint_encode", "2024-02-26", cache = celldex_cache, realize.assays = TRUE),
    HumanPrimaryCellAtlasData = celldex::fetchReference("hpca", "2024-02-26", cache = celldex_cache, realize.assays = TRUE),
    stop("Unsupported cell_collection: ", cell_collection_name)
  )
}, error = function(e) {
  message("Could not load CellDex reference ", cell_collection_name, ": ", e$message)
  NULL
})

# Cargar el objeto SCE (hvg que tenga la reducción de dimensiones hecha)
object <- load(sce_object)
sce.hvg <- get(object)

# Crear directorio de salida
dir <- paste0(output_dir, "/", output_dir_name)
dir.create(dir)

# Clustering
set.seed(123)
if (!cluster_dimred %in% reducedDimNames(sce.hvg)) {
  stop("Missing reducedDim for clustering: ", cluster_dimred)
}
sce.hvg$clusters = scran::clusterCells(sce.hvg, use.dimred=cluster_dimred, BLUSPARAM=SNNGraphParam(k=cluster_k, cluster.fun=cluster_fun))
tabla_clusters <- table(sce.hvg$clusters)
df_clusters <- as.data.frame(tabla_clusters)
colnames(df_clusters) = c("Cluster", "Ncells")

# Visualizar clusters
file = paste0(dir, "/clusters.png")
png(file, width = 2000, height = 2000, res = 300); scater::plotReducedDim(sce.hvg, dimred=cluster_dimred,colour_by="clusters", text_by="clusters"); dev.off()

# Anotación tipos celulares
common_genes <- if (is.null(cell_collection)) character() else intersect(rownames(sce.hvg), rownames(cell_collection))
if (!is.null(cell_collection) && length(common_genes) == 0 && all(grepl("^ENSG", rownames(sce.hvg))) && requireNamespace("AnnotationDbi", quietly = TRUE) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  ref_ensembl <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = rownames(cell_collection),
    keytype = "SYMBOL",
    column = "ENSEMBL",
    multiVals = "first"
  )
  keep_ref <- !is.na(ref_ensembl) & !duplicated(ref_ensembl)
  cell_collection <- cell_collection[keep_ref, ]
  rownames(cell_collection) <- unname(ref_ensembl[keep_ref])
  common_genes <- intersect(rownames(sce.hvg), rownames(cell_collection))
}
if (is.null(cell_collection) || length(common_genes) == 0) {
  if (is.null(cell_collection)) {
    message("Skipping SingleR annotation. Using cluster labels.")
  } else {
    message("No common genes between SCE and ", cell_collection_name, ". Skipping SingleR annotation.")
  }
  df_clusters$Cell_type = paste0("Cluster_", df_clusters$Cluster)
  df_clusters$Cell_subtype = paste0("Cluster_", df_clusters$Cluster)
  sce.hvg$cell_type <- paste0("Cluster_", sce.hvg$clusters)
  sce.hvg$cell_subtype <- paste0("Cluster_", sce.hvg$clusters)
} else {
  pred_main = SingleR::SingleR(test=sce.hvg, ref=cell_collection, clusters = sce.hvg$clusters, labels=cell_collection$label.main)
  pred_fine = SingleR::SingleR(test=sce.hvg, ref=cell_collection, clusters = sce.hvg$clusters, labels=cell_collection$label.fine)

  df_clusters$Cell_type = pred_main$labels
  df_clusters$Cell_subtype = pred_fine$labels

  sce.hvg$cell_type <- NA
  sce.hvg$cell_subtype <- NA

  tipos_celulares <- unique(pred_main$labels)
  subtipos_celulares <- unique(pred_fine$labels)

  for (tipo in tipos_celulares) {
    indices_tipo <- which(pred_main$labels == tipo)
    sce.hvg$cell_type[sce.hvg$clusters %in% indices_tipo] <- tipo
  }

  for (subtipo in subtipos_celulares) {
    indices_tipo <- which(pred_fine$labels == subtipo)
    sce.hvg$cell_subtype[sce.hvg$clusters %in% indices_tipo] <- subtipo
  }
}


# Guardar número de clusters y numero de celulas por cluster en un .csv
csv_file = paste0(dir, "/clusters.csv")
write.csv(df_clusters, file = csv_file, row.names = FALSE)

# Visualizar los tipos celulares
file1 = paste0(dir, "/cell_types.png")
png(file1, width = 2000, height = 2000, res = 300); scater::plotReducedDim(sce.hvg, dimred=cluster_dimred,colour_by="cell_type"); dev.off()
file2 = paste0(dir, "/cell_subtypes.png")
png(file2, width = 2000, height = 2000, res = 300); scater::plotReducedDim(sce.hvg, dimred=cluster_dimred,colour_by="cell_subtype"); dev.off()

# Guardar objeto con las células anotadas
sce_file <- paste0(dir, "/sce_celltype.RData")
save(sce.hvg, file = sce_file)
