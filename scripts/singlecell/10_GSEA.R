#######################################
#
# Análisis de sobre representación de genes (GSEA) 
#
#######################################

# Pedir al usuario los siguientes argumentos
local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

cli <- parse_cli_args()
if (cli_has_flag(cli, "help")) {
  print_script_help("10 GSEA", c(
    "--project_dir=PATH",
    "--diff_genes_file=PATH",
    "--sep=,",
    "--gene_type=SYMBOL|ENSEMBL|ENTREZID",
    "--minGSSize=10",
    "--maxGSSize=500",
    "--pvalueCutoff=0.01",
    "--padjust=none",
    "--ontology=BP,CC,MF",
    "--run_go=true|false",
    "--run_kegg=true|false",
    "--showCategory=10",
    "--organism=hsa"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

diff_genes_file = if (!is.null(cli$options$diff_genes_file)) resolve_project_path(cli$options$diff_genes_file, project_dir) else if (length(cli$positional) > 0) resolve_project_path(cli$positional[1], project_dir) else stop("Missing DEG file. Use --diff_genes_file=/path/to/edgeR_all_genes.csv") 
sep = cli_option(cli, "sep", ",") # Especificar el separado del fichero csv con los genes diferencialmente expresados
if (sep == "\\t") sep <- "\t"
output_dir = project_dir
output_dir_name = "10_gsea"
gene_type = cli_option(cli, "gene_type", "SYMBOL") # Especificar el tipo de nomenclatura que tienen los genes (SYMBOL, ENSEMBL, ENTREZID)
minGSSize = cli_numeric_option(cli, "minGSSize", 10) # Tamaño mínimo de los grupos de genes
maxGSSize = cli_numeric_option(cli, "maxGSSize", 500) # Tamaño máximo de los grupos de genes
pvalueCutoff = cli_numeric_option(cli, "pvalueCutoff", 0.01)
padjust = cli_option(cli, "padjust", "none")
ontology = strsplit(cli_option(cli, "ontology", "BP,CC,MF"), ",", fixed = TRUE)[[1]]
ontology = trimws(ontology)
run_go = cli_boolean_option(cli, "run_go", TRUE)
run_kegg = cli_boolean_option(cli, "run_kegg", TRUE)
showCategory = as.integer(cli_numeric_option(cli, "showCategory", 10))
organism = cli_option(cli, "organism", "hsa")
if (any(!ontology %in% c("BP", "CC", "MF"))) {
  stop("Unsupported ontology: ", paste(ontology, collapse = ","))
}
if (organism != "hsa") {
  stop("Unsupported organism: ", organism)
}
if (minGSSize > maxGSSize) {
  stop("minGSSize cannot be greater than maxGSSize.")
}

# Crear directorio de salida
dir <- paste0(output_dir, "/", output_dir_name)
dir.create(dir, recursive = TRUE, showWarnings = FALSE)

skip_gsea <- function(reason) {
  message("GSEA skipped. ", reason)
  writeLines(
    c(
      "GSEA skipped.",
      paste0("Reason: ", reason)
    ),
    con = file.path(dir, "GSEA_skipped.txt")
  )
  quit(save = "no", status = 0)
}

# Cargar librarías
library(clusterProfiler)
library(ggplot2)
library(enrichplot)

# Leer diff genes, seleccionar su nombre y su logFC
diff_genes = read.delim(diff_genes_file, sep = sep, header = TRUE, row.names = 1)
gene_ids = rownames(diff_genes)
gene_list= diff_genes$logFC
names(gene_list) = gene_ids

# Ordenar por logFC decreciente
gene_list = sort(gene_list, decreasing = TRUE)

# GSEA
# 1. GSEA términos GO
if (run_go) for (o in 1:length(ontology)) {
  gse <- tryCatch(
    gseGO(geneList=gene_list,
          ont = ontology[o],
          keyType = gene_type,
          minGSSize = minGSSize,
          maxGSSize = maxGSSize,
          pvalueCutoff = pvalueCutoff,
          verbose = TRUE,
          OrgDb = "org.Hs.eg.db",
          by = "fgsea",
          pAdjustMethod = padjust),
    error = function(e) {
      message("Skipping GO_", ontology[o], ": ", e$message)
      NULL
    }
  )
  
  dir_name = paste0(dir, "/GO_", ontology[o])
  dir.create(dir_name, recursive = TRUE, showWarnings = FALSE)

  if (is.null(gse)) {
    writeLines("GSEA failed or no genes could be mapped.", file.path(dir_name, "no_enriched_function.txt"))
    next
  }
  
  # Verificar si se encuentran términos enriquecidos
  if (nrow(gse@result) == 0) {
    # Si no se encuentran, guardar un archivo de texto con el mensaje
    message_file = paste0(dir_name, "/no_enriched_function.txt")
    writeLines("No se ha encontrado una función enriquecida bajo este umbral de p-valor ajustado.", message_file)
  } else {
    # Guardar en .csv los resultados
    csv_file = paste0(dir_name, "/gse_results.csv")
    write.csv(gse@result, file = csv_file)
    
    # Plotear resultados
    dotplot = dotplot(gse, showCategory=showCategory, split=".sign") + facet_grid(.~.sign)
    dotplot_name = paste0(dir_name, "/dotplot.png")
    png(dotplot_name, width = 1600, height = 1600, res = 150); print(dotplot); dev.off()
    
    termsim = pairwise_termsim(gse)
    map = emapplot(termsim, showCategory = showCategory)
    map_name = paste0(dir_name, "/map.png")
    png(map_name, width = 1600, height = 1600, res = 150); print(map); dev.off()
  }
}


# 2. GSEA KEGG
if (!run_kegg) {
  quit(save = "no", status = 0)
}
dir_name = paste0(dir, "/KEGG")
dir.create(dir_name)

ids <- bitr(names(gene_list), fromType = gene_type, toType = "ENTREZID", OrgDb="org.Hs.eg.db")
if (is.null(ids) || nrow(ids) == 0) {
  skip_gsea("no genes could be mapped to ENTREZID for KEGG.")
}
dedup <- ids[!duplicated(ids[[gene_type]]), ]
dedup_ids = dedup[, gene_type]
df <- diff_genes[rownames(diff_genes) %in% dedup_ids, ]
rownames(df) <- dedup$ENTREZID
df_sorted <- df[order(df$logFC, decreasing = TRUE), ]
gene_list <- setNames(df_sorted$logFC, rownames(df_sorted))

gseKEGG <- gseKEGG(geneList = gene_list,
                   organism = organism,
                   minGSSize    = minGSSize,
                   maxGSSize    = maxGSSize,
                   pvalueCutoff = pvalueCutoff,
                   pAdjustMethod = padjust,
                   keyType       = "ncbi-geneid")


# Verificar si se encuentran resultados en gseKEGG
if (nrow(gseKEGG@result) == 0) {
  # Si no se encuentran, guardar un archivo de texto con el mensaje
  message_file = paste0(dir_name, "/no_enriched_function.txt")
  writeLines("No se ha encontrado una función enriquecida bajo este pvalueCutoff.", message_file)
} else {
  # Guardar en .csv los resultados
  csv_file = paste0(dir_name, "/gse_results.csv")
  write.csv(gseKEGG@result, file = csv_file)
  
  # Plotear resultados
  dotplot = dotplot(gseKEGG, showCategory=showCategory, split=".sign") + facet_grid(.~.sign)
  dotplot_name = paste0(dir_name, "/dotplot.png")
  png(dotplot_name, width = 1600, height = 1600, res = 150); print(dotplot); dev.off()
  
  # Calcular similitud entre términos
  termsim = pairwise_termsim(gseKEGG)
  map = emapplot(termsim, showCategory = showCategory)
  map_name = paste0(dir_name, "/map.png")
  png(map_name, width = 1600, height = 1600, res = 150); print(map); dev.off()
}
