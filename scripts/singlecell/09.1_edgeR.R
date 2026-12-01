######################################
#
# 09_DEG_edgeR.R
#
# Este script realiza la expresión diferencial con EdgeR entre todos los
# grupos experimentales que tiene una variable.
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
  print_script_help("09 edgeR", c(
    "--project_dir=PATH",
    "--sce_object=PATH",
    "--group_var=cell_subtype",
    "--fdr_threshold=0.05",
    "--logFC_threshold=0.5",
    "--min_cells_per_group=2",
    "--trend_method=auto|none|locfit"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

sce_object = if (!is.null(cli$options$sce_object)) resolve_project_path(cli$options$sce_object, project_dir) else project_path(project_dir, "05_celltype", "sce_celltype.RData")
output_dir = project_dir
output_dir_name = file.path("09_deg", "edgeR_cellsubtype")
group_var = cli_option(cli, "group_var", "cell_subtype") # Variable que tiene la condición que queremos comparar
fdr_threshold = cli_numeric_option(cli, "fdr_threshold", 0.05)
logFC_threshold = cli_numeric_option(cli, "logFC_threshold", 0.5)
min_cells_per_group = as.integer(cli_numeric_option(cli, "min_cells_per_group", 2))
trend_method = cli_option(cli, "trend_method", "auto")
if (!trend_method %in% c("auto", "none", "locfit")) {
  stop("Unsupported trend_method: ", trend_method)
}

# Cargar paquetes necesarios
library(edgeR)
library(SingleCellExperiment)
library(EnhancedVolcano)

# Cargar el objeto SCE
object <- load(sce_object)
sce <- get(object)

# Crear directorio de salida
dir <- paste0(output_dir, "/", output_dir_name)
dir.create(dir, recursive = TRUE, showWarnings = FALSE)

if (!group_var %in% colnames(colData(sce))) {
  stop("Missing column in colData: ", group_var)
}

group_values <- factor(colData(sce)[[group_var]])
group_counts <- table(group_values)
valid_groups <- names(group_counts[group_counts >= min_cells_per_group])
if (length(valid_groups) < 2) {
  message("edgeR skipped. Need at least two groups with >=", min_cells_per_group, " cells in ", group_var, ".")
  writeLines(
    c(
      "edgeR skipped.",
      paste0("Reason: need at least two groups with >=", min_cells_per_group, " cells in ", group_var, "."),
      paste(capture.output(group_counts), collapse = "\n")
    ),
    con = file.path(dir, "edgeR_skipped.txt")
  )
  quit(save = "no", status = 0)
}

sce <- sce[, group_values %in% valid_groups]
group_values <- droplevels(factor(colData(sce)[[group_var]]))

# Crear un objeto DGEList
dge <- edgeR::DGEList(counts = counts(sce),
                      group = group_values)

keep <- edgeR::filterByExpr(dge)
if (sum(keep) < 2) {
  message("edgeR skipped. Not enough expressed genes after filterByExpr.")
  writeLines(
    c(
      "edgeR skipped.",
      "Reason: not enough expressed genes after filterByExpr."
    ),
    con = file.path(dir, "edgeR_skipped.txt")
  )
  quit(save = "no", status = 0)
}
dge <- dge[keep, , keep.lib.sizes = FALSE]

# Normalizar los datos
dge <- edgeR::calcNormFactors(dge)

# Matriz de diseño
group_levels <- make.names(levels(dge$samples$group))
design0 <- model.matrix(~ 0 + factor(dge$samples$group, levels = levels(dge$samples$group)))
colnames(design0) <- group_levels

# Estimación de dispersión
dge <- if (trend_method == "auto") {
  tryCatch(
    estimateDisp(dge, design = design0),
    error = function(e) {
      message("estimateDisp failed with default trend; retrying with trend.method='none': ", e$message)
      estimateDisp(dge, design = design0, trend.method = "none")
    }
  )
} else {
  estimateDisp(dge, design = design0, trend.method = trend_method)
}

# Ajuste del modelo
glm_fit <- glmQLFit(dge, design = design0)

# Obtener combinaciones de grupos
groups <- levels(factor(colData(sce)[[group_var]]))
comparisons <- combn(groups, 2, simplify = FALSE)

# Análisis de expresión diferencial
for (comp in comparisons) {
  contrast <- makeContrasts(contrasts = paste0(make.names(comp[1]), "-", make.names(comp[2])), levels = design0)
  test <- glmQLFTest(glm_fit, contrast = contrast)

  # Extraer y guardar resultados
  result_name <- paste(comp[1], "_vs_", comp[2], sep = "")
  result_folder <- file.path(dir, result_name)
  dir.create(result_folder, showWarnings = FALSE)
  
  top_tags <- topTags(test, n = Inf)
  res <- as.data.frame(top_tags$table)
  write.csv(res, file = file.path(result_folder, "edgeR_all_genes.csv"), row.names = TRUE)

  # Filtrar genes significativos
  sig <- subset(res, FDR < fdr_threshold & abs(logFC) > logFC_threshold)
  write.csv(sig, file = file.path(result_folder, "edgeR_diff_exp_genes.csv"), row.names = TRUE)
  
  # Seleccionar los 20 genes más significativos
  sig_top20 <- head(sig[order(sig$FDR, abs(sig$logFC)), ], 20)

  # Preparar datos para el Volcano Plot
  res$significant <- ifelse(res$FDR < fdr_threshold, "Significativo", "No Significativo")
  res$PValue[res$PValue == 0] <- min(res$PValue[res$PValue > 0], na.rm = TRUE) * 0.1

  if(any(res$PValue == 0)) {
  res$PValue[res$PValue == 0] <- 1e-300
  }

  # Generar y guardar el Volcano Plot
  plot <- EnhancedVolcano(res,
                          lab = rownames(res),
                          x = "logFC",
                          y = "PValue",
                          pCutoff = fdr_threshold,
                          FCcutoff = logFC_threshold,
                          selectLab = rownames(sig_top20),
                          labSize = 5,
                          drawConnectors = TRUE)
  
  png(file.path(result_folder, "Volcano_plot.png"), width = 2000, height = 1500, res = 150)
  print(plot)
  dev.off()
  
  cat("Resultados guardados para:", result_name, "\n")
}
