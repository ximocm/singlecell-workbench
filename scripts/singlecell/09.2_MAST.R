###########################################
#
# Análisis de expresión diferencial con MAST
# Requiere que rowData tenga las variables End_position y Start_position.
#
###########################################


# Pedir al usuario los siguientes argumentos
local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

cli <- parse_cli_args()
if (cli_has_flag(cli, "help")) {
  print_script_help("09 MAST", c(
    "--project_dir=PATH",
    "--sce_object=PATH",
    "--group_var=cell_subtype",
    "--method_adjust=BH",
    "--adj_pvalue_thresold=0.05",
    "--min_cells_per_group=2",
    "--volcano_pCutoff=0.05",
    "--volcano_FCcutoff=0.5"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

sce_object = if (!is.null(cli$options$sce_object)) resolve_project_path(cli$options$sce_object, project_dir) else project_path(project_dir, "05_celltype", "sce_celltype.RData")
output_dir = project_dir
output_dir_name = file.path("09_deg", "MAST_celltype")
group_var = cli_option(cli, "group_var", "cell_subtype") # Variable que tiene la condición que queremos comparar
method_adjust = cli_option(cli, "method_adjust", "BH")
adj_pvalue_thresold = cli_numeric_option(cli, "adj_pvalue_thresold", 0.05)
min_cells_per_group = as.integer(cli_numeric_option(cli, "min_cells_per_group", 2))
volcano_pCutoff = cli_numeric_option(cli, "volcano_pCutoff", 0.05)
volcano_FCcutoff = cli_numeric_option(cli, "volcano_FCcutoff", 0.5)

# Cargar paquetes
library(MAST)
library(dplyr)
library(EnhancedVolcano)
library(SingleCellExperiment)
library(edgeR)

# Cargar el objeto SCE
object <- load(sce_object)
sce <- get(object)

# Crear directorio de salida
dir <- paste0(output_dir, "/", output_dir_name)
dir.create(dir, recursive = TRUE, showWarnings = FALSE)

skip_mast <- function(reason) {
  message("MAST skipped. ", reason)
  writeLines(
    c(
      "MAST skipped.",
      paste0("Reason: ", reason)
    ),
    con = file.path(dir, "MAST_skipped.txt")
  )
  quit(save = "no", status = 0)
}

if (!group_var %in% colnames(colData(sce))) {
  stop("Missing column in colData: ", group_var)
}

group_counts <- table(factor(colData(sce)[[group_var]]))
valid_groups <- names(group_counts[group_counts >= min_cells_per_group])
if (length(valid_groups) < 2) {
  skip_mast(paste0("need at least two groups with >=", min_cells_per_group, " cells in ", group_var, "."))
}

sce <- sce[, colData(sce)[[group_var]] %in% valid_groups]

# Comprobar niveles de variable 
sce[[group_var]] = make.names(sce[[group_var]])

# Crear objeto SingleCellAssay
sca = MAST::SceToSingleCellAssay(sce)
rowData(sca)$primerid = rownames(sca)

# Calcular inputs
    # Número de genes expresados
cdr2 = colSums(assay(sca)>0)
colData(sca)$cngeneson = scale(cdr2)

    # Convertir la matriz de conteos crudos en un matriz log2(TMP + 1)
tpm = function(counts, len) {
        x = counts / len
        return(t(t(x)*1e6/colSums(x)))
}

# Convertir a matriz
conteos_matriz = as.matrix(assay(sca, "counts"))

# Obtener nombre de genes y calcular su tamaño
gene_names = rownames(sca)
gene_len = rowData(sca)$End_position - rowData(sca)$Start_position + 1
gene_len[is.na(gene_len) | gene_len == 0] <- 1 
rowData(sca)$gene_len = gene_len

# Calcular tmp y transformar logarítmicamente
tpm.counts = tpm(counts = conteos_matriz, len = gene_len)
log2tpm.counts = log2(tpm.counts + 1)
assay(sca, "log2tpm") = log2tpm.counts

# Modelar el factor y ajustar
sca[[group_var]] <- factor(sca[[group_var]])
levels_group <- levels(sca[[group_var]])
formula = as.formula(paste("~ 0 +", group_var, " + cngeneson"))
#formula = as.formula(paste("~ 0 +", paste("`", group_var, "`", sep = ""), " + cngeneson"))
zlm_model = tryCatch(
  MAST::zlm(formula = formula,
            sca = sca,
            exprs_value = "log2tpm"),
  error = function(e) {
    skip_mast(paste0("model fit failed: ", e$message))
  }
)

# Realizar comparaciones por pares
comparisons <- combn(levels_group, 2, simplify = FALSE)
for (comp in comparisons) {
    contrast <- paste0(group_var, comp[1], " - ", group_var, comp[2])
    test_results <- tryCatch(
      MAST::lrTest(zlm_model, Hypothesis(contrast)),
      error = function(e) {
        message("Skipping comparison ", comp[1], " vs ", comp[2], ": ", e$message)
        NULL
      }
    )
    if (is.null(test_results)) next

    # Extraer resultados
    results <- data.frame(gene_id = rownames(test_results))
    results$lambda <- test_results[,3,1]
    results$p.value <- test_results[,3,3]
    results$p.adjusted <- p.adjust(results$p.value, method = method_adjust)

    # Calcular CPM y logFC
    cpm_case <- edgeR::cpm(counts(sce))[results$gene_id, sce[[group_var]] == comp[1]] + 1
    cpm_control <- edgeR::cpm(counts(sce))[results$gene_id, sce[[group_var]] == comp[2]] + 1
    results$logFC <- log2(rowMeans(cpm_case)/rowMeans(cpm_control))
    
    # Filtrar genes significativos
    sig <- results[results$p.adjusted < adj_pvalue_thresold,]
    
    # Guardar resultados
    result_folder <- file.path(dir, paste(comp[1], "vs", comp[2], sep="_"))
    dir.create(result_folder, showWarnings = FALSE)
    write.csv(results, file = file.path(result_folder, "MAST_all_genes.csv"), row.names = FALSE)
    write.csv(sig, file = file.path(result_folder, "MAST_significant_genes.csv"), row.names = FALSE)

    # Graficar Volcano Plot
    results$significant <- ifelse(results$p.adjusted < adj_pvalue_thresold, "Significativo", "No Significativo")
    results$p.value[results$p.value == 0] <- min(results$p.value[results$p.value > 0], na.rm = TRUE) * 0.1
    if(any(results$p.value == 0)) {
     results$p.value[ results$p.value == 0] <- 1e-300
    }
    plot <- EnhancedVolcano(results,
                            lab = results$gene_id,
                            x = "logFC",
                            y = "p.value",
                            pCutoff = volcano_pCutoff,
                            FCcutoff = volcano_FCcutoff,
                            selectLab = head(results$gene_id[order(results$p.adjusted)], 20),
                            labSize = 5,
                            drawConnectors = TRUE,
                            boxedLabels = FALSE)
    
    png(file.path(result_folder, "Volcano_plot.png"), width = 2000, height = 1500, res = 150)
    print(plot)
    dev.off()
    
    cat("Resultados de comparación guardados para:", comp[1], "vs", comp[2], "\n")
}
