######################################
#
# 09.3_pseudobulk_DESeq2.R
#
# Expresion diferencial con DESeq2 sobre agregados pseudobulk: los conteos
# crudos se suman por muestra biologica (y subpoblacion opcional) y las
# muestras son los replicados del modelo. Alternativa a los tests a nivel
# de celula de 09.1_edgeR.R y 09.2_MAST.R.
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
  print_script_help("09 DESeq2 pseudobulk", c(
    "--project_dir=PATH",
    "--sce_object=PATH",
    "--group_var=group",
    "--sample_var=sample",
    "--subset_var=",
    "--subset_value=",
    "--fdr_threshold=0.05",
    "--logFC_threshold=0.5",
    "--min_cells_per_sample=10",
    "--min_samples_per_group=2"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

sce_object = if (!is.null(cli$options$sce_object)) resolve_project_path(cli$options$sce_object, project_dir) else project_path(project_dir, "05_celltype", "sce_celltype.RData")
group_var = cli_option(cli, "group_var", "group") # Variable de condicion a comparar (nivel de muestra)
sample_var = cli_option(cli, "sample_var", "sample") # Variable de muestra biologica (replicado del pseudobulk)
subset_var = cli_option(cli, "subset_var", "") # Variable opcional de subpoblacion (p. ej. cell_type)
subset_value = cli_option(cli, "subset_value", "") # Valor concreto de subset_var; vacio: todos los niveles
fdr_threshold = cli_numeric_option(cli, "fdr_threshold", 0.05)
logFC_threshold = cli_numeric_option(cli, "logFC_threshold", 0.5)
min_cells_per_sample = as.integer(cli_numeric_option(cli, "min_cells_per_sample", 10))
min_samples_per_group = as.integer(cli_numeric_option(cli, "min_samples_per_group", 2))

if (identical(group_var, sample_var)) {
  stop("group_var and sample_var must be different columns: ", group_var)
}
if (min_cells_per_sample < 1) {
  stop("min_cells_per_sample must be >= 1")
}
if (min_samples_per_group < 1) {
  stop("min_samples_per_group must be >= 1")
}
if (!nzchar(subset_var) && nzchar(subset_value)) {
  stop("subset_value requires subset_var")
}

# Cargar paquetes necesarios
library(DESeq2)
library(SingleCellExperiment)
library(Matrix)
library(EnhancedVolcano)

# Cargar el objeto SCE
object <- load(sce_object)
sce <- get(object)

for (column in c(group_var, sample_var)) {
  if (!column %in% colnames(colData(sce))) {
    stop("Missing column in colData: ", column)
  }
}
if (nzchar(subset_var) && !subset_var %in% colnames(colData(sce))) {
  stop("Missing column in colData: ", subset_var)
}

# Crear directorio de salida
output_root = project_path(project_dir, "09_deg", "DESeq2_pseudobulk")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

safe_name <- function(x) {
  name = gsub("[^A-Za-z0-9._-]", "_", x)
  ifelse(nzchar(name), name, "subset")
}

# Determina las subpoblaciones a analizar.
if (!nzchar(subset_var)) {
  subsets = list(list(label = "all_cells", value = NULL))
} else {
  subset_levels = unique(as.character(colData(sce)[[subset_var]]))
  subset_levels = subset_levels[!is.na(subset_levels)]
  if (nzchar(subset_value)) {
    if (!subset_value %in% subset_levels) {
      stop("subset_value not found in ", subset_var, ": ", subset_value)
    }
    subset_levels = subset_value
  }
  subsets = lapply(subset_levels, function(value) list(label = safe_name(value), value = value))
}

skip_subset <- function(dir, reason, extra = character()) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(
    c("DESeq2 skipped.", paste0("Reason: ", reason), extra),
    con = file.path(dir, "DESeq2_skipped.txt")
  )
  message("DESeq2 pseudobulk skipped in ", dir, ": ", reason)
}

run_pseudobulk <- function(subset) {
  dir = file.path(output_root, subset$label)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)

  cells_keep = rep(TRUE, ncol(sce))
  if (!is.null(subset$value)) {
    cells_keep = !is.na(colData(sce)[[subset_var]]) & as.character(colData(sce)[[subset_var]]) == subset$value
  }
  sub = sce[, cells_keep, drop = FALSE]
  if (ncol(sub) == 0) {
    skip_subset(dir, "no cells in subset")
    return(invisible(NULL))
  }

  sample_ids = as.character(colData(sub)[[sample_var]])
  group_ids = as.character(colData(sub)[[group_var]])
  if (any(is.na(sample_ids)) || any(is.na(group_ids))) {
    stop("NA values in ", sample_var, " or ", group_var, " for subset ", subset$label)
  }

  # Aviso si una muestra aporta celulas a varias condiciones: los pseudobulks
  # dejarian de ser independientes entre grupos.
  mixed = names(which(tapply(group_ids, sample_ids, function(x) length(unique(x))) > 1))
  if (length(mixed) > 0) {
    message("Warning: samples with cells in several groups of ", group_var, ": ", paste(mixed, collapse = ", "))
  }

  # Filtrado de muestras con pocas celulas dentro de la subpoblacion
  key = paste(sample_ids, group_ids, sep = " | ")
  cells_per_key = table(key)
  valid_keys = names(cells_per_key[cells_per_key >= min_cells_per_sample])
  if (length(valid_keys) == 0) {
    skip_subset(dir, paste0("no sample with >= ", min_cells_per_sample, " cells in subset"),
                capture.output(print(cells_per_key)))
    return(invisible(NULL))
  }
  cells_keep = key %in% valid_keys
  sub = sub[, cells_keep, drop = FALSE]
  key = key[cells_keep]
  sample_ids = sample_ids[cells_keep]
  group_ids = group_ids[cells_keep]

  # Agregado pseudobulk: suma de conteos crudos por (muestra, grupo)
  key_factor = factor(key, levels = valid_keys)
  aggregation = Matrix::sparse.model.matrix(~ 0 + key_factor)
  colnames(aggregation) = valid_keys
  pb = as.matrix(counts(sub) %*% aggregation)
  storage.mode(pb) = "integer"

  key_sample = tapply(sample_ids, key, function(x) x[1])[valid_keys]
  key_group = tapply(group_ids, key, function(x) x[1])[valid_keys]

  # Grupos con suficientes muestras biologicas independientes
  group_sample_counts = tapply(key_sample, key_group, function(x) length(unique(x)))
  valid_groups = names(group_sample_counts[group_sample_counts >= min_samples_per_group])
  if (length(valid_groups) < 2) {
    skip_subset(dir, paste0("need at least two groups with >=", min_samples_per_group, " samples in ", group_var),
                capture.output(print(group_sample_counts)))
    return(invisible(NULL))
  }
  group_keep = key_group %in% valid_groups
  pb = pb[, group_keep, drop = FALSE]
  key_sample = key_sample[group_keep]
  key_group = droplevels(factor(key_group[group_keep], levels = valid_groups))

  # Filtro de genes poco expresos en los pseudobulks
  keep_genes = rowSums(pb >= 10) >= 2
  if (sum(keep_genes) < 2) {
    skip_subset(dir, "not enough expressed genes in pseudobulk counts")
    return(invisible(NULL))
  }
  pb = pb[keep_genes, , drop = FALSE]

  # Modelo DESeq2 con la condicion como variable a comparar
  col_data = data.frame(condition = key_group, sample = key_sample, row.names = colnames(pb))
  dds = DESeq2::DESeqDataSetFromMatrix(countData = pb, colData = col_data, design = ~ condition)
  dds = DESeq2::DESeq(dds, quiet = TRUE)

  # Análisis de expresión diferencial por pares de grupos
  groups = levels(key_group)
  comparisons = combn(groups, 2, simplify = FALSE)

  for (comp in comparisons) {
    result = DESeq2::results(dds, contrast = c("condition", comp[1], comp[2]))
    res = as.data.frame(result)
    res$logFC = res$log2FoldChange
    res$PValue = res$pvalue

    result_name <- paste(comp[1], "_vs_", comp[2], sep = "")
    result_folder <- file.path(dir, safe_name(result_name))
    dir.create(result_folder, recursive = TRUE, showWarnings = FALSE)

    write.csv(res, file = file.path(result_folder, "DESeq2_all_genes.csv"), row.names = TRUE)

    # Filtrar genes significativos
    sig <- subset(res, !is.na(padj) & padj < fdr_threshold & abs(logFC) > logFC_threshold)
    write.csv(sig, file = file.path(result_folder, "DESeq2_diff_exp_genes.csv"), row.names = TRUE)

    # Seleccionar los 20 genes más significativos
    sig_top20 <- head(sig[order(sig$padj, abs(sig$logFC)), ], 20)

    # Preparar datos para el Volcano Plot
    res$significant <- ifelse(!is.na(res$padj) & res$padj < fdr_threshold, "Significativo", "No Significativo")
    pvalue_zero = !is.na(res$PValue) & res$PValue == 0
    res$PValue[pvalue_zero] <- 1e-300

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

    cat("Resultados guardados para:", subset$label, result_name, "\n")
  }
}

for (subset in subsets) {
  run_pseudobulk(subset)
}
