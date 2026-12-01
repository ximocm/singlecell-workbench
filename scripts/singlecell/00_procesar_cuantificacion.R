####################
#
# 00_combinar_matrices_conteos.R
#
# Este script combina los conteos de varias muestras en una unica matriz
# 	- Input: directorio a las matrices de conteos.
#	- Output: matriz de conteos para todas las muestras.
#
####################

local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

cli <- parse_cli_args()
if (cli_has_flag(cli, "help")) {
  print_script_help("00 combinar matrices de conteos", c(
    "--project_dir=PATH",
    "--input=PATH        Sample sheet (tsv/csv/txt) con columnas sample, group, counts_file",
    "--config=PATH       Alias de --input",
    "--output_format=mtx|csv   Formato de matrix_counts: mtx (sparse, por defecto) o csv (denso)"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
config_file <- if (!is.null(cli$options$input)) {
  resolve_project_path(cli$options$input, project_dir)
} else if (!is.null(cli$options$config)) {
  resolve_project_path(cli$options$config, project_dir)
} else if (length(cli$positional) > 0) {
  resolve_project_path(cli$positional[1], project_dir)
} else {
  stop("Missing input TSV. Use --input=/path/to/input.tsv")
}

sample_sheet <- read_sample_sheet(config_file)
output_format <- tolower(cli_option(cli, "output_format", "mtx"))
if (!output_format %in% c("mtx", "csv")) {
  stop("Unsupported --output_format=", output_format, ". Use mtx or csv.")
}

matrices <- vapply(sample_sheet$counts_file, resolve_project_path, character(1), project_dir = project_dir)
missing_matrices <- matrices[!file.exists(matrices)]
if (length(missing_matrices) > 0) {
  stop("Missing counts_file entries: ", paste(missing_matrices, collapse = ", "))
}
sample_names <- sample_sheet$sample
grupos <- sample_sheet$group
outdir = project_path(project_dir, "00_sce")

ensure_pipeline_dirs(project_dir)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Inicializar listas vacías para almacenar los resultados
all_cells_metadata <- list()
all_genes_metadata <- list()
all_counts <- list()

for (m in 1:length(matrices)) {
    # Leer los ficheros que contienen las matrices
    sample_name = sample_names[m]

    counts = read_counts_matrix(matrices[m])
    
    # Extraer el nombre de la muestra y añadir sobre el cell_id el nombre de la muestra
    cell_ids = colnames(counts)
    colnames(counts) = paste0(sample_name, ".", colnames(counts))

    # Crear un data frame con los metadatos
    cells = data.frame(cell_id = colnames(counts),
                       barcode = cell_ids,
                       sample = sample_name, 
                       group = grupos[m]
		       )
    
    all_cells_metadata[[sample_name]] <- cells

    # Crear un data frame con los genes
    rownames(counts) = gsub("_\\*","", rownames(counts))
    if (anyDuplicated(rownames(counts))) {
      stop("Duplicated gene ids after name cleanup in sample ", sample_name, ": ", matrices[m])
    }
    genes = data.frame(GeneID = rownames(counts))
    all_genes_metadata[[sample_name]] <- genes 

    # Guardar los conteos
    all_counts[[sample_name]] <- counts
}

# Unir todos los metadatos de células en un solo data frame
cells_metadata <- do.call(rbind, all_cells_metadata)

# Crear un data frame que tenga los genes comunes a todas las muestras
gene_list <- lapply(all_genes_metadata, function(x) x$GeneID)
common_genes <- Reduce(intersect, gene_list)
all_filtered_genes <- data.frame(GeneName = common_genes)

# Filtrar las matrices de conteos para tener solo los genes comunes, en el
# mismo orden en todas las muestras (cbind une por posicion, no por nombre)
filtered_counts <- lapply(all_counts, function(counts) {
  counts[match(common_genes, rownames(counts)), , drop = FALSE]
})

# Combinar matrices de conteos en una sola (sparse)
combined_counts <- do.call(cbind, unname(filtered_counts))

# Guardar resultados en ficheros
counts_file = write_counts_matrix(combined_counts, outdir, format = output_format)
cells_file = file.path(outdir, "metadata_cells.csv")
write.csv(cells_metadata, file = cells_file, row.names = FALSE)
genes_file = file.path(outdir, "metadata_genes.csv")
write.csv(all_filtered_genes, file = genes_file, row.names = FALSE)
