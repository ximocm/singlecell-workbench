####################
#
# 00_Crear_objeto_SCE.R
#
# Este script genera un objeto SCE
#       - Input: matriz de conteos, metadatos celulares y metadatos génicos.
#       - Output: objeto sce basado en las cuentas crudas de la matriz.
#
####################

local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

cli <- parse_cli_args()
if (cli_has_flag(cli, "help")) {
  print_script_help("00 crear objeto SCE", c(
    "--project_dir=PATH",
    "--counts=PATH         Matriz de conteos: texto delimitado (csv/tsv/txt[.gz]), mtx(.gz) o directorio 10x. Tambien acepta stem sin extension (p. ej. 00_sce/matrix_counts)",
    "--features=PATH       Sidecar de genes para mtx (por defecto se descubre junto al mtx)",
    "--barcodes=PATH       Sidecar de celulas para mtx (por defecto se descubre junto al mtx)",
    "--cells_metadata=PATH Metadata celular (csv)",
    "--genes_metadata=PATH Metadata genica (csv)"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

# Input data
ruta_conteos = resolve_counts_artifact(if (!is.null(cli$options$counts)) resolve_project_path(cli$options$counts, project_dir) else project_path(project_dir, "00_sce", "matrix_counts"))
features = if (!is.null(cli$options$features)) resolve_project_path(cli$options$features, project_dir) else NULL
barcodes = if (!is.null(cli$options$barcodes)) resolve_project_path(cli$options$barcodes, project_dir) else NULL
ruta_metadata_celular = if (!is.null(cli$options$cells_metadata)) resolve_project_path(cli$options$cells_metadata, project_dir) else project_path(project_dir, "00_sce", "metadata_cells.csv") # Los nombres de las filas deben coincidir los nombres de las columnas.
# Es necesario modificar estos nombres para que tenga cada cell_id sea cell_id = Donor_actg..., así, aunque haya barcodes igaules en diferentes muestras, tendrán un nombre de file/columna diferente y único.
ruta_metadata_genes = if (!is.null(cli$options$genes_metadata)) resolve_project_path(cli$options$genes_metadata, project_dir) else project_path(project_dir, "00_sce", "metadata_genes_anotados.csv") # Los nombres de las filas debe coincidir con los nombres de las filas de la matriz de conteos.

out_dir = project_path(project_dir, "00_sce")

raw_counts = read_counts_matrix(ruta_conteos, features = features, barcodes = barcodes)
cells_metadata = read.csv(ruta_metadata_celular, header = TRUE, row.names = 1, check.names = FALSE)
genes_metadata = read.csv(ruta_metadata_genes, header = TRUE, row.names = 1, check.names = FALSE)

# Validar la correspondencia de identificadores antes de crear el SCE
check_ids_match <- function(counts_ids, meta_ids, what, meta_file) {
  if (length(counts_ids) != length(meta_ids)) {
    stop("Number of ", what, " differs: counts has ", length(counts_ids), " but ", meta_file, " has ", length(meta_ids), ".")
  }
  if (!identical(counts_ids, meta_ids)) {
    i <- which(counts_ids != meta_ids)[1]
    stop(what, " ids mismatch between counts and ", meta_file, " at position ", i, ": counts='", counts_ids[i], "' vs metadata='", meta_ids[i], "'.")
  }
}
check_ids_match(rownames(raw_counts), rownames(genes_metadata), "Gene", ruta_metadata_genes)
check_ids_match(colnames(raw_counts), rownames(cells_metadata), "Cell", ruta_metadata_celular)

# Crear objeto SCE (counts sparse dgCMatrix, formato optimo por defecto)
sce = SingleCellExperiment::SingleCellExperiment(assays = list(counts = raw_counts), rowData = genes_metadata, colData = cells_metadata)
file_out = file.path(out_dir, "sce_raw.RData")
save(sce, file = file_out)
