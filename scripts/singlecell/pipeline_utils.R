script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg) == 0) {
    return(normalizePath(".", mustWork = TRUE))
  }
  dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE))
}

parse_cli_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  opts <- list()
  pos <- character()

  for (arg in args) {
    if (grepl("^--[^=]+=", arg)) {
      key <- sub("^--([^=]+)=.*$", "\\1", arg)
      value <- sub("^--[^=]+=", "", arg)
      opts[[key]] <- value
    } else {
      pos <- c(pos, arg)
    }
  }

  list(options = opts, positional = pos)
}

cli_has_flag <- function(cli, key) {
  paste0("--", key) %in% cli$positional || !is.null(cli$options[[key]])
}

print_script_help <- function(title, options) {
  cat(title, "\n\n", sep = "")
  cat("Options:\n")
  for (option in options) {
    cat("  ", option, "\n", sep = "")
  }
}

cli_option <- function(cli, key, default = "") {
  if (!is.null(cli$options[[key]])) {
    return(cli$options[[key]])
  }
  default
}

cli_numeric_option <- function(cli, key, default) {
  value <- cli_option(cli, key, as.character(default))
  parsed <- suppressWarnings(as.numeric(value))
  if (is.na(parsed)) {
    stop("Invalid numeric option --", key, "=", value)
  }
  parsed
}

cli_boolean_option <- function(cli, key, default) {
  value <- tolower(cli_option(cli, key, as.character(default)))
  if (value %in% c("true", "t", "1", "yes", "y", "si", "sí")) {
    return(TRUE)
  }
  if (value %in% c("false", "f", "0", "no", "n")) {
    return(FALSE)
  }
  stop("Invalid boolean option --", key, "=", value)
}

project_dir_from_args <- function(cli = parse_cli_args()) {
  if (!is.null(cli$options$project_dir)) {
    return(normalizePath(cli$options$project_dir, mustWork = FALSE))
  }

  cwd <- normalizePath(getwd(), mustWork = TRUE)
  if (basename(cwd) == "singlecell_scripts") {
    return(dirname(cwd))
  }
  cwd
}

is_absolute_path <- function(path) {
  grepl("^/", path) || grepl("^[A-Za-z]:[/\\\\]", path)
}

project_path <- function(project_dir, ...) {
  file.path(project_dir, ...)
}

resolve_project_path <- function(path, project_dir) {
  if (is_absolute_path(path)) {
    return(path)
  }
  file.path(project_dir, path)
}

ensure_pipeline_dirs <- function(project_dir) {
  dir.create(project_dir, recursive = TRUE, showWarnings = FALSE)

  dirs <- c(
    "00_sce",
    "01_qc",
    "02_normalization",
    "03_hvg",
    "04_dimred",
    "05_celltype",
    "06_trajectory",
    "07_communication",
    "08_markers",
    "09_deg",
    "10_gsea"
  )

  for (dir in project_path(project_dir, dirs)) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  }
}

require_columns <- function(df, cols, file) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    stop(file, " missing columns: ", paste(missing, collapse = ", "))
  }
}

# ---------------------------------------------------------------------------
# Counts matrix I/O
#
# Entrada soportada (matriz de conteos por muestra):
#   - Texto delimitado: .csv/.tsv/.txt/.tab, con .gz opcional. Separador
#     autodetectado en la cabecera (tabulador, coma o punto y coma).
#   - Matrix Market: .mtx o .mtx.gz, con sidecars features/genes y
#     barcodes/cells (tsv, .gz opcional) descubiertos junto al fichero o
#     indicados explicitamente.
#   - Directorio con layout 10x: matrix.mtx(.gz) + features/genes.tsv(.gz) +
#     barcodes.tsv(.gz).
# La matriz se devuelve siempre como dgCMatrix sparse con rownames = ids de
# gen (primera columna del sidecar o primera columna del texto) y colnames =
# ids de celula.
# ---------------------------------------------------------------------------

is_mtx_path <- function(path) {
  grepl("[.]mtx([.]gz)?$", path, ignore.case = TRUE)
}

detect_separator <- function(path) {
  con <- if (grepl("[.]gz$", path, ignore.case = TRUE)) gzfile(path, open = "rb") else file(path, open = "rb")
  on.exit(close(con), add = TRUE)
  header <- readLines(con, n = 1L, warn = FALSE)
  if (length(header) == 0) {
    stop("Empty file: ", path)
  }
  candidates <- c("\t", ",", ";")
  occurrences <- vapply(candidates, function(sep) {
    nchar(header) - nchar(gsub(sep, "", header, fixed = TRUE))
  }, integer(1))
  if (max(occurrences) == 0) {
    stop("No delimiter (tab, comma, semicolon) found in header of: ", path)
  }
  candidates[[which.max(occurrences)]]
}

counts_dir_matrix_file <- function(dir) {
  candidates <- file.path(dir, c("matrix.mtx", "matrix.mtx.gz"))
  found <- candidates[file.exists(candidates)]
  if (length(found) == 0) {
    stop("No matrix.mtx(.gz) found in counts directory: ", dir)
  }
  found[[1]]
}

find_counts_sidecar <- function(mtx_path, kind = c("features", "barcodes")) {
  kind <- match.arg(kind)
  dir <- dirname(mtx_path)
  stem <- sub("[.]mtx([.]gz)?$", "", basename(mtx_path))
  names <- switch(kind,
    features = c("features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz"),
    barcodes = c("barcodes.tsv", "barcodes.tsv.gz", "cells.tsv", "cells.tsv.gz")
  )
  candidates <- c(file.path(dir, paste0(stem, ".", names)), file.path(dir, names))
  found <- candidates[file.exists(candidates)]
  if (length(found) == 0) {
    return(NULL)
  }
  found[[1]]
}

read_counts_names <- function(path) {
  # Sin cabecera; la primera columna es el identificador (convencion 10x).
  df <- read.table(path, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                   check.names = FALSE, quote = "", comment.char = "")
  if (ncol(df) < 1) {
    stop("Sidecar file without columns: ", path)
  }
  ids <- as.character(df[[1]])
  if (any(!nzchar(ids))) {
    stop("Sidecar file with empty identifiers: ", path)
  }
  ids
}

read_counts_matrix <- function(path, features = NULL, barcodes = NULL) {
  if (!file.exists(path) && !dir.exists(path)) {
    stop("Counts file not found: ", path)
  }
  if (dir.exists(path)) {
    path <- counts_dir_matrix_file(path)
  }

  if (is_mtx_path(path)) {
    counts <- as(Matrix::readMM(path), "CsparseMatrix")
    features_file <- if (!is.null(features)) features else find_counts_sidecar(path, "features")
    barcodes_file <- if (!is.null(barcodes)) barcodes else find_counts_sidecar(path, "barcodes")
    if (is.null(features_file) || is.null(barcodes_file)) {
      stop("MTX counts need features and barcodes sidecars (features.tsv/genes.tsv and barcodes.tsv, optionally gz): ", path)
    }
    rownames(counts) <- read_counts_names(features_file)
    colnames(counts) <- read_counts_names(barcodes_file)
  } else {
    sep <- detect_separator(path)
    df <- read.table(path, header = TRUE, sep = sep, row.names = 1, check.names = FALSE,
                     quote = "\"", comment.char = "")
    counts <- Matrix::Matrix(as.matrix(df), sparse = TRUE)
  }

  if (nrow(counts) == 0 || ncol(counts) == 0) {
    stop("Empty counts matrix: ", path)
  }
  if (anyDuplicated(rownames(counts))) {
    stop("Duplicated gene ids in counts matrix: ", path)
  }
  if (anyDuplicated(colnames(counts))) {
    stop("Duplicated cell ids in counts matrix: ", path)
  }
  counts
}

# Resuelve la representacion de un artefacto de conteos. Acepta fichero,
# directorio 10x o stem sin extension (p. ej. 00_sce/matrix_counts), y si la
# ruta pedida no existe prueba las representaciones alternas conocidas.
resolve_counts_artifact <- function(path) {
  if (dir.exists(path) || file.exists(path)) {
    return(path)
  }
  stem <- sub("[.](csv|mtx)([.]gz)?$", "", path)
  candidates <- c(stem, paste0(stem, ".csv"), paste0(stem, ".mtx"), paste0(stem, ".mtx.gz"))
  for (candidate in unique(candidates)) {
    if (dir.exists(candidate) || file.exists(candidate)) {
      message("Counts artifact not found at ", path, ". Using ", candidate)
      return(candidate)
    }
  }
  stop("Counts artifact not found: ", path, "\nTried: ", paste(unique(candidates), collapse = ", "))
}

# Escribe la matriz combinada en el formato indicado:
#   mtx (por defecto, sparse): directorio <out_dir>/<stem>/ con matrix.mtx,
#     features.tsv (id, nombre) y barcodes.tsv (layout 10x).
#   csv (denso): fichero <out_dir>/<stem>.csv.
write_counts_matrix <- function(counts, out_dir, format = c("mtx", "csv"), stem = "matrix_counts") {
  format <- match.arg(format)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (format == "mtx") {
    artifact <- file.path(out_dir, stem)
    dir.create(artifact, recursive = TRUE, showWarnings = FALSE)
    Matrix::writeMM(counts, file.path(artifact, "matrix.mtx"))
    features <- data.frame(id = rownames(counts), name = rownames(counts), stringsAsFactors = FALSE)
    write.table(features, file.path(artifact, "features.tsv"), sep = "\t", quote = FALSE,
                row.names = FALSE, col.names = FALSE)
    writeLines(colnames(counts), file.path(artifact, "barcodes.tsv"))
  } else {
    artifact <- file.path(out_dir, paste0(stem, ".csv"))
    # CSV es un formato denso: se materializa la matriz solo para escribir.
    write.csv(as.matrix(counts), artifact)
  }
  artifact
}

read_sample_sheet <- function(path) {
  sep <- detect_separator(path)
  df <- read.table(path, header = TRUE, sep = sep, stringsAsFactors = FALSE,
                   check.names = FALSE, quote = "\"", comment.char = "")
  require_columns(df, c("sample", "group", "counts_file"), path)
  df
}
