######################################
#
# prepare_pbmc1k_test_data.R
#
# Descarga PBMC 1k de 10x, genera un subconjunto pequeno y crea
# los inputs minimos para probar la pipeline.
#
######################################

local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

library(Matrix)

cli <- parse_cli_args()
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

n_cells_per_group <- if (!is.null(cli$options$n_cells_per_group)) as.integer(cli$options$n_cells_per_group) else 150L
n_genes <- if (!is.null(cli$options$n_genes)) as.integer(cli$options$n_genes) else 3000L

input_dir <- project_path(project_dir, "input")
raw_dir <- project_path(project_dir, "input", "raw_pbmc1k")
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

url <- "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_filtered_feature_bc_matrix.tar.gz"
tar_file <- file.path(raw_dir, "pbmc_1k_v3_filtered_feature_bc_matrix.tar.gz")

if (!file.exists(tar_file)) {
  download.file(url, tar_file, mode = "wb", quiet = FALSE)
}

matrix_dir <- file.path(raw_dir, "filtered_feature_bc_matrix")
if (!dir.exists(matrix_dir)) {
  utils::untar(tar_file, exdir = raw_dir)
}

matrix_file <- file.path(matrix_dir, "matrix.mtx.gz")
features_file <- file.path(matrix_dir, "features.tsv.gz")
barcodes_file <- file.path(matrix_dir, "barcodes.tsv.gz")

counts <- Matrix::readMM(matrix_file)
features <- read.delim(features_file, header = FALSE, stringsAsFactors = FALSE)
barcodes <- readLines(gzfile(barcodes_file))

gene_type <- if (ncol(features) >= 3) features[[3]] else rep("Gene Expression", nrow(features))
gene_names <- features[[2]]
gene_ids <- features[[1]]

keep_genes <- gene_type == "Gene Expression" & nzchar(gene_names) & !duplicated(gene_names)
counts <- counts[keep_genes, , drop = FALSE]
gene_names <- gene_names[keep_genes]
gene_ids <- gene_ids[keep_genes]

cell_detected <- Matrix::colSums(counts > 0)
selected_cells <- order(cell_detected, decreasing = TRUE)[seq_len(min(length(cell_detected), n_cells_per_group * 2L))]

gene_detected <- Matrix::rowSums(counts[, selected_cells, drop = FALSE] > 0)
selected_genes <- order(gene_detected, decreasing = TRUE)[seq_len(min(length(gene_detected), n_genes))]

counts_small <- as.matrix(counts[selected_genes, selected_cells, drop = FALSE])
rownames(counts_small) <- gene_names[selected_genes]
colnames(counts_small) <- make.unique(barcodes[selected_cells], sep = "_")

control_cells <- seq_len(n_cells_per_group)
treatment_cells <- seq.int(n_cells_per_group + 1L, n_cells_per_group * 2L)

control_file <- file.path(input_dir, "pbmc1k_control_counts.csv")
treatment_file <- file.path(input_dir, "pbmc1k_treatment_counts.csv")
write.csv(counts_small[, control_cells, drop = FALSE], control_file)
write.csv(counts_small[, treatment_cells, drop = FALSE], treatment_file)

sample_sheet <- data.frame(
  sample = c("pbmc_control", "pbmc_treatment"),
  group = c("control", "treatment"),
  counts_file = c(
    "input/pbmc1k_control_counts.csv",
    "input/pbmc1k_treatment_counts.csv"
  )
)
write.table(sample_sheet, file.path(input_dir, "input.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

gene_database <- data.frame(
  Ensembl = gene_ids[selected_genes],
  Description = "",
  Start_position = "",
  End_position = "",
  Strand = "",
  Chromosome_scafold = "",
  GeneName = gene_names[selected_genes],
  EntrezID = ""
)
write.table(
  gene_database,
  project_path(project_dir, "00_sce", "human_genes_38.p14.csv"),
  sep = ";",
  quote = FALSE,
  row.names = FALSE
)

message("Test data ready:")
message("  project_dir: ", project_dir)
message("  input_tsv: ", file.path(input_dir, "input.tsv"))
message("  cells: ", ncol(counts_small))
message("  genes: ", nrow(counts_small))
