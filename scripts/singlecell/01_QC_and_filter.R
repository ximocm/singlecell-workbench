##########################################
#
# 01_1C_and_filter.R
#
# Este script lee un objeto SCE_raw, realiza el control de calidad y
# filtra células y genes con conteos bajos.
#
############################################

# Pedir al usuario los siguientes argumentos
local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

cli <- parse_cli_args()
if (cli_has_flag(cli, "help")) {
  print_script_help("01 QC and filter", c(
    "--project_dir=PATH",
    "--sce_object=PATH",
    "--prefilter_min_counts=100",
    "--run_doublet_detection=true|false",
    "--dblfinder_by_sample=true|false   scDblFinder por muestra (por defecto true)",
    "--filter_mito=true|false",
    "--mito_nmads=3   Nº de MADs para outliers de ratio mitocondrial, por muestra",
    "--min_counts=500",
    "--min_genes=1000",
    "--min_cells_per_gen=3"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

sce_object = if (!is.null(cli$options$sce_object)) resolve_project_path(cli$options$sce_object, project_dir) else project_path(project_dir, "00_sce", "sce_raw.RData")
output_dir = project_dir
output_dir_name = "01_qc"
min_counts = cli_numeric_option(cli, "min_counts", 500) # Número mínimo de transcritos o conteos que debe tener una célula
min_genes = cli_numeric_option(cli, "min_genes", 1000) # Número mínimo de genes que debe tener una célula
min_cells_per_gen = cli_numeric_option(cli, "min_cells_per_gen", 3) # Número mínimo de células que expresan un gen determinado
prefilter_min_counts = cli_numeric_option(cli, "prefilter_min_counts", 100)
run_doublet_detection = cli_boolean_option(cli, "run_doublet_detection", TRUE)
dblfinder_by_sample = cli_boolean_option(cli, "dblfinder_by_sample", TRUE)
filter_mito = cli_boolean_option(cli, "filter_mito", TRUE)
mito_nmads = cli_numeric_option(cli, "mito_nmads", 3) # Nº de MADs para detectar outliers de ratio mitocondrial (por muestra)
if (mito_nmads <= 0) {
  stop("Invalid --mito_nmads=", mito_nmads, ". Must be > 0.")
}

# Cargar librerías
library(SingleCellExperiment)
library(Matrix)
library(ggplot2)

# Crear directorio de salida
dir <- paste0(output_dir, "/", output_dir_name)
dir.create(dir)

# Cargar objeto SCE y nombrarlo como sce
object <- load(sce_object)
sce <- get(object)

if (!"sample" %in% colnames(colData(sce))) {
  stop("Missing column in colData: sample")
}

# Especificar genes mitocondriales
MT_gene_id <- c(
  "TRNF", "RNR1", "TRNV", "RNR2", "TRNL1", "ND1", "TRNI", "TRNQ", "TRNM", "ND2", "TRNW", "TRNA", "TRNN", "TRNC", "TRNC", "COX1", "TRNS1", "TRND",
  "COX2", "TRNK", "ATP8", "ATP6", "COX3", "TRNG", "ND3", "TRNR", "ND4L", "ND4", "TRNH", "TRNS2", "TRNL2", "ND5", "ND6", "TRNE", "CYTB", "TRNT",
  "TRNP", "ENSG00000210049", "ENSG00000211459", "ENSG00000210077", "ENSG00000210082", "ENSG00000209082", "ENSG00000198888", 
  "ENSG00000210100", "ENSG00000210107", "ENSG00000210112", "ENSG00000198763", "ENSG00000210117", "ENSG00000210127", "ENSG00000210135", "ENSG00000210140", 
  "ENSG00000210144", "ENSG00000198804", "ENSG00000210151", "ENSG00000210154", "ENSG00000198712", "ENSG00000210156", "ENSG00000228253", "ENSG00000198899", 
  "ENSG00000198938", "ENSG00000210164", "ENSG00000198840", "ENSG00000210174", "ENSG00000212907", "ENSG00000198886", "ENSG00000210176", "ENSG00000210184", 
   "ENSG00000210191", "ENSG00000198786", "ENSG00000198695", "ENSG00000210194", "ENSG00000198727", "ENSG00000210195", "ENSG00000210196")

# Calcula parámetros
sce$nCounts = Matrix::colSums(counts(sce))
sce$nFeatures = Matrix::colSums(counts(sce)>0)
mt_genes = rownames(sce)[grep("^MT-",rownames(sce))]
list_genes = rownames(sce)[rownames(sce) %in% MT_gene_id]
mito_genes = unique(c(mt_genes, list_genes))
sce$mito_ratio = Matrix::colSums(counts(sce)[mito_genes, ]) / sce$nCounts
sce <- sce[, sce$nCounts > prefilter_min_counts] # Si da errores, es necesario filtrar la matriz un poco primero antes de estimar los singlets y doblets.

set.seed(123)
if (run_doublet_detection) {
  if (dblfinder_by_sample) {
    # Los dobletes surgen durante el procesado de cada muestra: se detectan por muestra
    sce = scDblFinder::scDblFinder(sce, samples = "sample", verbose = F)
  } else {
    sce = scDblFinder::scDblFinder(sce, verbose = F)
  }
  doublet_table = table(sce$scDblFinder.class)
} else {
  sce$scDblFinder.class <- "singlet"
  doublet_table = table(sce$scDblFinder.class)
}
rowData(sce)$nCells <- Matrix::rowSums(counts(sce)>0)


# Visualización previa al control de calidad
colData(sce)$group = factor(colData(sce)$group)
file_1 = paste0(dir, "/library_size.png")
png(file_1, width = 3000, height = 2000, res = 300); scater::plotColData(sce, y = "nCounts",x = "sample", colour_by = "group")+xlab("Samples")+ylab("Library size"); dev.off()
file_2 = paste0(dir, "/nFeatures.png")
png(file_2, width = 3000, height = 2000, res = 300); scater::plotColData(sce, y = "nFeatures",x = "sample", colour_by = "group")+xlab("Samples")+ylab("Number of expressed genes"); dev.off()
file_3 = paste0(dir, "/ratio_mt.png")
png(file_3, width = 3000, height = 2000, res = 300); scater::plotColData(sce, y = "mito_ratio",x = "sample", colour_by = "group")+xlab("Samples")+ylab("Ratio of mitochondrial genes"); dev.off()

# Número de células por muestra y fracción de dobletes por muestra
ggplot(as.data.frame(colData(sce)), aes(x = sample, fill = group)) +
  geom_bar() +
  xlab("Sample") + ylab("Number of cells") +
  theme_bw()
ggsave(filename = paste0(dir, "/cells_per_sample.png"), width = 10, height = 8, dpi = 300)

ggplot(as.data.frame(colData(sce)), aes(x = sample, fill = scDblFinder.class)) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::label_percent()) +
  xlab("Sample") + ylab("Fraction of cells") +
  labs(fill = "Cell classification") +
  theme_bw()
ggsave(filename = paste0(dir, "/doublets_per_sample.png"), width = 10, height = 8, dpi = 300)


# Filtrar matriz de conteos
keep_nCounts = sce$nCounts > min_counts
keep_nFeatures = sce$nFeatures > min_genes
keep_singlet = sce$scDblFinder.class == "singlet"
# Outliers de ratio mitocondrial identificados dentro de cada muestra
keep_mito = if (filter_mito) !scuttle::isOutlier(sce$mito_ratio, type = "higher", batch = sce$sample, nmads = mito_nmads) else rep(TRUE, ncol(sce))

keep_cells = keep_nCounts & keep_nFeatures & keep_mito & keep_singlet
keep_cells_table = table(keep_cells)
filtered_cells = as.numeric(keep_cells_table["FALSE"])

keep_genes = rowData(sce)$nCells > min_cells_per_gen
keep_genes_table = table(keep_genes)
filtered_genes = as.numeric(keep_genes_table["FALSE"])

# Inspección de las decisiones de filtrado (keep/discard) por muestra
sce$keep_cells = ifelse(keep_cells, "keep", "discard")
scater::plotColData(sce, y = "nCounts", x = "sample", colour_by = "keep_cells") +
  xlab("Sample") + ylab("Library size") +
  geom_hline(yintercept = min_counts, colour = "black", linetype = "dashed") +
  scale_colour_manual(values = c("keep" = "grey", "discard" = "red"))
ggsave(filename = paste0(dir, "/library_size_filter.png"), width = 10, height = 8, dpi = 300)

scater::plotColData(sce, y = "nFeatures", x = "sample", colour_by = "keep_cells") +
  xlab("Sample") + ylab("Number of expressed genes") +
  geom_hline(yintercept = min_genes, colour = "black", linetype = "dashed") +
  scale_colour_manual(values = c("keep" = "grey", "discard" = "red"))
ggsave(filename = paste0(dir, "/nFeatures_filter.png"), width = 10, height = 8, dpi = 300)

scater::plotColData(sce, y = "mito_ratio", x = "sample", colour_by = "keep_cells") +
  xlab("Sample") + ylab("Ratio of mitochondrial genes") +
  scale_colour_manual(values = c("keep" = "grey", "discard" = "red"))
ggsave(filename = paste0(dir, "/ratio_mt_filter.png"), width = 10, height = 8, dpi = 300)
sce$keep_cells = NULL

sce.filt = sce[keep_genes, keep_cells]

dim_raw = dim(sce)
dim_filt = dim(sce.filt)

# Salida de resultados
output_file = paste0(dir, "/Filter_results.txt")
file_conn = file(output_file, open = "wt")

writeLines("Dim raw SCE (genes and cells):", file_conn)
cat(dim(sce), "\n", file = file_conn)

writeLines("\nSinglets y doublets:", file_conn)
capture.output(doublet_table, file = file_conn)

writeLines("\nFiltered cells:", file_conn)
capture.output(filtered_cells, file = file_conn)

writeLines("\nFiltered genes:", file_conn)
capture.output(filtered_genes, file = file_conn)

writeLines("\nDim filtered SCE (genes and cells):", file_conn)
cat(dim(sce.filt), "\n", file = file_conn)

close(file_conn)

sce_out = paste0(dir, "/sce_filtered.RData")
save(sce.filt, file = sce_out)
