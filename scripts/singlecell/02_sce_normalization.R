######################################
#
# 02_data_normalization.R
#
# Este script normaliza conteos y permite visualizar datos normalizados.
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
  print_script_help("02 SCE normalization", c(
    "--project_dir=PATH",
    "--sce_object=PATH",
    "--normalization_method=deconvolution|librarySizeFactors|auto",
    "--plot_group_var=group"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

sce_object = if (!is.null(cli$options$sce_object)) resolve_project_path(cli$options$sce_object, project_dir) else project_path(project_dir, "01_qc", "sce_filtered.RData")
output_dir = project_dir
output_dir_name = "02_normalization"
normalization_method = cli_option(cli, "normalization_method", "auto")
plot_group_var = cli_option(cli, "plot_group_var", "group")
if (!normalization_method %in% c("deconvolution", "librarySizeFactors", "auto")) {
  stop("Unsupported normalization_method: ", normalization_method)
}

library(scuttle)
library(scran)
library(SingleCellExperiment)
library(ggplot2)

# Cargar el objeto SCE
object <- load(sce_object)
sce.filt <- get(object)

if (!plot_group_var %in% colnames(colData(sce.filt))) {
  stop("Missing column in colData: ", plot_group_var)
}

compute_deconvolution <- function() {
  min_size <- max(10, min(100, floor(ncol(sce.filt) / 2)))
  clusters <- scran::quickCluster(sce.filt, min.size = min_size)
  sce.filt <<- scran::computeSumFactors(sce.filt, clusters = clusters)
  sizeFactors(sce.filt)
}

size_factors <- switch(
  normalization_method,
  deconvolution = compute_deconvolution(),
  librarySizeFactors = scuttle::librarySizeFactors(sce.filt),
  auto = tryCatch(
    compute_deconvolution(),
    error = function(e) {
      message("quickCluster/computeSumFactors failed; using librarySizeFactors: ", e$message)
      scuttle::librarySizeFactors(sce.filt)
    }
  )
)

sce.filt <- scuttle::logNormCounts(sce.filt, assay.type = "counts", size.factors = size_factors, log = TRUE)
sce.filt@colData$nCountnorm = Matrix::colSums(logcounts(sce.filt))

# Convertir la variable de grupo a factor
colData(sce.filt)[[plot_group_var]] = factor(colData(sce.filt)[[plot_group_var]])
metadata = as.data.frame(sce.filt@colData)

# Visualizar la normalización
dir <- paste0(output_dir, "/", output_dir_name)
dir.create(dir)

plot1_file <- paste0(dir, "/before_normalization.png")
plot2_file <- paste0(dir, "/after_normalization.png")

plot1 = ggplot(metadata, aes(x=.data[[plot_group_var]], y=nCounts, fill=.data[[plot_group_var]])) + geom_boxplot() + ggtitle("Before normalization")
ggsave(filename = plot1_file, plot = plot1, width = 10, height = 8, dpi = 300)

plot2 = ggplot(metadata, aes(x=.data[[plot_group_var]], y=nCountnorm, fill=.data[[plot_group_var]])) + geom_boxplot() + ggtitle("After normalization")
ggsave(filename = plot2_file, plot = plot2, width = 10, height = 8, dpi = 300)

# Distribución de los size factors por muestra
metadata$sizeFactor = size_factors
plot3 = ggplot(metadata, aes(x=sample, y=sizeFactor, fill=.data[[plot_group_var]])) + geom_boxplot() + ggtitle("Size factors by sample") + theme_bw()
ggsave(filename = paste0(dir, "/size_factors.png"), plot = plot3, width = 10, height = 8, dpi = 300)

sce_file = paste0(dir, "/sce_norm.RData")
save(sce.filt, file = sce_file)
