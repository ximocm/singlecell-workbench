######################################
#
# 04_DimReduction.R
#
# Este script reduce dimensiones de la matriz de conteos (PCA, tSNE, UMAP...)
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
  print_script_help("04 Dimensional reduction", c(
    "--project_dir=PATH",
    "--sce_object=PATH",
    "--pca_components=3",
    "--run_pca=true|false",
    "--run_tsne=true|false",
    "--run_umap=true|false",
    "--scale=true|false",
    "--perp=30",
    "--n_neig=15",
    "--groups=group",
    "--pca_selection=fixed|elbow   Truncado de PCs: por pca_components (fixed) o por el punto de codo (elbow)"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

sce_object = if (!is.null(cli$options$sce_object)) resolve_project_path(cli$options$sce_object, project_dir) else project_path(project_dir, "03_hvg", "sce_hvg.RData")
output_dir = project_dir
output_dir_name = "04_dimred"

# Se podría pedir al usuario si quiere elegir los valores de perplexity para el tSNE y de n_meighbours
perp = cli_numeric_option(cli, "perp", 30)
n_neig = cli_numeric_option(cli, "n_neig", 15)
pca_components = as.integer(cli_numeric_option(cli, "pca_components", 3))
pca_selection = cli_option(cli, "pca_selection", "fixed")
if (!pca_selection %in% c("fixed", "elbow")) {
  stop("Unsupported --pca_selection=", pca_selection, ". Use fixed or elbow.")
}
run_pca = cli_boolean_option(cli, "run_pca", TRUE)
run_tsne = cli_boolean_option(cli, "run_tsne", TRUE)
run_umap = cli_boolean_option(cli, "run_umap", TRUE)
scale_pca = cli_boolean_option(cli, "scale", TRUE)

# Se podría pedir por qué característica o variable se quieren colorear las células en el PCA (group, condicion, sample_type...). Tal vez se podría dar opción a selecciona más de una y genrear varias representaciones.
groups = cli_option(cli, "groups", "group")

# Cargar paquetes
library(scater)
library(PCAtools)
library(ggplot2)

# Cargar el objeto SCE
object <- load(sce_object)
sce.hvg <- get(object)
n_cells <- ncol(sce.hvg)
max_perp <- max(1, floor((n_cells - 1) / 3))
if (perp > max_perp) {
  message("tSNE perplexity reduced from ", perp, " to ", max_perp, " for ", n_cells, " cells.")
  perp <- max_perp
}
n_neig <- min(n_neig, max(2, n_cells - 1))

# Crear directorio de salida
dir <- paste0(output_dir, "/", output_dir_name)
dir.create(dir)

# 1. PCA
if (run_pca) {
  set.seed(123)
  sce.hvg = scater::runPCA(sce.hvg, exprs_values = "logcounts", scale = scale_pca)
  percent.variance = attr(reducedDim(sce.hvg, "PCA"), "percentVar")
  cumulative.variance = cumsum(percent.variance)
  chosen.elbow = PCAtools::findElbowPoint(percent.variance)

  # Varianza explicada por PC, acumulada y punto de codo
  df2plot = data.frame(
    PC = seq_along(percent.variance),
    VarExp = percent.variance,
    CumVarExp = cumulative.variance
  )
  plot_var = ggplot(df2plot, aes(x = PC)) +
    geom_col(aes(y = VarExp), fill = "#5f0f40") +
    geom_line(aes(y = CumVarExp, group = 1), linewidth = 0.8) +
    geom_point(aes(y = CumVarExp), size = 2) +
    geom_vline(xintercept = chosen.elbow, linetype = "dashed") +
    xlab("Principal component") + ylab("Variance explained (%)") +
    ggtitle(paste0("PCA variance explained (dashed: elbow at PC ", chosen.elbow, ")")) +
    theme_bw()
  ggsave(filename = paste0(dir, "/pca_variance_explained.png"), plot = plot_var, width = 10, height = 8, dpi = 300)

  if (pca_selection == "elbow") {
    message("Keeping ", chosen.elbow, " PCs (elbow point) instead of ", pca_components, ".")
    pca_components <- chosen.elbow
  }
  pca_components <- min(pca_components, ncol(reducedDim(sce.hvg, "PCA")))
  reducedDim(sce.hvg, "PCA") = reducedDim(sce.hvg, "PCA")[,1:pca_components, drop = FALSE]
  pca_file = paste0(dir, "/pca_2componentes.png")
  png(pca_file, width = 3000, height = 2000, res = 300); print(scater::plotReducedDim(sce.hvg, dimred="PCA", colour_by= groups)); dev.off()
  if ("sample" %in% colnames(colData(sce.hvg)) && groups != "sample") {
    pca_file_sample = paste0(dir, "/pca_2componentes_sample.png")
    png(pca_file_sample, width = 3000, height = 2000, res = 300); print(scater::plotReducedDim(sce.hvg, dimred="PCA", colour_by= "sample")); dev.off()
  }
  if (pca_components >= 3) {
    pca_file_1 = paste0(dir, "/pca_3componentes.png")
    png(pca_file_1, width = 3000, height = 2000, res = 300); print(scater::plotReducedDim(sce.hvg, dimred="PCA", colour_by= groups, ncomponents = 3)); dev.off()
  }
} else if (!"PCA" %in% reducedDimNames(sce.hvg)) {
  stop("PCA is required for tSNE/UMAP unless the input already has reducedDim 'PCA'.")
}

# 2. tSNE 
if (run_tsne) {
  set.seed(123)
  sce.hvg = scater::runTSNE(sce.hvg, dimred="PCA", perplexity= perp)
  tsne_file = paste0(dir, "/tSNE.png")
  png(tsne_file, width = 3000, height = 2000, res = 300); print(scater::plotReducedDim(sce.hvg, dimred="TSNE", colour_by= groups)); dev.off()
  if ("sample" %in% colnames(colData(sce.hvg)) && groups != "sample") {
    tsne_file_sample = paste0(dir, "/tSNE_sample.png")
    png(tsne_file_sample, width = 3000, height = 2000, res = 300); print(scater::plotReducedDim(sce.hvg, dimred="TSNE", colour_by= "sample")); dev.off()
  }
}

# 3. UMAP
if (run_umap) {
  set.seed(123)
  sce.hvg = scater::runUMAP(sce.hvg, dimred="PCA", n_neighbors = n_neig)
  umap_file = paste0(dir, "/UMAP.png")
  png(umap_file, width = 3000, height = 2000, res = 300); print(scater::plotReducedDim(sce.hvg, dimred="UMAP", colour_by= groups)); dev.off()
  if ("sample" %in% colnames(colData(sce.hvg)) && groups != "sample") {
    umap_file_sample = paste0(dir, "/UMAP_sample.png")
    png(umap_file_sample, width = 3000, height = 2000, res = 300); print(scater::plotReducedDim(sce.hvg, dimred="UMAP", colour_by= "sample")); dev.off()
  }
}

# Devolver objeto
sce_file <- paste0(dir, "/sce_dimred.RData")
save(sce.hvg, file = sce_file)
