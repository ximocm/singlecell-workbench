######################################
#
# 08_gene_markers.R
#
# Este script obtiene marcadores génicos de cada cluster identificado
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
  print_script_help("08 Gene markers", c(
    "--project_dir=PATH",
    "--sce_object=PATH",
    "--test=wilcox|t|binom",
    "--direction=up|down|both",
    "--lfc=0",
    "--pvalue_cutoff=0.05",
    "--groups=clusters"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

sce_object = if (!is.null(cli$options$sce_object)) resolve_project_path(cli$options$sce_object, project_dir) else project_path(project_dir, "05_celltype", "sce_celltype.RData")
output_dir = project_dir
output_dir_name = "08_markers"
test = cli_option(cli, "test", "wilcox") # A elegir entre: t, wilcox y binom.
direction = cli_option(cli, "direction", "up") # Up, down o both
lfc = cli_numeric_option(cli, "lfc", 0)
pvalue_cutoff = cli_numeric_option(cli, "pvalue_cutoff", 0.05)
groups = cli_option(cli, "groups", "clusters")

# Cargar el objeto SCE
object <- load(sce_object)
sce.hvg <- get(object)

# Cargar paquetes
library(dplyr)
library(SingleCellExperiment)

# Crear directorio de salida
dir <- paste0(output_dir, "/", output_dir_name)
dir.create(dir, recursive = TRUE, showWarnings = FALSE)

if (!groups %in% colnames(colData(sce.hvg))) {
  stop("Missing column in colData: ", groups)
}

markers_genes = scran::findMarkers(x = sce.hvg,
                             groups = colData(sce.hvg)[[groups]],
                             pval.type = "all",
                             direction = direction,
                             lfc= lfc,
                             add.summary = TRUE,
                             test.type= test)

# Crear un dataframe con los marcadores identificados para cada cluster
df_comb <- lapply(names(markers_genes), function(x){as.data.frame(markers_genes[[x]]) %>%
      tibble::rownames_to_column(var = "SYMBOL") %>%
      mutate(Cluster=x) %>%
      dplyr::select(last_col(),1:3,6:8) %>%
      filter(p.value < pvalue_cutoff)})

df_comb <- plyr::ldply(df_comb, data.frame)

file <- paste0(dir, "/gene_markers.csv")
write.csv(df_comb, file = file, row.names = FALSE)
