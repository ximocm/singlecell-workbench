######################################
#
# 07_visualize_communication.R
#
# Este script representa gráficamente rutas de células.
#
######################################

# Pedir al usuario 
local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

cli <- parse_cli_args()
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

rds_object = if (!is.null(cli$options$rds_object)) resolve_project_path(cli$options$rds_object, project_dir) else if (length(cli$positional) > 0) resolve_project_path(cli$positional[1], project_dir) else project_path(project_dir, "07_communication", "cellchat_results.rds") # Ruta a los resultados de CellChat
ruta = if (!is.null(cli$options$ruta)) cli$options$ruta else "CD45"
grupo = if (!is.null(cli$options$grupo)) cli$options$grupo else ""
dir_out = project_path(project_dir, "07_communication")

# Cargar paquetes
library(CellChat)
library(ggplot2)

# Cargar resultados de CellChat
object.list <- readRDS(rds_object)
if (!nzchar(grupo)) {
  grupo <- names(object.list)[1]
}
cellchat_selected <- object.list[[grupo]]

# Visualización
    # Chord-plot
dir_path = paste0(dir_out, "/", ruta)
dir.create(dir_path, showWarnings = FALSE)

png(file = paste0(dir_path,"/", ruta, "_", grupo, "_chordplot.png"), width = 2600, height = 3000, res = 300)
netVisual_aggregate(cellchat_selected, signaling = ruta, layout = "chord")
dev.off()

    # Heatmap
png(file = paste0(dir_path, "/", ruta, "_", grupo, "_heatmap.png"), width = 2300, height = 2000, res = 300)
netVisual_heatmap(cellchat_selected, signaling = ruta, color.heatmap = "Reds")
dev.off()

    # Expresión génica utilizando Violin/Dotplots
png(file = paste0(dir_path, "/", ruta, "_", grupo, "_gene_expression.png"), width = 2300, height = 2000, res = 300)
plotGeneExpression(cellchat_selected, signaling = ruta)
dev.off()
