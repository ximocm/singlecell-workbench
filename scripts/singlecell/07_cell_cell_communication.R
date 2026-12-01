######################################
#
# 07_cell_cell_communication.R
#
# Este script analiza con CellChat las comunicaciones entre las células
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
  print_script_help("07 Cell-cell communication", c(
    "--project_dir=PATH",
    "--sce_object=PATH",
    "--var_group=sample",
    "--grupo1=NAME",
    "--grupo2=NAME",
    "--nivel_celular=cell_subtype",
    "--min_cells=10",
    "--prob_type=triMean",
    "--database=CellChatDB.human"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

sce_object = if (!is.null(cli$options$sce_object)) resolve_project_path(cli$options$sce_object, project_dir) else if (length(cli$positional) > 0) resolve_project_path(cli$positional[1], project_dir) else project_path(project_dir, "05_celltype", "sce_celltype.RData")
output_dir = project_dir
output_dir_name = "07_communication"
var_group = if (!is.null(cli$options$var_group)) cli$options$var_group else "sample" # Indicar qué variable contiene los dos grupos experimentales a comparar
grupo1 = if (!is.null(cli$options$grupo1)) cli$options$grupo1 else ""  # Nombre del primer grupo experimental
grupo2 = if (!is.null(cli$options$grupo2)) cli$options$grupo2 else "" # Nombre del segundo grupo experimental
nivel_celular = if (!is.null(cli$options$nivel_celular)) cli$options$nivel_celular else "cell_subtype" # Se podría poner un desplegable para que sea Cell-type o cell-subtype.
min_cells = as.integer(cli_numeric_option(cli, "min_cells", 10))
prob_type = cli_option(cli, "prob_type", "triMean")
database = cli_option(cli, "database", "CellChatDB.human")
if (!prob_type %in% c("triMean", "truncatedMean", "thresholdedMean", "median")) {
  stop("Unsupported prob_type: ", prob_type)
}
if (database != "CellChatDB.human") {
  stop("Unsupported CellChat database: ", database)
}

# Cargar paquetes y bases de datos
library(CellChat) # devtools::install_github("jinworks/CellChat") # devtools::install_github('immunogenomics/presto')
library(SingleCellExperiment)
CellChatDB = CellChatDB.human

# Cargar el objeto SCE
object <- load(sce_object)
sce <- get(object)

if (!var_group %in% colnames(colData(sce))) {
  stop("Missing column in colData: ", var_group)
}

available_groups <- unique(as.character(colData(sce)[[var_group]]))
if (!nzchar(grupo1) || !nzchar(grupo2)) {
  if (length(available_groups) != 2) {
    stop("Set --grupo1 and --grupo2. Available groups: ", paste(available_groups, collapse = ", "))
  }
  grupo1 <- available_groups[1]
  grupo2 <- available_groups[2]
}

# Crear directorio de salida
dir <- paste0(output_dir, "/", output_dir_name)
dir.create(dir, recursive = TRUE, showWarnings = FALSE)

available_cellchat_genes <- unique(unlist(CellChatDB$interaction[, c("ligand", "receptor")]))
common_cellchat_genes <- intersect(rownames(sce), available_cellchat_genes)
if (length(common_cellchat_genes) == 0) {
  message("No common genes between SCE and CellChatDB.human. Skipping CellChat analysis.")
  writeLines(
    c(
      "CellChat analysis skipped.",
      "Reason: no common genes between SCE rownames and CellChatDB.human ligand/receptor genes.",
      "This is expected for synthetic test data."
    ),
    con = file.path(dir, "cellchat_skipped.txt")
  )
  saveRDS(list(), file = file.path(dir, "cellchat_results.rds"))
  quit(save = "no", status = 0)
}

# Crear un objeto Cell-Chat para cada grupo
sce_grupo1 <- sce[, colData(sce)[[var_group]] == grupo1]
sce_grupo2 <- sce[, colData(sce)[[var_group]] == grupo2]
cc_grupo1 <- createCellChat(object = sce_grupo1, group.by = nivel_celular, assay = "logcounts")
cc_grupo2 <- createCellChat(object = sce_grupo2, group.by = nivel_celular, assay = "logcounts")

# Combinar los dos objetos
object.list <- list()
object.list[[grupo1]] <- cc_grupo1
object.list[[grupo2]] <- cc_grupo2

# Asignar la base de datos CellChat
for (i in names(object.list)) {
  object.list[[i]]@DB <- CellChatDB
}

# Preprocesar los datos
for (i in names(object.list)) {
  cellchat <- object.list[[i]]
  cellchat <- subsetData(cellchat)
  if (nrow(cellchat@data.signaling) == 0) {
    message("No signaling genes left after subsetData for group ", i, ". Skipping CellChat analysis.")
    writeLines(
      c(
        "CellChat analysis skipped.",
        paste0("Reason: no signaling genes left after subsetData for group ", i, ".")
      ),
      con = file.path(dir, "cellchat_skipped.txt")
    )
    saveRDS(object.list, file = file.path(dir, "cellchat_results.rds"))
    quit(save = "no", status = 0)
  }
  cellchat <- identifyOverExpressedGenes(cellchat, do.fast = FALSE)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  object.list[[i]] <- cellchat
}

# Inferir la red de comunicación célula-célula
for (i in names(object.list)) {
  cellchat <- object.list[[i]]
  cellchat <- computeCommunProb(cellchat, type = prob_type)
  cellchat <- filterCommunication(cellchat, min.cells = min_cells)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  object.list[[i]] <- cellchat
}

# Visualizar las comunicaciones por grupo experimental (red de comunicacion celular agregada)
for (i in names(object.list)) {
    cellchat <- object.list[[i]]
    groupSize <- as.numeric(table(cellchat@idents))
    
    png(file = file.path(dir, paste0("cellchat_", i, "_number_of_interactions.png")),
        width = 2400, height = 1600, res = 300)    
    netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = TRUE, 
                     label.edge = FALSE, title.name = "Number of interactions")
    dev.off()
    png(file = file.path(dir, paste0("cellchat_", i, "_interaction_weights.png")),
        width = 2400, height = 1600, res = 300) 
    netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = TRUE, 
                     label.edge = FALSE, title.name = "Interaction weights/strength")
    dev.off()
}

# Redes metabólicas diferenciales
rutas_list <- lapply(object.list, function(cellchat) cellchat@netP$pathways)
max_length <- max(sapply(rutas_list, length))
rutas_df <- as.data.frame(do.call(cbind, lapply(rutas_list, function(x) c(x, rep("", max_length - length(x))))))
colnames(rutas_df) <- names(object.list)
rutas_df[is.na(rutas_df)] <- ""
write.csv(rutas_df, file = paste0(dir, "/pathways.csv"), row.names = FALSE, quote = FALSE)

# Visualizar red de comunicación comparando grupos experimentales
cellchat = mergeCellChat(object.list, add.names = names(object.list))
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
png(file = file.path(dir, paste0("compare_interactions.png")), width = 2400, height = 1600, res = 300)
print(gg1+gg2)
dev.off()

# Guardar resultados
saveRDS(object.list, file = file.path(dir, "cellchat_results.rds"))
