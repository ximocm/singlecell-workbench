
######################################   
#
# 06_trajectory_inference.R
#
# Este script modela el desarrollo temporal o de diferenciación de las células en función de los perfiles de expresión.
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
  print_script_help("06 Trajectory inference", c(
    "--project_dir=PATH",
    "--sce_object=PATH",
    "--method=slingshot",
    "--ini_cell=CELL_ID",
    "--selected_gen=GENE",
    "--grouping=cell_type",
    "--check_docker=true|false",
    "--output_prefix=trajectory"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

sce_object = if (!is.null(cli$options$sce_object)) resolve_project_path(cli$options$sce_object, project_dir) else if (length(cli$positional) > 0) resolve_project_path(cli$positional[1], project_dir) else project_path(project_dir, "05_celltype", "sce_celltype.RData")
output_dir = project_dir
output_dir_name = "06_trajectory"
ini_cell = if (!is.null(cli$options$ini_cell)) cli$options$ini_cell else "" # Célula inicial para evaluar la inferencia. Poner el nombre de la célula que tiene en el objeto SCE. (ID de un columna)
selected_gen = if (!is.null(cli$options$selected_gen)) cli$options$selected_gen else "" # Se puede indicar un gen para obtener una trayectoria del gen en concreto. Opcional. 
method_id = if (!is.null(cli$options$method)) cli$options$method else "slingshot"
grouping = cli_option(cli, "grouping", "cell_type")
check_docker = cli_boolean_option(cli, "check_docker", TRUE)
output_prefix = cli_option(cli, "output_prefix", "")

# Cargar paquetes necesarios --> Docker or Singularity (version ≥ 3.0) has to be installed to run TI methods (https://dynverse.org/users/1-installation/#dyno)
# devtools::install_github("dynverse/dyno")
# sudo apt-get install libudunits2-dev imagemagick
# install.packages("hexbin")

library(dyno)
library(dplyr)
library(SingleCellExperiment)

if (check_docker) {
  dynwrap::test_docker_installation(detailed = TRUE)
}

# Cargar el objeto SCE
object <- load(sce_object)
sce <- get(object)

# Crear directorio de salida
dir <- paste0(output_dir, "/", output_dir_name)
dir.create(dir, showWarnings = FALSE)

if (!grouping %in% colnames(colData(sce))) {
  stop("Missing column in colData: ", grouping)
}

# Preparar los datos para la inferencia de la trayectoria
# wrap_expression espera matrices densas; se materializa en la frontera.
dataset <- wrap_expression(
  counts = as.matrix(t(assay(sce, "counts"))),
  expression = as.matrix(t(assay(sce, "logcounts")))
)

if (nzchar(ini_cell)) {
  dataset <- add_prior_information(dataset, start_id = ini_cell)
}

# Realizar la inferencia
model <- infer_trajectory(dataset, method_id)
model <- model %>% add_dimred(dyndimred::dimred_mds, expression_source = dataset$expression)


# Plotear la trayectoria
plot_prefix <- if (nzchar(output_prefix)) output_prefix else if (nzchar(ini_cell)) ini_cell else "trajectory"
png(file.path(dir, paste0(plot_prefix, "_inference_group_", grouping, ".png")), width = 2000, height = 1500, res = 300)
print(plot_dimred(
  model, 
  expression_source = dataset$expression, 
  color_cells = "grouping",
  grouping =  colData(sce)[[grouping]],
  label_milestones = FALSE
))
dev.off()

saveRDS(model, file = file.path(dir, paste0(plot_prefix, "_model.rds")))

# Trayectoria de un gen concreto)
if (nzchar(selected_gen)) {
  png(file.path(dir, paste0(plot_prefix, "_", selected_gen, "_inference_group_cell_type.png")), width = 2000, height = 1500, res = 300)
  print(plot_dimred(
    model,
    expression_source = dataset$expression,
    feature_oi = selected_gen
  ))
  dev.off()
}
