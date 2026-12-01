###########################################
#
# 03_FeatureSelection.R
#
# Este script selecciona los HVG
#
#############################################

# Pedir al usuario los siguientes argumentos
local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

cli <- parse_cli_args()
if (cli_has_flag(cli, "help")) {
  print_script_help("03 Feature selection", c(
    "--project_dir=PATH",
    "--sce_object=PATH",
    "--hvg_prop=0.2   Proporcion de genes mas variables a seleccionar (0-1]"
  ))
  quit(save = "no", status = 0)
}
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

sce_object = if (!is.null(cli$options$sce_object)) resolve_project_path(cli$options$sce_object, project_dir) else project_path(project_dir, "02_normalization", "sce_norm.RData")
output_dir = project_dir
output_dir_name = "03_hvg"
hvg_prop = cli_numeric_option(cli, "hvg_prop", 0.2) # Porcentaje de genes a seleccionar (los que tengan mayor variabilidad).
if (hvg_prop <= 0 || hvg_prop > 1) {
  stop("Invalid --hvg_prop=", hvg_prop, ". Must be in (0, 1].")
}


library(scran)
library(dplyr)
library(ggplot2)

# Cargar el objeto SCE
object <- load(sce_object)
sce <- get(object)

# Crear directorio de salida
dir <- paste0(output_dir, "/", output_dir_name)
dir.create(dir)

# Feature Selection
set.seed(123)
model_variation = scran::modelGeneVar(sce, assay.type = "logcounts")
HVG = scran::getTopHVGs(model_variation, prop=hvg_prop)
sce.hvg = sce[HVG,]

# Modelo de varianza: varianza total vs media, con tendencia técnica y HVG resaltados
df_var = as.data.frame(model_variation)
df_var$HVG = rownames(df_var) %in% HVG
plot_var = ggplot(df_var, aes(x = mean, y = total, colour = HVG)) +
  geom_point(alpha = 0.5, size = 1) +
  geom_line(data = df_var[order(df_var$mean), ], aes(x = mean, y = tech),
            colour = "blue", linewidth = 0.8, inherit.aes = FALSE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  xlab("Mean log-expression") + ylab("Variance") +
  ggtitle("Gene variance model (blue: technical trend)") +
  theme_bw()
ggsave(filename = paste0(dir, "/hvg_variance_model.png"), plot = plot_var, width = 10, height = 8, dpi = 300)

# Devolver lista con HVG en un fichero de texto
hvg = rowData(sce.hvg)
hvg_df = as.data.frame(hvg)
hvg_df = hvg_df %>% select (-any_of(c("scDblFinder.selected", "nCells")))
hvg_file = paste0(dir, "/hvg.csv")
write.csv(hvg_df, file = hvg_file, row.names = TRUE)

# Devolver objeto sce.hvg
sce_file = paste0(dir, "/sce_hvg.RData")
save(sce.hvg, file = sce_file)
