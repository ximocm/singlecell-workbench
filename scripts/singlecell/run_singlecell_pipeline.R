######################################
#
# run_singlecell_pipeline.R
#
# Runner generico para lanzar pasos de la pipeline.
#
######################################

local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

cli <- parse_cli_args()
project_dir <- project_dir_from_args(cli)
steps_arg <- if (!is.null(cli$options$steps)) cli$options$steps else "setup"
config_file <- if (!is.null(cli$options$input)) cli$options$input else if (!is.null(cli$options$config)) cli$options$config else ""

step_scripts <- c(
  setup = "00_setup_directories.R",
  combine = "00_procesar_cuantificacion.R",
  annotate = "anotar_genes.R",
  create_sce = "00_crear_sce.R",
  qc = "01_QC_and_filter.R",
  normalize = "02_sce_normalization.R",
  hvg = "03_FeatureSelection.R",
  dimred = "04_DimReduction.R",
  celltype = "05_celltype_identification.R",
  trajectory = "06_trajectory_inference.R",
  communication = "07_cell_cell_communication.R",
  markers = "08_gene_markers.R",
  edger = "09.1_edgeR.R",
  mast = "09.2_MAST.R",
  deseq2 = "09.3_pseudobulk_DESeq2.R",
  gsea = "10_GSEA.R"
)

main_steps <- c("setup", "combine", "annotate", "create_sce", "qc", "normalize", "hvg", "dimred", "celltype", "trajectory", "communication", "markers", "edger", "mast", "deseq2", "gsea")

steps <- unlist(strsplit(steps_arg, ",", fixed = TRUE))
steps <- trimws(steps)
if (identical(steps, "all")) {
  steps <- main_steps
}

unknown_steps <- setdiff(steps, names(step_scripts))
if (length(unknown_steps) > 0) {
  stop("Unknown steps: ", paste(unknown_steps, collapse = ", "))
}

if ("combine" %in% steps && !nzchar(config_file)) {
  stop("Missing input TSV. Use --input=/path/to/input.tsv")
}

if ("gsea" %in% steps && is.null(cli$options$diff_genes_file)) {
  stop("Missing DEG file for gsea. Use --diff_genes_file=/path/to/edgeR_all_genes.csv")
}

ensure_pipeline_dirs(project_dir)
log_file <- project_path(project_dir, "pipeline.log")
cat("Pipeline started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", file = log_file, append = TRUE, sep = "")

rscript <- file.path(R.home("bin"), "Rscript")
script_base <- script_dir()

run_step <- function(step) {
  script <- file.path(script_base, step_scripts[[step]])
  args <- c(script, paste0("--project_dir=", project_dir))

  forward_options <- setdiff(names(cli$options), c("project_dir", "steps"))
  for (option_name in forward_options) {
    args <- c(args, paste0("--", option_name, "=", cli$options[[option_name]]))
  }

  if (step == "combine" && !"input" %in% forward_options && !"config" %in% forward_options) {
    args <- c(args, paste0("--input=", config_file))
  }

  if (step == "annotate" && !is.null(cli$options$genes_ids) && !"genes_ids" %in% forward_options) {
    args <- c(args, paste0("--genes_ids=", cli$options$genes_ids))
  }

  if (step == "trajectory") {
    if (!is.null(cli$options$method) && !"method" %in% forward_options) args <- c(args, paste0("--method=", cli$options$method))
    if (!is.null(cli$options$ini_cell) && !"ini_cell" %in% forward_options) args <- c(args, paste0("--ini_cell=", cli$options$ini_cell))
    if (!is.null(cli$options$selected_gen) && !"selected_gen" %in% forward_options) args <- c(args, paste0("--selected_gen=", cli$options$selected_gen))
  }

  if (step == "communication") {
    if (!is.null(cli$options$var_group) && !"var_group" %in% forward_options) args <- c(args, paste0("--var_group=", cli$options$var_group))
    if (!is.null(cli$options$grupo1) && !"grupo1" %in% forward_options) args <- c(args, paste0("--grupo1=", cli$options$grupo1))
    if (!is.null(cli$options$grupo2) && !"grupo2" %in% forward_options) args <- c(args, paste0("--grupo2=", cli$options$grupo2))
    if (!is.null(cli$options$nivel_celular) && !"nivel_celular" %in% forward_options) args <- c(args, paste0("--nivel_celular=", cli$options$nivel_celular))
  }

  if (step == "gsea" && !is.null(cli$options$diff_genes_file) && !"diff_genes_file" %in% forward_options) {
    args <- c(args, paste0("--diff_genes_file=", cli$options$diff_genes_file))
  }

  message("Running step: ", step)
  cat("\n[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] START ", step, "\n", file = log_file, append = TRUE, sep = "")
  output <- system2(rscript, args = args, stdout = TRUE, stderr = TRUE)
  status <- attr(output, "status")
  if (length(output) > 0) {
    cat(paste(output, collapse = "\n"), "\n", file = log_file, append = TRUE, sep = "")
  }
  if (!is.null(status) && !identical(status, 0L)) {
    cat("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] FAIL ", step, "\n", file = log_file, append = TRUE, sep = "")
    stop("Step failed: ", step)
  }
  cat("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] END ", step, "\n", file = log_file, append = TRUE, sep = "")
}

for (step in steps) {
  run_step(step)
}

cat("Pipeline finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", file = log_file, append = TRUE, sep = "")
message("Pipeline finished.")
