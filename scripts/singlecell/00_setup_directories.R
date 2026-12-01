######################################
#
# 00_setup_directories.R
#
# Crea la estructura de carpetas esperada por la pipeline.
#
######################################

local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

cli <- parse_cli_args()
project_dir <- if (length(cli$positional) > 0) {
  normalizePath(cli$positional[1], mustWork = FALSE)
} else {
  project_dir_from_args(cli)
}

message("Project directory: ", project_dir)

ensure_pipeline_dirs(project_dir)
message("Directory structure ready.")
