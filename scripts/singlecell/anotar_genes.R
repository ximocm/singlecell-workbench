#######################################
#
# Este script añade identificadores génicos a los genes presentes.
# 
#
#######################################

library(dplyr)

local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  util_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)) else "."
  source(file.path(util_dir, "pipeline_utils.R"))
})

cli <- parse_cli_args()
project_dir <- project_dir_from_args(cli)
ensure_pipeline_dirs(project_dir)

input_genes = if (!is.null(cli$options$input_genes)) resolve_project_path(cli$options$input_genes, project_dir) else project_path(project_dir, "00_sce", "metadata_genes.csv")
genes_ids = if (!is.null(cli$options$genes_ids)) resolve_project_path(cli$options$genes_ids, project_dir) else ""
dir_out = project_path(project_dir, "00_sce")

my_genes = read.csv(input_genes)
colnames(my_genes) = "GeneName"

minimal_annotation <- function(reason) {
  message("Gene annotation skipped. ", reason)
  data.frame(
    Ensembl = my_genes$GeneName,
    Description = NA,
    Start_position = NA,
    End_position = NA,
    Strand = NA,
    `Chromosome/scafold` = NA,
    GeneName = my_genes$GeneName,
    EntrezID = NA,
    check.names = FALSE
  )
}

if (nzchar(genes_ids) && file.exists(genes_ids)) {
  database = read.csv(genes_ids, sep = ";")
  if (ncol(database) == 8) {
    colnames(database) = c("Ensembl", "Description", "Start_position", "End_position", "Strand", "Chromosome/scafold", "GeneName", "EntrezID")

    if (all(grepl("^ENSG", my_genes$GeneName))) {
      my_genes$Ensembl <- my_genes$GeneName
      combined <- left_join(my_genes, database, by = "Ensembl")
    } else {
      combined <- left_join(my_genes, database, by = "GeneName")
    }
    combined$Ensembl <- ifelse(is.na(combined$Ensembl), combined$GeneName, combined$Ensembl)
  } else {
    stop("Gene database file must have 8 semicolon-separated columns: ", genes_ids)
  }
} else if (nzchar(genes_ids)) {
  stop("Gene database file not found: ", genes_ids)
}

if (!exists("combined") && requireNamespace("AnnotationDbi", quietly = TRUE) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  message("Annotating with org.Hs.eg.db.")
  keys <- my_genes$GeneName
  keytype <- if (all(grepl("^ENSG", keys))) "ENSEMBL" else "SYMBOL"
  mapped <- tryCatch(
    AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = keys,
      keytype = keytype,
      columns = c("ENSEMBL", "SYMBOL", "ENTREZID", "GENENAME")
    ),
    error = function(e) {
      message("org.Hs.eg.db annotation failed: ", e$message)
      NULL
    }
  )
  if (is.null(mapped) || nrow(mapped) == 0) {
    combined <- minimal_annotation("No valid keys found in org.Hs.eg.db.")
  } else {
    # GeneID conserva el identificador de entrada: la primera columna del
    # resultado debe coincidir con las filas de la matriz de conteos.
    my_genes$GeneID <- my_genes$GeneName
    if (keytype == "ENSEMBL") {
      combined <- left_join(my_genes, mapped, by = c("GeneName" = "ENSEMBL"))
      has_match <- any(!is.na(combined$SYMBOL))
    } else {
      combined <- left_join(my_genes, mapped, by = c("GeneName" = "SYMBOL"))
      has_match <- any(!is.na(combined$ENSEMBL))
    }
    if (!has_match) {
      combined <- minimal_annotation("No common genes found in org.Hs.eg.db.")
    } else {
      combined$Ensembl <- if (keytype == "ENSEMBL") combined$GeneName else combined$ENSEMBL
      combined$Ensembl <- ifelse(is.na(combined$Ensembl), combined$GeneName, combined$Ensembl)
      if (keytype == "ENSEMBL") {
        # En la rama SYMBOL la columna SYMBOL no existe tras el join: GeneName ya es el simbolo
        combined$GeneName <- ifelse(!is.na(combined$SYMBOL), combined$SYMBOL, combined$GeneName)
      }
      combined <- combined %>%
        mutate(
          Description = GENENAME,
          Start_position = NA,
          End_position = NA,
          Strand = NA,
          `Chromosome/scafold` = NA,
          EntrezID = ENTREZID
        ) %>%
        select(GeneID, Ensembl, Description, Start_position, End_position, Strand, `Chromosome/scafold`, GeneName, EntrezID)
    }
  }
} else if (!exists("combined")) {
  combined <- minimal_annotation("No gene database provided and org.Hs.eg.db is not installed.")
}

# Eliminar genes duplicados para que sea compatible con la creación del SCE.
# Usamos la primera columna para evitar problemas si dplyr reescribe nombres.
df_unique <- combined[!duplicated(combined[[1]]), , drop = FALSE]

# eSCRIBIR RESULTADOS
file_name = file.path(dir_out, "metadata_genes_anotados.csv")
write.csv(df_unique, file = file_name, row.names = FALSE)
