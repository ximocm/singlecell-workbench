repos <- c(CRAN = "https://cloud.r-project.org")

install_if_missing <- function(pkg, install_fun) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    message(pkg, " already installed")
    return(invisible(TRUE))
  }
  install_fun()
}

install_if_missing("CellChat", function() {
  if (!requireNamespace("NMF", quietly = TRUE) ||
      utils::packageVersion("NMF") < "0.23.0") {
    install.packages("NMF", repos = repos)
  }

  remotes::install_github("jinworks/CellChat", upgrade = "never", dependencies = TRUE)
})

install_if_missing("dyno", function() {
  remotes::install_github("dynverse/dyno", upgrade = "never", dependencies = TRUE)
})

install_if_missing("dynwrap", function() {
  remotes::install_github("dynverse/dynwrap", upgrade = "never", dependencies = TRUE)
})

install_if_missing("dyndimred", function() {
  remotes::install_github("dynverse/dyndimred", upgrade = "never", dependencies = TRUE)
})

missing <- c("CellChat", "dyno", "dynwrap", "dyndimred")[
  !vapply(c("CellChat", "dyno", "dynwrap", "dyndimred"), requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing) > 0) {
  stop("Missing packages after install: ", paste(missing, collapse = ", "))
}

message("Extra R packages ready.")
