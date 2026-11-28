#!/usr/bin/env Rscript
# ==============================================================================
# install_r_deps.R - install the R packages used by this pipeline
#
# Run once before scripts/R/*.R:
#   Rscript install_r_deps.R
#
# treesurgeon is NOT on CRAN. It is installed from GitHub and its dependency
# chain (TreeDist / Quartet -> fs / shiny) needs the libuv development headers.
# On Ubuntu/Debian install them first:
#   sudo apt-get install libuv1-dev
# ==============================================================================

cran_packages <- c(
  "ape", "cluster", "ggplot2", "gridExtra",
  "phangorn", "phytools", "remotes"
)

missing <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  install.packages(missing, repos = "https://cloud.r-project.org")
}

if (!requireNamespace("treesurgeon", quietly = TRUE)) {
  if (!nzchar(Sys.which("pkg-config")) ||
      system2("pkg-config", c("--exists", "libuv"), stdout = FALSE, stderr = FALSE) != 0) {
    warning("libuv development headers were not detected. ",
            "Install libuv1-dev (Debian/Ubuntu) if treesurgeon installation fails.")
  }
  remotes::install_github("evo-palaeo/treesurgeon")
}

cat("R dependencies installed.\n")
