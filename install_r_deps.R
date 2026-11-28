#!/usr/bin/env Rscript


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
