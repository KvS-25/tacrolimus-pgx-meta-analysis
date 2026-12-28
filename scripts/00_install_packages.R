# Installs the CRAN packages the pipeline needs. Safe to re-run.
pkgs <- c("readxl", "dplyr", "tidyr", "stringr", "metafor", "purrr", "tibble", "yaml")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  message("Installing: ", paste(missing, collapse = ", "))
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  message("All packages already installed.")
}
invisible(lapply(pkgs, function(p) packageVersion(p)))
