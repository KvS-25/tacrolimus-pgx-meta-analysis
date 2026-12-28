# One-and-done: installs packages, runs the main and sensitivity analyses, draws the figures.
# Usage (from the repo root):  Rscript run_all.R [config/config.yaml]
args <- commandArgs(trailingOnly = TRUE)
cfg <- if (length(args) >= 1) args[1] else "config/config.yaml"
if (!file.exists("scripts/01_genetic_models.R")) stop("Run this from the repo root.")
if (!file.exists(cfg)) { file.copy("config/config.yaml.template", cfg); message("Created ", cfg, " from the template.") }
rscript <- file.path(R.home("bin"), "Rscript")
step <- function(label, ...) {
  message("\n=== ", label, " ===")
  status <- system2(rscript, c(...))
  if (status != 0) stop("Step failed: ", label)
}
step("1/3 packages",    "scripts/00_install_packages.R")
step("2/3 main run",    "scripts/01_genetic_models.R", "main", cfg)
step("3/3 sensitivity", "scripts/01_genetic_models.R", "sensitivity", cfg)
out <- yaml::read_yaml(cfg)$output_dir
message("\nDone. Results in: ", out)
message("Figures (optional, needs Python with pandas and matplotlib):")
message("  python3 scripts/03_figures.py        # writes ", file.path(out, "figures"))
