#!/usr/bin/env Rscript
# Install exact CRAN dependencies required for the Fragman peer benchmark.
# Usage: Rscript benchmarks/install_r_deps.R

repos <- "https://cloud.r-project.org"
pkgs <- c("Fragman", "jsonlite")
missing <- pkgs[!(pkgs %in% rownames(installed.packages()))]
if (length(missing) > 0) {
  install.packages(missing, repos = repos)
}
cat("R environment ready:\n")
cat("  R:", R.version.string, "\n")
for (p in pkgs) {
  cat(" ", p, ":", as.character(packageVersion(p)), "\n")
}
