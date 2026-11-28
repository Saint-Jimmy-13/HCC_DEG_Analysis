# Install all CRAN and Bioconductor dependencies required by the pipeline.
cran_pkgs <- c("readr", "ggplot2", "pheatmap", "enrichR", "forcats", "stringr", "BiocManager")
missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_cran) > 0) {
    cat("Installing missing CRAN packages:", paste(missing_cran, collapse = ", "), "\n")
    install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

bioc_pkgs <- c("GEOquery")
missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_bioc) > 0) {
    cat("Installing missing Bioconductor packages:", paste(missing_bioc, collapse = ", "), "\n")
    BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)
}

still_missing <- c(cran_pkgs, bioc_pkgs)[!vapply(c(cran_pkgs, bioc_pkgs), function(pkg) {
    requireNamespace(pkg, quietly = TRUE)
}, logical(1))]

if (length(still_missing) > 0) {
    stop("Failed to install or load required packages: ", paste(still_missing, collapse = ", "))
}

cat("All pipeline dependencies are installed and verified.\n")
