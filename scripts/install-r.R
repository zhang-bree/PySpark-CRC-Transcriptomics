# 在项目库内安装第一阶段数据工具和后续复现所需依赖，只验证载入。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("请传入项目根目录")
root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
lib <- Sys.getenv("CHEN_R_LIB", file.path(root, "env", "R-library"))
dir.create(file.path(root,"logs"),showWarnings=FALSE)
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(lib, .libPaths()))
cran_repo <- Sys.getenv("CHEN_CRAN", "https://cloud.r-project.org")
bioc_repo <- Sys.getenv("CHEN_BIOC", "https://bioconductor.org")
options(repos = c(CRAN = cran_repo), BioC_mirror = bioc_repo, timeout = 180, pkgType = "binary")

cran <- c("BiocManager", "survival", "survivalROC", "pROC", "jsonlite", "glmnet", "ranger")
bio <- c("GEOquery", "limma", "edgeR")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, lib = lib)
if (requireNamespace("BiocManager", quietly = TRUE)) {
    missing <- bio[!vapply(bio, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) {
        BiocManager::install(missing, version = "3.22", lib = lib,
                             ask = FALSE, update = FALSE, type = "binary")
    }
}

packages <- c(cran, bio)
available <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
versions <- vapply(packages, function(pkg) {
    if (available[[pkg]]) as.character(packageVersion(pkg)) else NA_character_
}, character(1))
write.table(data.frame(package = packages, version = versions, loads = available),
            file.path(root, "logs", "installed-r-required.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
write.table(as.data.frame(installed.packages()[, c("Package", "Version")]),
            file.path(root, "logs", "installed-r-lock.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
capture.output(sessionInfo(), file = file.path(root, "logs", "R-sessionInfo.txt"))
if (!all(available)) stop("有依赖未通过载入检查，详见 logs/installed-r-required.tsv")
