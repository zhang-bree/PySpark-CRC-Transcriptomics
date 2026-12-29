# 统一第二阶段的项目路径、文件读写和严格判定规则。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !grepl("^[A-Za-z0-9_-]+$", args[2])) {
    stop("请提供项目根目录和只含字母、数字、下划线、连字符的运行名")
}
root <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
run <- args[2]
.libPaths(c(Sys.getenv("CHEN_R_LIB", file.path(root,"env","R-library")), .libPaths()))
plan <- jsonlite::fromJSON(file.path(root, "scripts", "stage2_plan.json"), simplifyVector = FALSE)
main <- file.path(root, "results", "replication", run)
sens <- file.path(root, "results", "sensitivity", run)
input <- file.path(root, "data", "derived", run, "input")
qcdir <- file.path(main, "qc")
figdir <- file.path(main, "figures")
for (path in c(main, sens, input, qcdir, figdir)) dir.create(path, showWarnings = FALSE, recursive = TRUE)
options(digits = 17, stringsAsFactors = FALSE)

read_tsv <- function(path) {
    read.delim(path, sep = "\t", check.names = FALSE, quote = "", comment.char = "",
               na.strings = "NA", colClasses = "character", fileEncoding = "UTF-8")
}
write_tsv <- function(data, path) {
    write.table(data, path, row.names = FALSE, sep = "\t", quote = FALSE,
                na = "NA", fileEncoding = "UTF-8")
}
direction_of <- function(lfc, fdr, tested, cutoff) {
    hit <- tested & is.finite(lfc) & is.finite(fdr) & fdr < cutoff$fdr & abs(lfc) > cutoff$lfc
    ifelse(!tested, "untested", ifelse(hit, ifelse(lfc > 0, "up", "down"), "not_DE"))
}

# 小型边界检查先于真实数据拟合，夸大利用等号阈值会触发失败。
stopifnot(identical(direction_of(c(2, -2, 1, 2, 2), c(.01, .01, .01, .05, .01),
                                c(TRUE, TRUE, TRUE, TRUE, FALSE), list(fdr=.05, lfc=1)),
                    c("up", "down", "not_DE", "not_DE", "untested")))

draw_vector <- function(stem, width, height, plot_code) {
    for (suffix in c("pdf", "svg")) {
        # Windows cairo 设备支持本地字体，SVG 与 PDF 都保留矢量图形。
        target <- paste0(stem, ".", suffix)
        if (suffix == "pdf") grDevices::cairo_pdf(target, width=width, height=height)
        else grDevices::svg(target, width=width, height=height)
        tryCatch(plot_code(), finally=grDevices::dev.off())
    }
    preview <- Sys.getenv("CHEN_STAGE2_PREVIEW")
    if (nzchar(preview)) {
        dir.create(preview, recursive=TRUE, showWarnings=FALSE)
        grDevices::png(file.path(preview, paste0(basename(stem), ".png")),
                       width=width, height=height, units="in", res=110, type="cairo")
        tryCatch(plot_code(), finally=grDevices::dev.off())
    }
}
