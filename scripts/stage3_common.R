# 从指定项目读取锁定参数，第二阶段目录只作输入。
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,grepl("^stage3[A-Za-z0-9_-]*$",args[2]))
root <- normalizePath(args[1],mustWork=TRUE,winslash="/")
run <- args[2]
.libPaths(c(Sys.getenv("CHEN_R_LIB",file.path(root,"env","R-library")),.libPaths()))
plan <- jsonlite::fromJSON(file.path(root,"scripts","stage3_plan.json"),simplifyVector=FALSE)
main <- file.path(root,"results","replication",run)
stage2 <- file.path(root,"results","replication",plan$stage2_run)
input <- file.path(root,"data","derived",plan$stage2_run,"input")
figures <- file.path(main,"figures")
dir.create(figures,showWarnings=FALSE,recursive=TRUE)
read_tsv <- function(path) read.delim(path,sep="\t",quote="",comment.char="",check.names=FALSE,
                                      colClasses="character",fileEncoding="UTF-8",na.strings="NA")
write_tsv <- function(data,path) write.table(data,path,sep="\t",row.names=FALSE,quote=FALSE,
                                            na="NA",fileEncoding="UTF-8")
draw <- function(name,width,height,plotter) {
    for (extension in c("pdf","svg")) {
        path <- file.path(figures,paste0(name,".",extension))
        if (extension=="pdf") grDevices::cairo_pdf(path,width,height)
        else grDevices::svg(path,width,height)
        tryCatch(plotter(),finally=grDevices::dev.off())
    }
    preview <- Sys.getenv("CHEN_STAGE3_PREVIEW")
    if (nzchar(preview)) {
        dir.create(preview,showWarnings=FALSE,recursive=TRUE)
        grDevices::png(file.path(preview,paste0(name,".png")),res=105,units="in",
                       width=width,height=height,type="cairo")
        tryCatch(plotter(),finally=grDevices::dev.off())
    }
}
