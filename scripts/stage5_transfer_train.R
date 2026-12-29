# H1 迁移模型只读 TCGA OS；外部评分只能在模型锁定后产生。
setwd(commandArgs(TRUE)[1])
.libPaths(c(Sys.getenv("CHEN_R_LIB", "env/R-library"),.libPaths()))
library(survival)
library(jsonlite)
d <- "results/extension/stage5"
l <- "data/derived/stage5"
p <- fromJSON("scripts/stage5_plan.json")
rd <- function(path) read.delim(path,check.names=FALSE,na.strings="NA")
wr <- function(x,name,dir=d) write.table(x,file.path(dir,paste0(name,".tsv")),row.names=FALSE,sep="\t",quote=FALSE,na="NA")
old <- fromJSON("results/replication/stage4_revision/model_lock_v2.json",simplifyVector=FALSE)
x <- rd("data/derived/stage4_revision/R_OS_expression.tsv")
stopifnot(nrow(x)==590L,sum(x$OS_event)==121L,!anyDuplicated(x$patient_id))
g <- unique(unlist(lapply(old$models[c("A","B")],function(m) unlist(m$gene_order))))
rank_matrix <- function(dat,genes) {
 m <- as.matrix(dat[,genes,drop=FALSE])
 stopifnot(all(is.finite(m)))
 out <- vapply(genes,function(a) qnorm((rank(m[,a],ties.method="average")-.5)/nrow(m)),numeric(nrow(m)))
 colnames(out) <- genes
 out
}
audit <- function(dat,genes,cohort) data.frame(cohort=cohort,gene=genes,n=nrow(dat),
    missing=sapply(dat[,genes,drop=FALSE],function(x) sum(!is.finite(x))),
    n_unique=sapply(dat[,genes,drop=FALSE],function(x) length(unique(x))))
inp <- rank_matrix(x,g)
locked <- list(version="stage5_transfer_1",scope="trained in 590 TCGA OS-complete primary tumor cases",
   expression=p$rank,ties="average",missing="no score if a required gene is missing",threshold_rule="higher than frozen TCGA score median",
   endpoint="all-cause mortality",times=p$times,seed=p$seed,primary=p$primary,
   external_outcomes_opened=FALSE,R=R.version.string,survival=as.character(packageVersion("survival")),models=list())
coef_rows <- list()
for(n in c("A","B")) {
 genes <- unlist(old$models[[n]]$gene_order)
 dat <- data.frame(OS_time=x$OS_time,OS_event=x$OS_event,inp[,genes,drop=FALSE],check.names=FALSE)
 fit <- withCallingHandlers(coxph(reformulate(paste0("\u0060",genes,"\u0060"),"Surv(OS_time, OS_event)"),
      data=dat,ties="efron",x=TRUE),warning=function(w) stop(conditionMessage(w)))
 b <- setNames(unname(coef(fit)),genes)
 stopifnot(all(is.finite(b)))
 score <- drop(inp[,genes,drop=FALSE]%*%b)
 concord <- concordance(Surv(OS_time,OS_event)~score,dat,reverse=TRUE)
 locked$models[[paste0("T-",n)]] <- list(gene_order=genes,coefficients=as.list(b),
    TCGA_median=median(score),n=fit$n,events=fit$nevent,apparent_TCGA_C_index=concord$concordance)
 cf <- summary(fit)$coefficients
 coef_rows[[n]] <- data.frame(model=paste0("T-",n),gene=genes,beta=b,HR=exp(b),p=cf[,5])
 saveRDS(fit,file.path(l,paste0("T-",n,"_cox.rds")))
 wr(data.frame(patient_id=x$patient_id,score=score),paste0("TCGA_T-",n,"_score"),l)
}
write_json(locked,file.path(d,"H1_transfer_model_lock.json"),pretty=TRUE,auto_unbox=TRUE,digits=16)
wr(do.call(rbind,coef_rows),"H1_transfer_coefficients")
ext <- rd(file.path(l,"GSE39582_expression.tsv"))
stopifnot(nrow(ext)==566L,!anyDuplicated(ext$patient_id))
ext_m <- rank_matrix(ext,g)
locked <- fromJSON(file.path(d,"H1_transfer_model_lock.json"),simplifyVector=FALSE)
scores <- ext[,c("patient_id","gsm")]
for(n in names(locked$models)) {
 m <- locked$models[[n]]
 genes <- unlist(m$gene_order)
 scores[[n]] <- drop(ext_m[,genes,drop=FALSE]%*%unlist(m$coefficients)[genes])
 scores[[paste0(n,"_group")]] <- ifelse(scores[[n]]>m$TCGA_median,"High","Low")
}
wr(scores,"GSE39582_frozen_scores",l)
wr(rbind(audit(x,g,"TCGA"),audit(ext,g,"GSE39582")),"H1_rank_transform_audit")
