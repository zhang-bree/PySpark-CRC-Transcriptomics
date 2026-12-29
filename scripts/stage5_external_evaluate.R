# 仅对时间起点已核实的 OS 端点开放外部评价。
setwd(commandArgs(TRUE)[1])
.libPaths(c(Sys.getenv("CHEN_R_LIB", "env/R-library"),.libPaths()))
library(survival)
library(jsonlite)
d <- "results/extension/stage5"; l <- "data/derived/stage5"
cfg <- fromJSON("scripts/stage5_plan.json")
evidence <- fromJSON(file.path(d,"GSE39582_endpoint_evidence.json"))
rd <- function(n,dir=l) read.delim(file.path(dir,paste0(n,".tsv")),check.names=FALSE,na.strings=c("","NA"))
wr <- function(x,n) write.table(x,file.path(d,paste0(n,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
evaluate <- function() {
 if(!evidence$confirmed_OS) {
   wr(expand.grid(model=c("T-A","T-B"),day=cfg$times,status="not_evaluated_unverified_OS_time_origin",
       AUC=NA_real_,lo=NA_real_,hi=NA_real_), "H1_external_evaluation_status")
   return(invisible(NULL))
 }
 c <- rd("GSE39582_clinical"); s <- rd("GSE39582_frozen_scores")
 z <- merge(c,s,by="patient_id")
 stopifnot(nrow(z)==nrow(c))
 z <- z[!is.na(z$OS_time) & !is.na(z$OS_event),]
 stopifnot(nrow(z)>0,!anyDuplicated(z$patient_id))
 t <- z$OS_time; e <- z$OS_event
 score <- list(); coords <- list(); km <- list(); risk <- list(); association <- list(); weights <- list()
 set.seed(cfg$seed)
 boots <- replicate(cfg$bootstrap,sample.int(nrow(z),replace=TRUE))
 for(n in c("T-A","T-B")) {
    x <- z[[n]]
    dat <- data.frame(t=t,e=e,x=x,group=factor(z[[paste0(n,"_group")]],levels=c("Low","High")))
    C <- concordance(Surv(t,e)~x,dat,reverse=TRUE)
    ci <- pmin(1,pmax(0,C$concordance+qnorm(c(.025,.975))*sqrt(C$var)))
    sf <- survfit(Surv(t,e)~group,dat)
    k <- summary(sf,censored=TRUE); r <- summary(sf,times=c(0,cfg$times),extend=TRUE)
    km[[n]] <- data.frame(model=n,time=k$time,group=k$strata,KM=k$surv,lo=k$lower,hi=k$upper,censor=k$n.censor)
    risk[[n]] <- data.frame(model=n,time=r$time,group=r$strata,risk=r$n.risk)
    cb <- summary(coxph(Surv(t,e)~x,dat))
    association[[n]] <- data.frame(model=n,n=nrow(dat),events=sum(e),C_index=C$concordance,C_lo=ci[1],C_hi=ci[2],
              HR=cb$conf.int[1,1],HR_lo=cb$conf.int[1,3],HR_hi=cb$conf.int[1,4],
              HR_p=cb$coefficients[1,5],logrank=survdiff(Surv(t,e)~group,dat)$pvalue)
    for(h in cfg$times) {
       id <- paste(n,h)
       w <- tryCatch(weight(t,e,h),error=function(err)err)
       if(inherits(w,"error")) {
          score[[id]] <- data.frame(model=n,day=h,at_risk=sum(t>=h),auc=NA,lo=NA,hi=NA,
              nboot=0,status=conditionMessage(w))
          next
       }
       q <- calc(x,w,TRUE)
       boot <- apply(boots,2,function(i) tryCatch(calc(x[i],weight(t[i],e[i],h)),error=function(err)NA_real_))
       good <- sum(is.finite(boot))
       ci <- if(good>=900) unname(quantile(boot,c(.025,.975),na.rm=TRUE)) else c(NA,NA)
       score[[id]] <- data.frame(model=n,day=h,at_risk=sum(t>=h),auc=q$auc,lo=ci[1],hi=ci[2],nboot=good,status="ok")
       coords[[id]] <- data.frame(model=n,day=h,FPR=q$x,TPR=q$y,threshold=q$threshold)
       ess <- function(x) sum(x)^2/sum(x^2)
       weights[[id]] <- data.frame(model=n,day=h,case_n=w$dn,control_n=w$cn,minimum_G=w$min_g,G_t=w$gh,
                               case_ESS=ess(w$cases),control_ESS=ess(w$controls),max_weight=max(w$cases,w$controls))
    }
 }
 for(n in c("score","coords","km","risk","association","weights")) {
    a <- get(n)
    if(length(a)) wr(do.call(rbind,a),paste0("H1_external_",n))
 }
}
# 沿用第四阶段已经锁定的实现与容限。
cfg$minimum_G <- 1e-8
ipcw <- readLines("scripts/stage4_revision_ipcw.R",encoding="UTF-8")
begin <- grep("^weight <-",ipcw)[1]
end <- grep("^cfg_all <-",ipcw)[1]-1L
eval(parse(text=ipcw[begin:end]))
evaluate()
