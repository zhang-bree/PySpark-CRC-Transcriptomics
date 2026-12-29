# 外部 OS 探索性评价。输入只允许来自冻结后的预测及端点结合记录。
setwd(commandArgs(TRUE)[1])
.libPaths(c(Sys.getenv("CHEN_R_LIB", "env/R-library"),.libPaths()))
library(jsonlite);library(survival)
d <- "results/extension/stage6"; l <- "data/derived/stage6"
rd <- function(n,dir=l) read.delim(file.path(dir,paste0(n,".tsv")),check.names=FALSE,na.strings=c("","NA"))
wr <- function(x,n) write.table(x,file.path(d,paste0(n,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
plan <- fromJSON("scripts/stage6_plan.json")
gate <- fromJSON(file.path(d,"external_outcome_release_gate.json"))
stopifnot(length(gate$sha256)>10)
f <- rd("external_predictions_frozen")
o <- rd("external_OS_exploratory")
s <- merge(f,o,by="patient_id")
stopifnot(nrow(s)==566,all(s$valid==!is.na(s$OS_time)))
s <- s[s$valid==1,]
stopifnot(nrow(s)==556)
t <- s$OS_time;e <- s$OS_event
cfg <- list(minimum_G=1e-8)
source_text <- readLines("scripts/stage4_revision_ipcw.R",encoding="UTF-8")
eval(parse(text=source_text[grep("^weight <-",source_text)[1]:(grep("^cfg_all <-",source_text)[1]-1L)]))
models <- c("T-A","T-B",sub("_1095$","",grep("^M[1-4].*_1095$",names(s),value=TRUE)))
set.seed(plan$seed)
boot <- replicate(plan$bootstrap,sample.int(nrow(s),replace=TRUE))
ip <- list(); coordinates <- list(); ci <- list(); km <- list(); risk <- list(); status <- list()
groupsurv <- function(t,e,grp,n) {
 z <- data.frame(t=t,e=e,group=droplevels(factor(grp)))
 if(nlevels(z$group)<2) {
   status[[n]] <<- data.frame(model=n,group_test="unavailable_single_risk_group",logrank=NA_real_,n=nrow(z),events=sum(e))
   return(invisible(NULL))
 }
 f <- survfit(Surv(t,e)~group,z)
 a <- summary(f,censored=TRUE); b <- summary(f,times=c(0,plan$times),extend=TRUE)
 km[[n]] <<- data.frame(model=n,group=a$strata,day=a$time,KM=a$surv,lo=a$lower,hi=a$upper,censor=a$n.censor)
 risk[[n]] <<- data.frame(model=n,group=b$strata,day=b$time,at_risk=b$n.risk)
 status[[n]] <<- data.frame(model=n,group_test="ok",logrank=survdiff(Surv(t,e)~group,z)$pvalue,n=nrow(z),events=sum(e))
}
for(n in models) {
 marker <- if(n %in% c("T-A","T-B")) matrix(s[[n]],nrow(s),3) else as.matrix(s[,paste(n,plan$times,sep="_")])
 cc <- concordance(Surv(t,e)~marker[,2],reverse=TRUE)
 cl <- pmin(1,pmax(0,cc$concordance+qnorm(c(.025,.975))*sqrt(cc$var)))
 hfit <- tryCatch(summary(coxph(Surv(t,e)~marker[,2])),error=function(er)NULL)
 ci[[n]] <- data.frame(model=n,C_index=cc$concordance,C_lo=cl[1],C_hi=cl[2],
      HR=if(is.null(hfit))NA else hfit$conf.int[1,1],HR_lo=if(is.null(hfit))NA else hfit$conf.int[1,3],
      HR_hi=if(is.null(hfit))NA else hfit$conf.int[1,4],HR_p=if(is.null(hfit))NA else hfit$coefficients[1,5])
 groupsurv(t,e,s[[paste0(n,"_group")]],n)
 for(j in seq_along(plan$times)) {
    h <- plan$times[j]; x <- marker[,j]
    w <- tryCatch(weight(t,e,h),error=function(er)er)
    id <- paste(n,h)
    if(inherits(w,"error")) {
       ip[[id]] <- data.frame(model=n,day=h,auc=NA,lo=NA,hi=NA,n_boot=0,at_risk=sum(t>=h),G=NA,
           cases=NA,controls=NA,max_weight=NA,case_ESS=NA,control_ESS=NA,status=conditionMessage(w))
       next
    }
    q <- calc(x,w,TRUE)
    bs <- apply(boot,2,function(i) tryCatch(calc(x[i],weight(t[i],e[i],h)),error=function(er)NA_real_))
    ns <- sum(is.finite(bs))
    lim <- if(ns>=900) unname(quantile(bs,c(.025,.975),na.rm=TRUE)) else c(NA,NA)
    ess <- function(a) sum(a)^2/sum(a^2)
    ip[[id]] <- data.frame(model=n,day=h,auc=q$auc,lo=lim[1],hi=lim[2],n_boot=ns,at_risk=sum(t>=h),G=w$gh,
                    cases=w$dn,controls=w$cn,max_weight=max(w$cases,w$controls),case_ESS=ess(w$cases),control_ESS=ess(w$controls),
                    status=if(ns>=900)"exploratory_OS" else "exploratory_OS_CI_missing")
    coordinates[[id]] <- data.frame(model=n,day=h,FPR=q$x,TPR=q$y)
 }
}
groupsurv(t,e,paste0("C",s$cluster),"H2_external")
wr(do.call(rbind,ip),"external_IPCW_AUC")
wr(do.call(rbind,coordinates),"external_ROC_coordinates")
wr(do.call(rbind,ci),"external_C_index")
wr(do.call(rbind,status),"external_logrank")
wr(do.call(rbind,km),"external_KM")
wr(do.call(rbind,risk),"external_KM_at_risk")
cat("Exploratory endpoint complete:",nrow(s),sum(e),"\n")
