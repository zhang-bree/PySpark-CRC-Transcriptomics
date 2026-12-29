# IPCW 累计病例/动态对照。每次重抽样重新估计删失生存函数。
setwd(commandArgs(TRUE)[1])
.libPaths(c(Sys.getenv("CHEN_R_LIB", "env/R-library"),.libPaths()))
library(jsonlite)
library(survival)
library(survivalROC)
suppressPackageStartupMessages(library(edgeR))
d <- "results/replication/stage4_revision"
l <- "data/derived/stage4_revision"
cfg <- fromJSON("scripts/stage4_revision_plan.json")
base <- fromJSON("scripts/stage4_plan.json")
rd <- function(n,dir=d) read.delim(file.path(dir,paste0(n,".tsv")),check.names=FALSE)
wr <- function(x,n) write.table(x,file.path(d,paste0(n,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
z <- rd("R_OS_expression",l)
old <- "data/derived/stage4"
lock <- fromJSON(file.path(d,"model_lock.json"),simplifyVector=FALSE)
k <- rd("model_metrics")
map <- rd("gene_mapping_revision")
t <- z$OS_time; e <- z$OS_event
weight <- function(t,e,h) {
 sf <- survfit(Surv(t,1-e)~1)
 lookup <- c(1,sf$surv)
 is_case <- t<=h & e==1
 is_control <- t>h
 left <- lookup[findInterval(t,sf$time,left.open=TRUE)+1L]
 gh <- lookup[findInterval(h,sf$time)+1L]
 if(!any(is_case) || !any(is_control) || min(c(left[is_case],gh))<=cfg$minimum_G) stop("insufficient IPCW support")
 cases <- ifelse(is_case,1/left,0)
 controls <- ifelse(is_control,1/gh,0)
 list(cases=cases,controls=controls,gh=gh,min_g=min(c(left[is_case],gh)),dn=sum(is_case),cn=sum(is_control))
}
calc <- function(score,w,full=FALSE) {
 o <- order(score,decreasing=TRUE)
 ends <- c(which(diff(score[o])!=0),length(score))
 c1 <- w$cases[o]; c0 <- w$controls[o]
 y <- c(0,cumsum(c1)[ends]/sum(c1)); x <- c(0,cumsum(c0)[ends]/sum(c0))
 area <- sum(diff(x)*(head(y,-1)+tail(y,-1))/2)
 if(full) list(auc=area,x=x,y=y,threshold=c(Inf,score[o][ends])) else area
}
cfg_all <- list(version=cfg$version,models=list(),times=cfg$times,estimand=cfg$primary_future_auc,
    censoring=cfg$censoring_distribution,bootstrap_CI=cfg$CI,seed=cfg$seed,precision_tolerance=cfg$tolerance,
    expression=list(scale="edgeR log2 CPM",counts="STAR unstranded raw counts",prior_count=1,
       effective_library="stage2 filtered library * TMM factor; edgeR prior scaled over all 675 libraries"),
    mapping="stage2 versioned Ensembl for candidate genes; unique stage1 annotation fallback for fixed-only genes",
    outcome=list(origin=lock$origin,event="1 verified all-cause death; 0 censored at verified last follow-up",
      missing="exclude unresolved, missing, non-positive or contradictory outcome; no imputation; fixed signatures require all features"),
    population=lock$population,n=nrow(z),events=sum(e),high_risk="score > TCGA median",fixed_baseline="unavailable",
    software=list(R=R.version.string,survival=as.character(packageVersion("survival")),
      survivalROC=as.character(getNamespaceVersion("survivalROC")),edgeR=as.character(getNamespaceVersion("edgeR")),
      jsonlite=as.character(packageVersion("jsonlite"))),
    input_sha256=fromJSON(file.path(d,"input_sha256.json"),simplifyVector=FALSE))
for(n in names(lock$coefficients)) {
 b <- lock$coefficients[[n]]
 cfg_all$models[[n]] <- list(gene_order=names(b),coefficients=b,cutoff=k$cutoff[k$model==n],
    features=as.list(setNames(map$feature_id[match(names(b),map$symbol)],names(b))),
    baseline=if(n=="A") NULL else paste0("baseline_",if(n=="B") "backward" else "both"))
}
write_json(cfg_all,file.path(d,"model_lock_v2.json"),pretty=TRUE,auto_unbox=TRUE,digits=16,null="null")
roundtrip <- fromJSON(file.path(d,"model_lock_v2.json"),simplifyVector=FALSE)
checks <- list(); coords <- list(); metrics <- list(); audit <- list()
set.seed(cfg$seed)
boots <- replicate(cfg$bootstrap,sample.int(nrow(z),replace=TRUE))
for(n in names(roundtrip$models)) {
 m <- roundtrip$models[[n]]
 ord <- unlist(m$gene_order)
 b <- unlist(m$coefficients)[ord]
 actual <- drop(as.matrix(z[,ord,drop=FALSE])%*%b)
 expected <- rd(paste0(n,"_patient_score"),l)
 diff <- max(abs(actual-expected$score[match(z$patient_id,expected$patient_id)]))
 old_diff <- if(n=="A" && file.exists(file.path(old,"A_patient_score.tsv"))) {
     old_scores <- rd("A_patient_score",old)
     max(abs(actual-old_scores$score[match(z$patient_id,old_scores$patient_id)]))
 } else NA_real_
 stopifnot(diff<cfg$tolerance, n!="A" || ((is.na(old_diff) || old_diff<cfg$tolerance) && identical(unname(b),unname(unlist(base$fixed)))))
 checks[[n]] <- data.frame(model=n,n=nrow(z),max_roundtrip_error=diff,max_prepatch_A_error=old_diff,tolerance=cfg$tolerance)
 if(!n %in% c("A","B")) next
 for(h in cfg$times) {
    w <- weight(t,e,h)
    est <- calc(actual,w,TRUE)
    boot <- apply(boots,2,function(i) tryCatch(calc(actual[i],weight(t[i],e[i],h)),error=function(err) NA_real_))
    nboot <- sum(is.finite(boot))
    ci <- if(nboot>=900) unname(quantile(boot,c(.025,.975),na.rm=TRUE)) else c(NA_real_,NA_real_)
    name <- paste(n,h)
    metrics[[name]] <- data.frame(model=n,method="IPCW",day=h,at_risk=sum(t>=h),auc=est$auc,
      lo=ci[1],hi=ci[2],bootstrap_success=nboot,status=if(nboot>=900)"ok" else "CI_unavailable")
    coords[[name]] <- data.frame(model=n,method="IPCW",day=h,FPR=est$x,TPR=est$y,threshold=est$threshold)
    ess <- function(w) sum(w)^2/sum(w^2)
    audit[[name]] <- data.frame(model=n,day=h,cases=w$dn,dynamic_controls=w$cn,G_horizon=w$gh,
     minimum_G=w$min_g,max_case_weight=max(w$cases),control_weight=max(w$controls),
     case_ESS=ess(w$cases),control_ESS=ess(w$controls))
 }
}
wr(do.call(rbind,checks),"model_lock_roundtrip")
new <- do.call(rbind,metrics); wr(new,"IPCW_AUC"); wr(do.call(rbind,audit),"IPCW_weight_audit")
old_curves <- rd("time_ROC_coordinates")
old_curves$threshold <- NA_real_
all <- rbind(old_curves,do.call(rbind,coords))
all$point_order <- ave(seq_len(nrow(all)),all$model,all$method,all$day,FUN=seq_along)
wr(all,"all_ROC_coordinates")
wr(rbind(rd("time_AUC"),new),"all_AUC")
pieces <- split(all,list(all$model,all$method,all$day),drop=TRUE)
checks <- do.call(rbind,lapply(pieces,function(r) {
 # survivalROC returns the descending FPR order; convert direction for diagnostics only.
 if(r$FPR[1]>tail(r$FPR,1)) r <- r[nrow(r):1,]
 data.frame(model=r$model[1],method=r$method[1],day=r$day[1],
    min_FPR=min(r$FPR),max_FPR=max(r$FPR),min_TPR=min(r$TPR),max_TPR=max(r$TPR),
    points_outside=sum(r$FPR < -1e-12 | r$FPR > 1+1e-12 | r$TPR < -1e-12 | r$TPR > 1+1e-12),
    decreasing_FPR=sum(diff(r$FPR)< -1e-12),decreasing_TPR=sum(diff(r$TPR)< -1e-12))
}))
stopifnot(all(checks$points_outside[checks$method=="IPCW"]==0),
          all(checks$decreasing_FPR[checks$method=="IPCW"]==0),all(checks$decreasing_TPR[checks$method=="IPCW"]==0))
wr(checks,"ROC_coordinate_checks")

