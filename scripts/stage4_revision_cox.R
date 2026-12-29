# 用锁定 TCGA 文库重建表达，并执行两个预先指定的 Cox 分析。
argv <- commandArgs(TRUE)
setwd(argv[1])
.libPaths(c(Sys.getenv("CHEN_R_LIB", "env/R-library"),.libPaths()))
library(edgeR)
library(survival)
library(survivalROC)
library(jsonlite)
cfg <- fromJSON("scripts/stage4_plan.json")
d <- "results/replication/stage4_revision"
local <- "data/derived/stage4_revision"
s2 <- "results/replication/stage2"
inp <- "data/derived/stage2/input"
rd <- function(p) read.delim(p,check.names=FALSE,na.strings=c("","NA"),fileEncoding="UTF-8")
wr <- function(x,n,dir=d) write.table(x,file.path(dir,paste0(n,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
b <- unlist(cfg$fixed)
candidate <- rd(file.path(s2,"intersection_R/common_all.tsv"))$canonical_symbol
genes <- unique(c(names(b),candidate))
f <- rd(file.path(inp,"TCGA_features.tsv"))
s <- rd(file.path(inp,"TCGA_libraries.tsv"))
q <- rd(file.path(s2,"qc/TCGA_dedup_LRT_libraries.tsv"))
a <- rd(file.path(local,"clinical_OS.tsv"))
stopifnot(nrow(a)==624,!anyDuplicated(a$patient_id),length(candidate)==202)
inc <- which(s$include==1)
index <- match(s$file_id[inc],q$file_id)
stopifnot(!anyNA(index),!anyDuplicated(index))
size <- q$effective_library[index]
lookup <- rd(file.path(d,"gene_mapping_revision.tsv"))
map <- lapply(genes,function(g) which(f$feature_id==lookup$feature_id[match(g,lookup$symbol)]))
names(map) <- genes
available <- lengths(map)==1
ri <- unlist(map[available])
z <- matrix(readBin(file.path(inp,"TCGA_counts.i32"),"integer",n=nrow(f)*nrow(s),size=4,endian="little"),nrow(f))
x <- cpm(z[ri,inc,drop=FALSE],lib.size=size,log=TRUE,prior.count=1)
rm(z)
rownames(x) <- names(ri)
a <- a[!is.na(a$OS_event),]
idx <- match(a$file_id,s$file_id[inc])
stopifnot(!anyNA(idx),all(a$OS_time>0),identical(a$patient_id,s$patient_id[inc][idx]))
expr <- t(x[,idx,drop=FALSE])
v <- data.frame(a[c("patient_id","OS_time","OS_event")],expr,check.names=FALSE)
wr(v,"R_OS_expression",local)
wr(data.frame(symbol=names(map),matched_features=lengths(map),feature_id=vapply(map,function(i) if(length(i)==1) f$feature_id[i] else NA_character_,"")),"expression_mapping")
wr(do.call(rbind,lapply(genes,function(g) {
 u <- if(g %in% colnames(expr)) expr[,g] else numeric()
 qq <- if(length(u)) quantile(u,c(0,.25,.5,.75,1)) else rep(NA_real_,5)
 data.frame(symbol=g,n=length(u),missing=nrow(v)-length(u),min=qq[1],q1=qq[2],median=qq[3],q3=qq[4],max=qq[5])
})),"expression_distribution")
wr(data.frame(symbol=names(b),beta=b),"fixed_coefficients")
safe <- function(form,data) {
 w <- character()
 fit <- tryCatch(withCallingHandlers(coxph(form,data=data,ties="efron",x=TRUE,y=TRUE),
   warning=function(e) {w <<- c(w,conditionMessage(e)); invokeRestart("muffleWarning")}),error=function(e)e)
 ok <- inherits(fit,"coxph") && !length(w) && all(is.finite(coef(fit)))
 list(fit=fit,ok=ok,status=if(ok) "ok" else if(inherits(fit,"error")) conditionMessage(fit) else paste(c("unstable",w),collapse=" | "))
}
safe_formula <- function(g) reformulate(paste0("G",match(g,genes)),"Surv(OS_time, OS_event)")
v_model <- v
names(v_model)[match(genes,names(v_model))] <- paste0("G",seq_along(genes))
restore <- function(x) ifelse(grepl("^G[0-9]+$",x),genes[suppressWarnings(as.integer(substring(x,2)))],x)
stats <- function(fit) {
 cc <- summary(fit)$coefficients
 data.frame(beta=cc[,1],HR=cc[,2],lo=exp(cc[,1]-1.96*cc[,3]),hi=exp(cc[,1]+1.96*cc[,3]),p=cc[,5])
}
u <- do.call(rbind,lapply(candidate,function(g) {
 rr <- if(g %in% names(v)) safe(safe_formula(g),v_model) else list(ok=FALSE,status="missing_or_ambiguous")
 data.frame(symbol=g,if(rr$ok) stats(rr$fit) else data.frame(beta=NA,HR=NA,lo=NA,hi=NA,p=NA),
   n=if(g %in% names(v)) nrow(v) else 0,events=if(g %in% names(v)) sum(v$OS_event) else 0,status=rr$status)
}))
u$BH <- p.adjust(u$p,"BH",n=sum(is.finite(u$p)))
stopifnot(sum(is.finite(u$p))==length(candidate))
u$selected <- !is.na(u$p)&u$p<cfg$univariate_p
wr(u,"univariate_Cox")
ref <- merge(data.frame(symbol=union(cfg$reference32,u$symbol[u$selected])),u,all.x=TRUE,sort=FALSE)
ref$Chen_table1 <- ref$symbol %in% cfg$reference32
ref$Chen_fixed9 <- ref$symbol %in% names(b)
ref$status[is.na(ref$status)] <- "outside_locked_candidates"
wr(ref,"original_32_comparison")
sel <- u$symbol[u$selected]
full <- safe(if(length(sel)) safe_formula(sel) else Surv(OS_time, OS_event)~1,v_model)
wr(data.frame(n=nrow(v),events=sum(v$OS_event),parameters=length(sel),
    events_per_parameter=if(length(sel)) sum(v$OS_event)/length(sel) else NA,
    kappa=if(length(sel)>1) kappa(scale(v[,sel]),exact=TRUE) else NA,status=full$status),"full_model_diagnostics")
if(length(sel)>1) {
 r <- cor(v[,sel])
 wr(data.frame(gene=rownames(r),r,check.names=FALSE),"candidate_correlations")
}
if(full$ok) full$fit$call$data <- quote(v_model)
fits <- list()
for (method in c("backward","both")) {
 trace <- file.path(d,paste0("step_",method,".txt"))
 if(!full$ok || !length(sel)) {writeLines(full$status,trace);next}
 status <- capture.output(fit <- tryCatch(withCallingHandlers(step(full$fit,direction=method,
     scope=list(lower=~1,upper=formula(full$fit)),trace=1),
     warning=function(e) stop(conditionMessage(e))),error=function(e)e))
 writeLines(c(status,if(inherits(fit,"error")) conditionMessage(fit)),trace)
 if(!inherits(fit,"coxph") || !length(coef(fit)) || any(!is.finite(coef(fit)))) next
 history <- fit$anova
 fit <- safe(formula(fit),v_model)
 if(!fit$ok) next
 fit <- fit$fit
 fits[[method]] <- fit
 wr(data.frame(alias=paste0("G",seq_along(genes)),symbol=genes),"cox_variable_dictionary")
 wr(data.frame(symbol=restore(names(coef(fit))),stats(fit)) ,paste0("multivariate_",method))
 wr(as.data.frame(history),paste0("step_history_",method))
 ph <- tryCatch(cox.zph(fit),error=function(e)e)
 if(inherits(ph,"cox.zph")) wr(data.frame(term=restore(rownames(ph$table)),ph$table),paste0("PH_",method))
 influence <- residuals(fit,type="dfbetas")
 if(is.null(dim(influence))) influence <- matrix(influence,ncol=1)
 wr(data.frame(symbol=restore(names(coef(fit))),max_abs_dfbetas=apply(abs(influence),2,max),
    count_over_2_sqrt_n=colSums(abs(influence)>2/sqrt(nrow(v)))),paste0("influence_",method))
 saveRDS(fit,file.path(local,paste0("model_",method,".rds")))
 wr(basehaz(fit,centered=TRUE),paste0("centered_baseline_",method),d)
}
stopifnot(all(names(b) %in% names(v)))
models <- list(A=b)
if(!is.null(fits$backward)) models$B <- setNames(coef(fits$backward),restore(names(coef(fits$backward))))
if(!is.null(fits$both)) models$B_both <- setNames(coef(fits$both),restore(names(coef(fits$both))))
roc <- function(t,e,score,h,method) {
 if(!any(t<=h & e==1) || !any(t>=h) || length(unique(score))<2) stop("insufficient follow-up or score variation")
 arg <- list(Stime=t,status=e,marker=score,predict.time=h,method=method)
 if(method=="NNE") arg$span <- .25*length(t)^(-.20)
 ans <- withCallingHandlers(do.call(survivalROC,arg),warning=function(w) stop(conditionMessage(w)))
 if(!is.finite(ans$AUC)) stop("non-finite AUC")
 ans
}
# 同一 KM 估计的向量化 bootstrap；每个评价日与包函数实测核对。
fast_km <- function(t,e,score,h) {
 o <- order(score)
 t <- t[o]; e <- e[o]; score <- score[o]
 stops <- c(which(diff(score)>0),length(score))
 s <- rep(1,length(t)+1L)
 for(day in sort(unique(t[t<=h & e==1]))) {
   risk <- c(rev(cumsum(rev(t>=day))),0)
   deaths <- c(rev(cumsum(rev(t==day & e==1))),0)
   s <- s*(1-deaths/pmax(risk,1))
 }
 if(s[1]<=0 || s[1]>=1) return(NA_real_)
 after <- stops+1L
 frac <- (length(t)-stops)/length(t)
 tp <- c(1,(1-s[after])*frac/(1-s[1]))
 fp <- c(1,s[after]*frac/s[1])
 sum(-diff(fp)*(head(tp,-1)+tail(tp,-1))/2)
}
ci <- function(x) if(sum(is.finite(x))>=900) unname(quantile(x,c(.025,.975),na.rm=TRUE)) else c(NA_real_,NA_real_)
eval <- list()
metrics <- list()
curve <- list()
kmdata <- list()
riskdata <- list()
set.seed(cfg$seed)
boot <- replicate(cfg$bootstrap_A,sample.int(nrow(v),replace=TRUE))
for(n in names(models)) {
 beta <- models[[n]]
 score <- drop(as.matrix(v[,names(beta),drop=FALSE])%*%beta)
 wr(data.frame(patient_id=v$patient_id,score=score),paste0(n,"_patient_score"),local)
 cutoff <- median(score)
 dat <- transform(v,score=score,group=factor(ifelse(score>cutoff,"High","Low"),levels=c("Low","High")))
 groupkm <- survfit(Surv(OS_time,OS_event)~group,dat)
 k <- summary(groupkm,censored=TRUE)
 kr <- summary(groupkm,times=c(0,cfg$times),extend=TRUE)
 kmdata[[n]] <- data.frame(model=n,time=k$time,group=k$strata,n_risk=k$n.risk,n_censor=k$n.censor,survival=k$surv,lo=k$lower,hi=k$upper)
 riskdata[[n]] <- data.frame(model=n,time=kr$time,group=kr$strata,n_risk=kr$n.risk)
 lr <- survdiff(Surv(OS_time,OS_event)~group,dat)
 hc <- concordance(Surv(OS_time,OS_event)~score,dat,reverse=TRUE)
 hc_ci <- hc$concordance+c(-1,1)*qnorm(.975)*sqrt(hc$var)
 scfit <- safe(Surv(OS_time,OS_event)~score,dat)
 metrics[[n]] <- data.frame(model=n,n=nrow(v),events=sum(v$OS_event),genes=length(beta),cutoff=cutoff,
    low=sum(dat$group=="Low"),high=sum(dat$group=="High"),logrank_p=lr$pvalue,
    c_index=hc$concordance,c_lo=max(0,hc_ci[1]),c_hi=min(1,hc_ci[2]),
    if(scfit$ok) stats(scfit$fit) else data.frame(beta=NA,HR=NA,lo=NA,hi=NA,p=NA))
 ev <- list()
 for(method in c("KM","NNE")) for(h in cfg$times) {
   fit <- tryCatch(roc(v$OS_time,v$OS_event,score,h,method),error=function(e)e)
   lim <- c(NA_real_,NA_real_)
   ok <- !inherits(fit,"error")
   successful <- 0
   if(ok) {
     curve[[paste(n,method,h)]] <- data.frame(model=n,method=method,day=h,FPR=fit$FP,TPR=fit$TP)
     if(n=="A" && method=="KM") {
       stopifnot(abs(fast_km(v$OS_time,v$OS_event,score,h)-fit$AUC)<1e-10)
       sample_auc <- apply(boot,2,function(i) tryCatch(fast_km(v$OS_time[i],v$OS_event[i],score[i],h),
          error=function(e) NA_real_))
       lim <- ci(sample_auc)
       successful <- sum(is.finite(sample_auc))
     }
   }
   ev[[paste(method,h)]] <- data.frame(model=n,method=method,day=h,at_risk=sum(v$OS_time>=h),
        auc=if(ok) fit$AUC else NA,lo=lim[1],hi=lim[2],bootstrap_success=successful,
        status=if(ok) "ok" else conditionMessage(fit))
 }
 eval[[n]] <- do.call(rbind,ev)
 ord <- order(score)
 plotdata <- data.frame(rank=seq_along(ord),score=score[ord],group=dat$group[ord],
     time=v$OS_time[ord],event=v$OS_event[ord],v[ord,names(beta),drop=FALSE],check.names=FALSE)
 wr(plotdata,paste0(n,"_risk_plot_data"),local)
 wr(data.frame(patient_id=v$patient_id,score=score),paste0(n,"_patient_score"),local)
}
wr(do.call(rbind,metrics),"model_metrics")
wr(do.call(rbind,eval),"time_AUC")
wr(do.call(rbind,curve),"time_ROC_coordinates")
wr(do.call(rbind,kmdata),"KM_coordinates")
wr(do.call(rbind,riskdata),"KM_at_risk")
write_json(list(coefficients=lapply(models,as.list),median_cutoff=setNames(lapply(metrics,function(z) z$cutoff),names(metrics)),
    origin="GDC index equals primary diagnosis at day zero",scale="edgeR log2 CPM with frozen TMM effective sizes; prior.count=1",
    mapping="Unique HGNC symbol to GENCODE row; no substitutions",population="TCGA-COAD/READ primary tissue with unambiguous positive OS",
    fixed_baseline="unavailable",seed=cfg$seed),file.path(d,"model_lock.json"),auto_unbox=TRUE,pretty=TRUE,digits=16)
writeLines(capture.output(sessionInfo()),file.path(d,"R_sessionInfo.txt"))


