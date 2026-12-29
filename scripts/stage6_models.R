# 嵌套生存评估。只读取 TCGA 结局；外部输入在最终拟合阶段仅含表达。
setwd(commandArgs(TRUE)[1])
.libPaths(c(Sys.getenv("CHEN_R_LIB", "env/R-library"),.libPaths()))
library(survival); library(glmnet); library(ranger); library(jsonlite)
d <- "results/extension/stage6"; l <- "data/derived/stage6"
dir.create(d,showWarnings=FALSE,recursive=TRUE); dir.create(l,showWarnings=FALSE,recursive=TRUE)
plan <- fromJSON("scripts/stage6_plan.json")
rd <- function(p) read.delim(p,check.names=FALSE,na.strings=c("","NA"))
wr <- function(x,n,dir=d) write.table(x,file.path(dir,paste0(n,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
genes <- rd("results/replication/stage2/intersection_R/common_all.tsv")$canonical_symbol
lock4 <- fromJSON("results/replication/stage4_revision/model_lock_v2.json",simplifyVector=FALSE)
fixed <- unlist(lock4$models$A$coefficients)
nine <- names(fixed)
allg <- unique(c(genes,nine))
x <- rd("data/derived/stage4_revision/R_OS_expression.tsv")
cl <- rd("data/derived/stage5/TCGA_clinical.tsv")
cl <- cl[match(x$patient_id,cl$patient_id),]
stopifnot(nrow(x)==590,sum(x$OS_event)==121,!anyDuplicated(x$patient_id),identical(x$patient_id,cl$patient_id))
expr <- as.matrix(x[,allg,drop=FALSE])
safe <- paste0("g",seq_along(allg)); names(safe) <- allg
colnames(expr) <- unname(safe)
gcols <- unname(safe[genes]); ninecols <- unname(safe[nine])
restore <- function(a) ifelse(a %in% safe,names(safe)[match(a,safe)],a)
t <- x$OS_time; e <- x$OS_event
cfg <- list(minimum_G=1e-8)
ipcw <- readLines("scripts/stage4_revision_ipcw.R",encoding="UTF-8")
eval(parse(text=ipcw[grep("^weight <-",ipcw)[1]:(grep("^cfg_all <-",ipcw)[1]-1L)]))
set.seed(plan$seed)
folds <- function(E) {
 f <- integer(length(E))
 for(v in 0:1) {i <- which(E==v); f[i] <- sample(rep(seq_len(5),length.out=length(i)))}
 f
}
outer <- folds(e)
inner <- lapply(1:5,function(k) folds(e[outer!=k]))
final_inner <- folds(e)
wr(data.frame(patient_id=x$patient_id,outer_fold=outer),"CV_patient_partition",l)
fold_items <- list(); phase <- ""; outfold <- 0L
record <- function(k,i,tr,va) {
 stopifnot(!length(intersect(tr,va)),length(unique(c(tr,va)))==length(tr)+length(va))
 fold_items[[length(fold_items)+1L]] <<- data.frame(phase=phase,outer=k,inner=i,train_n=length(tr),test_n=length(va),
    train_events=sum(e[tr]),test_events=sum(e[va]),overlap=0)
}
scale_pair <- function(x,y) {
 med <- apply(x,2,median,na.rm=TRUE)
 stopifnot(all(is.finite(med)))
 for(j in seq_len(ncol(x))) {
    x[!is.finite(x[,j]),j] <- med[j]; y[!is.finite(y[,j]),j] <- med[j]
 }
 mu <- colMeans(x); sd <- apply(x,2,sd); sd[!is.finite(sd)|sd==0] <- 1
 list(a=scale(x,mu,sd),b=scale(y,mu,sd),median=med,mean=mu,sd=sd)
}
normal_rank <- function(m) {
 out <- apply(m,2,function(z) qnorm((rank(z,ties.method="average")-.5)/length(z)))
 colnames(out) <- colnames(m)
 out
}
mapped_rank <- function(x,y) {
 a <- normal_rank(x)
 b <- vapply(seq_len(ncol(x)),function(j) {
    s <- sort(x[,j]); z <- y[,j]
    fraction <- (findInterval(z,s)+findInterval(z,s,left.open=TRUE))/2/length(s)
    qnorm(pmin(1-.5/length(s),pmax(.5/length(s),fraction)))
 },numeric(nrow(y)))
 colnames(b) <- colnames(x)
 list(a=a,b=b)
}
auc <- function(v,et,ee,h) tryCatch(calc(v,weight(et,ee,h)),error=function(err) NA_real_)
lambda <- 10^seq(plan$lambda_log10_max,plan$lambda_log10_min,length.out=plan$lambda_count)
params <- plan$rsf_grid
traces <- list(); curveout <- list(); chosen <- list(); selected <- list(); exceptions <- list()
save_failure <- function(model,msg) {
 exceptions[[length(exceptions)+1L]] <<- data.frame(phase=phase,outer=outfold,model=model,reason=gsub("[[:space:]]+"," ",msg))
}
res <- function(code,model) tryCatch(withCallingHandlers(code,warning=function(w) stop(conditionMessage(w))),
                error=function(err) {save_failure(model,conditionMessage(err));NULL})
cox <- function(a,tt,ee,term=colnames(a)) {
 data <- data.frame(t=tt,e=ee,a,check.names=FALSE)
 f <- reformulate(if(length(term)) term else "1","Surv(t,e)")
 fit <- coxph(f,data,ties="efron",x=TRUE)
 if(any(!is.finite(coef(fit)))) stop("nonfinite Cox coefficients")
 fit$call$data <- quote(data)
 fit
}
coxp <- function(fit,a) drop(predict(fit,newdata=data.frame(a,check.names=FALSE),type="lp",reference="zero"))
forest <- function(a,tt,ee,j,trees,seed,importance="none") {
 data <- data.frame(t=tt,e=ee,a,check.names=FALSE)
 ranger(Surv(t,e)~.,data=data,num.trees=trees,mtry=params[j,1],min.node.size=params[j,2],
        splitrule="logrank",importance=importance,seed=seed,num.threads=plan$threads,write.forest=TRUE)
}
rsfp <- function(fit,b) {
 f <- predict(fit,data=data.frame(b,check.names=FALSE),num.threads=plan$threads)
 pos <- findInterval(plan$times,f$unique.death.times)
 mat <- cbind(1,f$survival)
 1-mat[,pos+1L,drop=FALSE]
}
tune <- function(index,fold,ranked) {
 la <- matrix(NA_real_,5,length(lambda)); rf <- matrix(NA_real_,5,nrow(params))
 for(j in 1:5) {
    tr <- index[fold!=j]; va <- index[fold==j]
    record(outfold,j,tr,va)
    xx <- expr[tr,gcols,drop=FALSE]; yy <- expr[va,gcols,drop=FALSE]
    if(ranked) { q <- mapped_rank(xx,yy); xx <- q$a; yy <- q$b }
    zz <- scale_pair(xx,yy)
    m <- res(glmnet(zz$a,Surv(t[tr],e[tr]),family="cox",lambda=lambda,alpha=1,standardize=FALSE,cox.ties="breslow"),"M3_inner")
    if(!is.null(m)) {
       pr <- predict(m,zz$b,s=lambda,type="link")
       la[j,] <- apply(pr,2,auc,et=t[va],ee=e[va],h=plan$tune_day)
    }
    for(i in seq_len(nrow(params))) {
      m <- res(forest(zz$a,t[tr],e[tr],i,plan$rsf_trees,plan$seed+100L*outfold+10L*j+i),"M4_inner")
      if(!is.null(m)) rf[j,i] <- auc(rsfp(m,zz$b)[,2],t[va],e[va],plan$tune_day)
    }
 }
 means <- function(a) ifelse(colSums(is.finite(a))>=4,colMeans(a,na.rm=TRUE),NA_real_)
 se <- function(a) apply(a,2,sd,na.rm=TRUE)/sqrt(colSums(is.finite(a)))
 lm <- means(la); rm <- means(rf)
 best <- if(all(is.na(lm))) NA_integer_ else which.max(lm)
 one <- if(is.na(best)) NA_integer_ else min(which(lm>=lm[best]-se(la)[best]))
 ri <- if(all(is.na(rm))) NA_integer_ else which.max(rm)
 traces[[length(traces)+1L]] <<- rbind(
  data.frame(phase=phase,outer=outfold,method="LASSO",parameter=rep(lambda,each=5),inner=1:5,AUC=as.vector(la)),
  data.frame(phase=phase,outer=outfold,method="RSF",parameter=rep(seq_len(nrow(params)),each=5),inner=1:5,AUC=as.vector(rf)))
 chosen[[length(chosen)+1L]] <<- data.frame(phase=phase,outer=outfold,lambda_min=if(!is.na(best))lambda[best] else NA,
    lambda_1se=if(!is.na(one))lambda[one] else NA,rsf_id=ri,mtry=params[ri,1],nodesize=params[ri,2])
 list(best=best,one=one,rsf=ri)
}
stage <- toupper(sub("^STAGE +","",toupper(cl$stage)))
stage <- ifelse(grepl("^IV",stage),"IV",ifelse(grepl("^III",stage),"III",ifelse(grepl("^II",stage),"II",ifelse(grepl("^I",stage),"I","U"))))
stage[is.na(stage)] <- "U"
clinical <- function(tr,va) {
 a <- cl$age; missing <- is.na(a); a[missing] <- median(a[tr],na.rm=TRUE)
 m <- cbind(age=a,stageII=stage=="II",stageIII=stage=="III",stageIV=stage=="IV",unknown=stage=="U",missing_age=missing)
 take <- apply(m[tr,,drop=FALSE],2,sd)>0
 list(a=m[tr,take,drop=FALSE],b=m[va,take,drop=FALSE])
}
stepfold <- function(z,tt,ee) {
 p <- vapply(colnames(z),function(g) {
   tryCatch(withCallingHandlers(summary(cox(z[,g,drop=FALSE],tt,ee))$coefficients[1,5],
        warning=function(w) stop(conditionMessage(w))),error=function(err) NA_real_)
 },0.0)
 wr(data.frame(gene=restore(names(p)),p=p,selected=is.finite(p)&p<.05),paste0("M2_univariate_",phase,"_",outfold))
 s <- names(p)[is.finite(p)&p<.05]
 fitdata <- data.frame(t=tt,e=ee,z,check.names=FALSE)
 full <- cox(z,tt,ee,s)
 full$call$data <- fitdata
 full$call$formula <- formula(full)
 if(!length(s)) return(full)
 history <- capture.output(fit <- step(full,scope=list(lower=~1,upper=formula(full)),direction="backward",trace=1))
 writeLines(history,file.path(d,paste0("M2_step_",phase,"_",outfold,".log")))
 if(any(!is.finite(coef(fit)))) stop("final step coefficients not finite")
 fit
}
coef_report <- function(b,model) {
 if(length(b)) selected[[length(selected)+1L]] <<- data.frame(phase=phase,outer=outfold,model=model,gene=restore(names(b)),beta=as.numeric(b))
}
evaluate <- function(pred,va,model) {
 if(is.null(pred)) return(data.frame(phase=phase,fold=outfold,model=model,day=plan$times,n=length(va),
      events=sum(e[va]),at_risk=sapply(plan$times,function(h)sum(t[va]>=h)),AUC=NA,C_index=NA,G=NA,
      cases=NA,controls=NA,max_weight=NA,case_ESS=NA,control_ESS=NA,status="model_failed"))
 if(is.null(dim(pred))) pred <- matrix(pred,nrow=length(va),ncol=3)
 cp <- concordance(Surv(t[va],e[va])~pred[,2],reverse=TRUE)$concordance
 ans <- lapply(seq_along(plan$times),function(j) {
   h <- plan$times[j]
   w <- tryCatch(weight(t[va],e[va],h),error=function(er)er)
   ok <- !inherits(w,"error")
   rr <- if(ok) calc(pred[,j],w,TRUE) else NULL
   if(ok) curveout[[length(curveout)+1L]] <<- data.frame(model=model,fold=outfold,day=h,FPR=rr$x,TPR=rr$y)
   ess <- function(x) sum(x)^2/sum(x^2)
   data.frame(phase=phase,fold=outfold,model=model,day=h,n=length(va),events=sum(e[va]),at_risk=sum(t[va]>=h),
     AUC=if(ok) rr$auc else NA,C_index=cp,G=if(ok) w$gh else NA,
     cases=if(ok)w$dn else NA,controls=if(ok)w$cn else NA,max_weight=if(ok) max(w$cases,w$controls) else NA,
     case_ESS=if(ok) ess(w$cases) else NA,control_ESS=if(ok)ess(w$controls) else NA,status=if(ok)"ok" else conditionMessage(w))
 })
 wr(data.frame(patient_id=x$patient_id[va],fold=outfold,model=model,risk_365=pred[,1],
    risk_1095=pred[,2],risk_1825=pred[,3]),paste0("prediction_",phase,"_",outfold,"_",model),l)
 do.call(rbind,ans)
}
fit_models <- function(a,b,tt,ee,sel,include_clin=FALSE,ix=NULL,jx=NULL) {
 ga <- a[,gcols,drop=FALSE]; gb <- b[,gcols,drop=FALSE]
 result <- list()
 if(include_clin) {
    h <- clinical(ix,jx)
    f <- res(cox(h$a,tt,ee),"M0")
    if(!is.null(f)) {result$M0 <- list(fit=f,pr=coxp(f,h$b));coef_report(coef(f),"M0")}
 }
 f <- res(cox(a[,ninecols,drop=FALSE],tt,ee),"M1")
 if(!is.null(f)) {result$M1 <- list(fit=f,pr=coxp(f,b[,ninecols,drop=FALSE]));coef_report(coef(f),"M1")}
 f <- res(stepfold(ga,tt,ee),"M2")
 if(!is.null(f)) {result$M2 <- list(fit=f,pr=coxp(f,gb));coef_report(coef(f),"M2")}
 if(!is.na(sel$best)) {
   f <- res(glmnet(ga,Surv(tt,ee),family="cox",alpha=1,lambda=lambda,standardize=FALSE,cox.ties="breslow"),"M3")
   if(!is.null(f)) {
      for(code in c("M3","M3_1se")) {
        id <- if(code=="M3")sel$best else sel$one
        co <- as.matrix(coef(f,s=lambda[id]))[,1]
        coef_report(co[co!=0],code)
        result[[code]] <- list(fit=f,pr=drop(predict(f,gb,s=lambda[id],type="link")),lambda=lambda[id])
      }
      if(outfold==0) {
         path <- as.matrix(coef(f,s=lambda))
         wr(data.frame(gene=rep(genes,ncol(path)),lambda=rep(lambda,each=nrow(path)),beta=as.vector(path)),paste0("LASSO_path_",phase))
      }
   }
 }
 if(!is.na(sel$rsf)) {
   f <- res(forest(ga,tt,ee,sel$rsf,plan$rsf_final_trees,plan$seed+outfold,importance="permutation"),"M4")
   if(!is.null(f)) {
      result$M4 <- list(fit=f,pr=rsfp(f,gb),grid_id=sel$rsf)
      wr(data.frame(gene=restore(names(f$variable.importance)),importance=f$variable.importance),
         paste0("RSF_importance_",phase,"_",outfold))
      wr(data.frame(trees=plan$rsf_final_trees,OOB_C_error=f$prediction.error),paste0("RSF_OOB_",phase,"_",outfold))
      if(outfold==0) {
        sizes <- unique(c(100,250,plan$rsf_final_trees))
        oob <- sapply(sizes,function(n) if(n==plan$rsf_final_trees) f$prediction.error else
                     forest(ga,tt,ee,sel$rsf,n,plan$seed)$prediction.error)
        wr(data.frame(trees=sizes,OOB_C_error=oob),paste0("RSF_OOB_curve_",phase))
      }
   }
 }
 result
}
dump <- function() {
 if(length(traces)) wr(do.call(rbind,traces),"inner_tuning")
 if(length(chosen)) wr(do.call(rbind,chosen),"selected_hyperparameters")
 if(length(selected)) wr(do.call(rbind,selected),"selected_coefficients")
 if(length(fold_items)) wr(do.call(rbind,fold_items),"split_audit")
 if(length(exceptions)) wr(do.call(rbind,exceptions),"fit_failures")
 else wr(data.frame(phase=character(),outer=integer(),model=character(),reason=character()),"fit_failures")
}
performance <- list()
for(k in 1:5) {
 phase <- "internal"; outfold <- k
 tr <- which(outer!=k); va <- which(outer==k)
 wr(data.frame(patient_id=x$patient_id[tr],inner_fold=inner[[k]]),paste0("CV_inner_",k),l)
 record(k,0,tr,va)
 sel <- tune(tr,inner[[k]],FALSE)
 zz <- scale_pair(expr[tr,,drop=FALSE],expr[va,,drop=FALSE])
 models <- fit_models(zz$a,zz$b,t[tr],e[tr],sel,TRUE,tr,va)
 for(n in c("M0","M1","M2","M3","M3_1se","M4")) performance[[paste(k,n)]] <- evaluate(models[[n]]$pr,va,n)
 performance[[paste(k,"R7A")]] <- evaluate(drop(expr[va,ninecols,drop=FALSE]%*%fixed),va,"R7A_historical")
 saveRDS(list(models=models,scaling=zz[c("mean","sd","median")],fit_index=tr,test_index=va,selected=sel),
         file.path(l,paste0("outer_",k,".rds")))
 wr(do.call(rbind,performance),"outer_performance")
 dump()
 cat("completed outer fold",k,"\n");flush.console()
}
wr(do.call(rbind,curveout),"internal_ROC_coordinates")
wr(data.frame(patient_id=x$patient_id,fold=final_inner),"CV_final_inner",l)
phase <- "final_internal";outfold <- 0L
sel0 <- tune(seq_len(nrow(x)),final_inner,FALSE)
zz <- scale_pair(expr,expr)
mods0 <- fit_models(zz$a,zz$b,t,e,sel0,TRUE,seq_len(nrow(x)),seq_len(nrow(x)))
saveRDS(list(models=mods0,scaling=zz[c("mean","sd","median")],selected=sel0),file.path(l,"final_TCGA.rds"))
phase <- "transfer"
sel1 <- tune(seq_len(nrow(x)),final_inner,TRUE)
ext <- rd("data/derived/stage5/GSE39582_expression.tsv")
stopifnot(nrow(ext)==566,!anyDuplicated(ext$patient_id))
mat <- as.matrix(ext[,allg,drop=FALSE]); colnames(mat) <- colnames(expr)
stopifnot(all(is.finite(mat)))
zz <- scale_pair(normal_rank(expr),normal_rank(mat))
mods1 <- fit_models(zz$a,zz$b,t,e,sel1)
saveRDS(list(models=mods1,scaling=zz[c("mean","sd","median")],selected=sel1),file.path(l,"final_transfer.rds"))
pr <- rd("data/derived/stage5/GSE39582_frozen_scores.tsv")
stopifnot(setequal(pr$patient_id,ext$patient_id))
pr <- pr[match(ext$patient_id,pr$patient_id),]
rules <- list()
for(n in names(mods1)) {
 obj <- mods1[[n]]
 risk <- obj$pr
 if(is.null(dim(risk))) risk <- matrix(risk,nrow=nrow(ext),ncol=3)
 trscore <- if(n=="M4") rsfp(obj$fit,zz$a[,gcols,drop=FALSE])[,2] else if(n %in% c("M3","M3_1se"))
    drop(predict(obj$fit,zz$a[,gcols,drop=FALSE],s=obj$lambda,type="link")) else coxp(obj$fit,zz$a)
 cut <- median(trscore)
 for(j in 1:3) pr[[paste(n,plan$times[j],sep="_")]] <- risk[,j]
 pr[[paste0(n,"_group")]] <- ifelse(risk[,2]>cut,"High","Low")
 rules[[n]] <- list(cutoff=cut,group="trained TCGA risk median using 1095 days for RSF",
        lambda=obj$lambda,rsf_grid=obj$grid_id)
}
wr(pr,"external_predictions_frozen",l)
wr(data.frame(model=names(rules),cutoff=vapply(rules,function(r)r$cutoff,0.0)),"external_new_model_cutoffs")
dump()
write_json(list(plan=plan,model_rules=rules,expression="TCGA and GSE39582 separately average-rank normal; training Z scaling thereafter",
  model_input_basis="locked expression matrix; within each CV split train-only median and Z; transfer tuning uses training CDF",
  rank_reference="training empirical mid-distribution in inner transfer CV",outcomes_opened=FALSE,cohort_sizes=c(TCGA=590,GSE39582=566),
  versions=list(R=R.version.string,survival=as.character(packageVersion("survival")),glmnet=as.character(getNamespaceVersion("glmnet")),
  ranger=as.character(getNamespaceVersion("ranger")))),file.path(d,"external_model_lock.json"),pretty=TRUE,auto_unbox=TRUE,digits=16)
writeLines(capture.output(sessionInfo()),file.path(d,"R_sessionInfo.txt"))
cat("All prediction artifacts frozen before external endpoint evaluation\n")
