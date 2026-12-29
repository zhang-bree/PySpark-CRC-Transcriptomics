# 只在分型标签和变换冻结后关联临床信息，后续统计不改变簇。
setwd(commandArgs(TRUE)[1])
.libPaths(c(Sys.getenv("CHEN_R_LIB", "env/R-library"),.libPaths()))
library(survival)
library(jsonlite)
d <- "results/extension/stage5"; l <- "data/derived/stage5"
rd <- function(n,dir=l) read.delim(file.path(dir,paste0(n,".tsv")),check.names=FALSE,na.strings=c("","NA"))
wr <- function(x,n) write.table(x,file.path(d,paste0(n,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
k <- fromJSON(file.path(d,"cluster_lock.json"))
if(is.null(k$K)) {
 wr(data.frame(status="not_evaluated_no_eligible_stable_K"),"H2_clinical_survival_status")
 quit(status=0)
}
set.seed(2019)
test <- list(); counts <- list()
for (cohort in c("TCGA","GSE39582")) {
 label <- file.path(l,paste0(cohort,"_clusters.tsv"))
 if(!file.exists(label)) next
 c <- rd(paste0(cohort,"_clinical"))
 if(cohort=="TCGA" && file.exists(file.path(l,"TCGA_technical_fields.tsv"))) c <- merge(c,rd("TCGA_technical_fields"),by="patient_id",all.x=TRUE)
 cc <- rd(paste0(cohort,"_clusters"))
 z <- merge(c,cc,by="patient_id")
 stopifnot(nrow(z)==nrow(cc),!anyDuplicated(z$patient_id))
 z$cluster <- factor(z$cluster)
 for(field in intersect(c("age","sex","stage","T","N","M","site","project","MMR","CIMP","CIN","BRAF","KRAS","TP53","treatment","batch","extraction","center","plate","sequencing_center"),names(z))) {
   keep <- !is.na(z[[field]])
   dat <- z[keep,]
   g <- length(unique(dat$cluster))
   id <- paste(cohort,field)
   for(gr in levels(z$cluster)) {
      group <- z[z$cluster==gr,]
      x <- group[[field]]
      if(field=="age") {
          counts[[paste(id,gr)]] <- data.frame(cohort=cohort,variable=field,cluster=gr,
             level=if(sum(!is.na(x))) sprintf("median %.2f (IQR %.2f–%.2f)",median(x,na.rm=TRUE),quantile(x,.25,na.rm=TRUE),quantile(x,.75,na.rm=TRUE)) else "unavailable",
             n=sum(!is.na(x)),total=nrow(group),missing=sum(is.na(x)))
      } else {
          f <- table(x)
          counts[[paste(id,gr)]] <- data.frame(cohort=cohort,variable=field,cluster=gr,
             level=if(length(f)) names(f) else "unavailable",n=if(length(f)) as.numeric(f) else 0,
             total=nrow(group),missing=sum(is.na(x)))
      }
   }
   if(g<2 || length(unique(dat[[field]]))<2) {
      t <- list(method="unavailable_or_no_variation",p.value=NA_real_); effect <- NA_real_
   } else if(field=="age") {
      t <- kruskal.test(age~cluster,dat)
      effect <- max(0,(unname(t$statistic)-g+1)/(nrow(dat)-g))
   } else {
      tab <- table(droplevels(dat$cluster),dat[[field]])
      initial <- suppressWarnings(chisq.test(tab,correct=FALSE))
      t <- if(any(initial$expected<5)) chisq.test(tab,simulate.p.value=TRUE,B=4999) else initial
      effect <- sqrt(unname(initial$statistic)/(sum(tab)*min(dim(tab)-1)))
   }
   test[[id]] <- data.frame(cohort=cohort,variable=field,n=nrow(dat),missing=sum(!keep),
       method=gsub("[[:space:]]+"," ",t$method),p=t$p.value,effect=effect,effect_type=if(field=="age") "epsilon_squared" else "Cramers_V")
 }
 surv <- z[!is.na(z$OS_time)&!is.na(z$OS_event),]
 if(!nrow(surv)) next
 stopifnot(length(unique(surv$cluster))>1)
 lr <- survdiff(Surv(OS_time,OS_event)~cluster,surv)
 sf <- survfit(Surv(OS_time,OS_event)~cluster,surv)
 sm <- summary(sf,censored=TRUE)
 at <- summary(sf,times=c(0,365,1095,1825),extend=TRUE)
 wr(data.frame(n=nrow(surv),events=sum(surv$OS_event),global_logrank=lr$pvalue),paste0("H2_",cohort,"_logrank"))
 wr(data.frame(time=sm$time,cluster=sm$strata,survival=sm$surv,lo=sm$lower,hi=sm$upper,censor=sm$n.censor),paste0("H2_",cohort,"_KM"))
 wr(data.frame(time=at$time,cluster=at$strata,risk=at$n.risk),paste0("H2_",cohort,"_at_risk"))
 combos <- combn(levels(droplevels(surv$cluster)),2,simplify=FALSE)
 pairs <- do.call(rbind,lapply(combos,function(pair) {
    q <- subset(surv,cluster %in% pair)
    data.frame(group1=pair[1],group2=pair[2],n=nrow(q),
     p=survdiff(Surv(OS_time,OS_event)~cluster,q)$pvalue)
 }))
 pairs$BH <- p.adjust(pairs$p,"BH")
 wr(pairs,paste0("H2_",cohort,"_pairwise"))
 surv$allstage <- factor(sub("([IV]+).*","\\1",sub("^Stage +","",surv$stage,ignore.case=TRUE)))
 adj <- surv[complete.cases(surv[,c("age","allstage")]),]
 fit <- tryCatch(withCallingHandlers(coxph(Surv(OS_time,OS_event)~cluster+age+allstage,adj,x=TRUE),
                      warning=function(w) stop(conditionMessage(w))),error=function(e)e)
 if(inherits(fit,"coxph") && all(is.finite(coef(fit)))) {
    ci <- summary(fit)$conf.int
    ph <- cox.zph(fit)
    wr(data.frame(coef=names(coef(fit)),HR=ci[,1],lo=ci[,3],hi=ci[,4],p=summary(fit)$coefficients[,5],
                n=fit$n,events=fit$nevent,events_per_parameter=fit$nevent/length(coef(fit))),paste0("H2_",cohort,"_exploratory_Cox"))
    wr(data.frame(term=rownames(ph$table),ph$table),paste0("H2_",cohort,"_PH"))
 } else wr(data.frame(status=if(inherits(fit,"error"))conditionMessage(fit) else "singular"),paste0("H2_",cohort,"_Cox_status"))
}
all <- do.call(rbind,test)
all$BH <- ave(all$p,all$cohort,FUN=function(p)p.adjust(p,"BH"))
wr(all,"H2_clinical_tests")
wr(do.call(rbind,counts),"H2_clinical_cluster_summary")

