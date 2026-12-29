# 批次敏感性模型锁定后比较临床、技术和生存特征。
setwd(commandArgs(TRUE)[1])
.libPaths(c(Sys.getenv("CHEN_R_LIB", "env/R-library"),.libPaths()))
library(survival);library(jsonlite)
d <- "results/extension/stage6";l <- "data/derived/stage6"
rd <- function(p) read.delim(p,check.names=FALSE,na.strings=c("","NA"))
wr <- function(x,n) write.table(x,file.path(d,paste0(n,".tsv")),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
lock <- fromJSON(file.path(d,"batch_lock.json"))
if(lock$status!="completed") quit(status=0)
a <- rd("data/derived/stage5/TCGA_clinical.tsv")
t <- rd("data/derived/stage5/TCGA_technical_fields.tsv")
c <- merge(a,t,by="patient_id")
sets <- c(original="data/derived/stage5/TCGA_clusters.tsv",adjusted=file.path(l,"TCGA_batch_clusters.tsv"))
set.seed(2019)
assoc <- list(); km <- list();risk <- list(); lrs <- list()
for(n in names(sets)) {
 z <- merge(c,rd(sets[n]),by="patient_id")
 z$cluster <- factor(z$cluster)
 for(v in c("project","sex","age","stage","T","N","M","site","center","plate","sequencing_center")) {
   keep <- !is.na(z[[v]])
   x <- z[keep,]
   p <- NA_real_; effect <- NA_real_
   if(length(unique(x[[v]]))>1) {
    if(v=="age") {
      f <- kruskal.test(age~cluster,data=x); p <- f$p.value; effect <- max(0,(unname(f$statistic)-2)/(nrow(x)-3))
    } else {
      tab <- table(x$cluster,x[[v]])
      f <- suppressWarnings(chisq.test(tab,correct=FALSE))
      effect <- sqrt(unname(f$statistic)/(nrow(x)*min(dim(tab)-1)))
      p <- if(any(f$expected<5)) chisq.test(tab,simulate.p.value=TRUE,B=4999)$p.value else f$p.value
    }
   }
   assoc[[paste(n,v)]] <- data.frame(branch=n,field=v,n=nrow(x),missing=sum(!keep),p=p,effect=effect)
 }
 z <- z[!is.na(z$OS_time),]
 f <- survfit(Surv(OS_time,OS_event)~cluster,z)
 k <- summary(f,censored=TRUE); r <- summary(f,times=c(0,365,1095,1825),extend=TRUE)
 km[[n]] <- data.frame(branch=n,cluster=k$strata,time=k$time,surv=k$surv,lo=k$lower,hi=k$upper,censor=k$n.censor)
 risk[[n]] <- data.frame(branch=n,cluster=r$strata,time=r$time,at_risk=r$n.risk)
 lrs[[n]] <- data.frame(branch=n,n=nrow(z),events=sum(z$OS_event),logrank=survdiff(Surv(OS_time,OS_event)~cluster,z)$pvalue)
}
a <- do.call(rbind,assoc); a$BH <- ave(a$p,a$branch,FUN=function(z)p.adjust(z,"BH"))
wr(a,"batch_clinical_associations")
wr(do.call(rbind,km),"batch_OS_KM")
wr(do.call(rbind,risk),"batch_OS_at_risk")
wr(do.call(rbind,lrs),"batch_OS_logrank")
