# 从已保存的模型结果生成矢量图。病例级绘图数据只保留本地。
setwd(commandArgs(TRUE)[1])
d <- "results/replication/stage4_revision"
l <- "data/derived/stage4_revision"
dir.create(file.path(d,"figures"),showWarnings=FALSE)
rd <- function(n,dir=d) read.delim(file.path(dir,paste0(n,".tsv")),check.names=FALSE)
draw <- function(n,f,w=8,h=6) {
 preview <- Sys.getenv("CHEN_REVISION_PREVIEW")
 for(ext in c("pdf","svg",if(nzchar(preview)) "png")) {
   file <- file.path(d,"figures",paste0(n,".",ext))
   if(ext=="pdf") cairo_pdf(file,w,h) else if(ext=="svg") svg(file,w,h)
   else png(file.path(preview,paste0(n,".png")),width=w,height=h,units="in",res=95,type="cairo")
   tryCatch(f(),finally=dev.off())
 }
}
flow <- rd("cohort_flow","results/replication/stage4")
total <- tail(flow,1)
draw("survival_flow",function(){
 plot.new()
 plot.window(xlim=c(0,1),ylim=c(0,1))
 y <- c(.85,.60,.35,.10)
 for(j in 1:3) arrows(.5,y[j]-.07,.5,y[j+1]+.07,length=.09,col="#52627A")
 labels <- c(sprintf("Stage 2 primary tumor samples  |  %d",total$primary),
   sprintf("Unique primary tumor patients  |  %d",total$primary),
   sprintf("Valid OS  |  %d    Excluded  |  %d",total$valid,total$primary-total$valid),
   sprintf("Deaths  |  %d    Censored  |  %d",total$deaths,total$censored))
 for(j in seq_along(y)) {rect(.15,y[j]-.06,.85,y[j]+.06,col="#E9F1F7",border="#315F7F");text(.5,y[j],labels[j])}
 title("TCGA COAD and READ survival cohort")
})
m <- rd("model_metrics")
k <- rd("KM_coordinates")
r <- rd("KM_at_risk")
a <- rd("all_AUC")
roc <- rd("all_ROC_coordinates")
palette <- c("#21688C","#AD4637")
for(n in intersect(c("A","B"),m$model)) {
 km <- subset(k,model==n)
 risk <- subset(r,model==n)
 met <- m[m$model==n,,drop=FALSE]
 draw(paste0(n,"_KM"),function(){
  layout(matrix(1:2,ncol=1),heights=c(4.7,1))
  par(mar=c(4,4.5,3,1.4))
  ticks <- c(0,365,1095,1825)
  plot(NA,xlim=c(0,max(km$time)),ylim=c(0,1),xlab="Days since diagnosis",ylab="Overall survival probability",
    main=paste("R7",n,"| Kaplan-Meier"),xaxt="n",xaxs="i")
  axis(1,at=ticks)
  for(j in 1:2) {
   g <- paste0("group=",c("Low","High")[j])
   h <- km[km$group==g,]
   for(nm in c("lo","hi")) lines(c(0,h$time),c(1,h[[nm]]),type="s",lty=3,col=palette[j])
   lines(c(0,h$time),c(1,h$survival),type="s",lwd=2,col=palette[j])
   cens <- h$n_censor>0
   points(h$time[cens],h$survival[cens],pch=3,cex=.53,col=palette[j])
  }
  mtext(sprintf("Log-rank P = %.8e",met$logrank_p),side=3,line=.25,cex=.84)
  legend("topright",c("Low risk","High risk","95% pointwise CI","Censoring"),
     col=c(palette,"grey35","grey35"),lty=c(1,1,3,NA),pch=c(NA,NA,NA,3),bty="n",cex=.83)
  par(mar=c(.6,4.5,.1,1.4),xpd=NA)
  plot.new()
  plot.window(xlim=c(0,max(km$time)),ylim=c(0,3.5),xaxs="i")
  text(-max(km$time)*.085,3,"At risk",adj=0,font=2,cex=.85)
  text(ticks,3,ticks,cex=.8)
  for(j in 1:2) {
     z <- risk[risk$group==paste0("group=",c("Low","High")[j]),]
     text(-max(km$time)*.085,3-j,c("Low","High")[j],adj=0,col=palette[j],cex=.82)
     text(z$time,3-j,z$n_risk,col=palette[j],cex=.85)
  }
 },8.5,7)
 draw(paste0(n,"_IPCW_ROC"),function(){
  plot(NA,xlim=c(0,1),ylim=c(0,1),xlab="False positive rate",ylab="True positive rate",
    main=paste("R7",n,"| IPCW cumulative/dynamic ROC"),asp=1)
  abline(0,1,col="grey70")
  z <- subset(a,model==n & method=="IPCW")
  co <- c("#21688C","#AD4637","#537B4D")
  for(j in seq_len(nrow(z))) {
   q <- roc[roc$model==n & roc$method=="IPCW" & roc$day==z$day[j],]
   lines(q$FPR,q$TPR,lwd=2,col=co[j])
  }
  legend("bottomright",sprintf("%d d | AUC %.3f (%.3f–%.3f)",z$day,z$auc,z$lo,z$hi),
    col=co,lty=1,lwd=2,bty="n",cex=.83)
 })
 dat <- rd(paste0(n,"_risk_plot_data"),l)
 draw(paste0(n,"_risk_profiles"),function(){
  par(mfrow=c(3,1),mar=c(3,5,2,2),oma=c(1,0,2,0))
  plot(dat$rank,dat$score,col=palette[1+(dat$group=="High")],pch=16,cex=.48,xlab="",ylab="Risk score")
  abline(h=met$cutoff,lty=2)
  legend("topleft",c("Low risk","High risk","TCGA median"),col=c(palette,"grey35"),pch=c(16,16,NA),lty=c(NA,NA,2),bty="n",cex=.76)
  plot(dat$rank,dat$time,col=palette[1+dat$event],pch=16,cex=.48,xlab="",ylab="OS (days)")
  legend("topleft",c("Censored","Death"),col=palette,pch=16,bty="n",cex=.8)
  exp <- as.matrix(dat[,6:ncol(dat),drop=FALSE])
  scaled <- scale(exp)
  # 用连续矩形生成矢量热图，基因按纵轴排列。
  image(seq_len(nrow(exp)),seq_len(ncol(exp)),scaled,col=colorRampPalette(c("#21688C","white","#AD4637"))(61),
    zlim=c(-3,3),useRaster=FALSE,axes=FALSE,xlab="",ylab="")
  axis(1); axis(2,at=seq_len(ncol(exp)),labels=colnames(exp),las=2,cex.axis=.65)
  title("Gene expression | within-gene z score for display",cex.main=.85)
  mtext("Patient order by predicted risk  |  blue -3, white 0, red +3",side=1,line=2,cex=.77)
  mtext(paste("R7",n,"| Risk profiles"),outer=TRUE,font=2,cex=1.2)
 },9,9)
}
p <- file.path(d,"multivariate_backward.tsv")
if(file.exists(p)) draw("B_Cox_forest",function(){
 z <- rd("multivariate_backward")
 par(mar=c(4,8,3,2))
 y <- rev(seq_len(nrow(z)))
 plot(z$HR,y,log="x",xlim=range(c(z$lo,z$hi,1)),yaxt="n",xlab="Hazard ratio per log2-CPM",ylab="",main="R7B | Multivariable Cox model",pch=19,col=palette[1])
 segments(z$lo,y,z$hi,y,col=palette[1]); abline(v=1,lty=2); axis(2,at=y,labels=z$symbol,las=2)
})

